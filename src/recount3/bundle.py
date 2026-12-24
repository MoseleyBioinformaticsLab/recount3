# Copyright (c) 2026, Alexander Alsalihi, Robert M. Flight, Hunter N.B. Moseley.
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# * Redistributions of source code must retain the above copyright notice, this
#   list of conditions and the following disclaimer.
# * Redistributions in binary form must reproduce the above copyright notice,
#   this list of conditions and the following disclaimer in the documentation
#   and/or other materials provided with the distribution.
# * All advertising materials mentioning features or use of this software must
#   display the following acknowledgement: This product includes software
#   developed by the copyright holder.
# * Neither the name of the copyright holder nor the names of its contributors
#   may be used to endorse or promote products derived from this software
#   without specific prior written permission.
# * If the source code is used in a published work, then proper citation of the
#   source code must be included with the published work.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS AS IS AND
# ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
# WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS OR CONTRIBUTORS BE LIABLE
# FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
# DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
# SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
# CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
# OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
"""Resource bundles, project discovery, and concatenation helpers.

This module defines :class:`R3ResourceBundle`, a general-purpose
container for groups of :class:`~recount3.resource.R3Resource` objects.

Bundles support lazy loading, filtering by description fields,
project-aware discovery, and high-level helpers for combining recount3
resources into BiocPy objects such as
:class:`~summarizedexperiment.SummarizedExperiment` and
:class:`~summarizedexperiment.RangedSummarizedExperiment`.

When discovery covers exactly one ``(organism, data_source, project)``
triple, the bundle's ``organism``, ``data_source``, and ``project``
attributes are set accordingly. For multi-project bundles these attributes
are ``None`` to avoid misrepresenting the identity.

Filtering with FieldSpec
  :meth:`~R3ResourceBundle.filter` accepts a
  :data:`~recount3.types.FieldSpec` for each description field. The
  following forms are accepted:

  * A string: exact match (e.g. ``genomic_unit="gene"``).
  * An iterable of strings: keep if the field is any of the given values.
  * A callable: called with the field value; truthy return keeps the resource.
  * ``None`` (default): no filtering on that field.

Typical usage example::

  import recount3 as r3

  bundle = r3.R3ResourceBundle.discover(
      organism="human",
      data_source="sra",
      project="SRP009615",
  )

  # Filter to gene-level count resources and stack into a DataFrame:
  counts = bundle.filter(
      resource_type="count_files_gene_or_exon",
      genomic_unit="gene",
  ).stack_count_matrices()

  # Filter with a callable predicate:
  meta_only = bundle.filter(
      resource_type=lambda t: t == "metadata_files"
  )

Note:
    The :meth:`~R3ResourceBundle.to_summarized_experiment` and
    :meth:`~R3ResourceBundle.to_ranged_summarized_experiment` methods
    require the ``biocpy`` extra. See :ref:`recount3-dependencies` for
    installation and platform requirements.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Iterator
import concurrent.futures
import dataclasses
import logging
from typing import Any, TYPE_CHECKING

import pandas as pd

from recount3 import _bigwig
from recount3 import _defaults
from recount3 import _experiment
from recount3 import _ranges
from recount3 import _selection
from recount3 import _stacking
from recount3 import config as r3_config
from recount3 import errors
from recount3 import resource as r3_resource
from recount3 import search
from recount3 import types as r3_types

if TYPE_CHECKING:  # pragma: no cover
    import summarizedexperiment  # type: ignore[import-not-found]


def _default_assay_name(genomic_unit: str, assay_name: str) -> str:
    """Return the appropriate assay name for the given genomic unit.

    Args:
      genomic_unit: One of ``"gene"``, ``"exon"``, or ``"junction"``.
      assay_name: The caller-provided assay name.

    Returns:
      ``"counts"`` for junctions when the caller supplies ``"raw_counts"``;
      otherwise the caller-provided name is returned unchanged.

    Examples:
        >>> _default_assay_name("gene", "raw_counts")
        'raw_counts'
        >>> _default_assay_name("junction", "raw_counts")
        'counts'
        >>> _default_assay_name("junction", "coverage")
        'coverage'
    """
    if (
        assay_name == _defaults._DEFAULT_ASSAY_NAME
        and genomic_unit == "junction"
    ):
        return "counts"
    return assay_name


# ---------------------------------------------------------------------------
# Combining count tables across projects
# ---------------------------------------------------------------------------


@dataclasses.dataclass(slots=True)
class R3ResourceBundle:
    """Container for a set of :class:`recount3.resource.R3Resource` objects.

    Bundles act as the primary orchestration primitive in this package.
    They keep track of a collection of resources and provide helpers for
    loading, filtering, project-aware workflows, and high-level
    operations such as stacking matrices or building BiocPy objects.

    A bundle may optionally be associated with a single project identity
    via the ``organism``, ``data_source``, and ``project`` attributes. If
    multiple projects are combined into one bundle, these attributes are
    left as :data:`None`.

    Attributes:
      resources: The list of resources contained in the bundle.
      organism: Optional organism identifier (for example, ``"human"`` or
        ``"mouse"``) when the bundle is project-scoped.
      data_source: Optional data source name (for example, ``"sra"``,
        ``"gtex"``, or ``"tcga"``) when the bundle is project-scoped.
      project: Optional study or project identifier (for example,
        ``"SRP009615"``) when the bundle is project-scoped.

    Examples:
        Discover a project's resources and select some of them. Neither step
        downloads anything:

        >>> import recount3 as r3
        >>> bundle = r3.R3ResourceBundle.discover(
        ...     organism="human", data_source="sra", project="SRP009615"
        ... )
        >>> bundle.project
        'SRP009615'
        >>> counts = bundle.only_counts()
        >>> [res.description.genomic_unit for res in counts.resources]
        ['exon', 'gene', None]

        Collect resources by hand::

            bundle = r3.R3ResourceBundle(
                resources=r3.search_annotations(
                    organism="human",
                    genomic_unit=("gene", "exon"),
                    annotation_extension="G026",
                )
            )
            bundle.download(dest="annotations")
    """

    resources: list[r3_resource.R3Resource] = dataclasses.field(
        default_factory=list
    )
    organism: str | None = None
    data_source: str | None = None
    project: str | None = None
    _range_cache: Any = dataclasses.field(
        default=None, repr=False, compare=False
    )

    # -------------------------------------------------------------------
    # Construction and basic mutators
    # -------------------------------------------------------------------

    @classmethod
    def discover(
        cls,
        *,
        organism: r3_types.StringOrIterable,
        data_source: r3_types.StringOrIterable,
        project: r3_types.StringOrIterable,
        genomic_units: tuple[str, ...] = _defaults._DEFAULT_GENOMIC_UNITS,
        annotations: r3_types.StringOrIterable = _defaults._DEFAULT_ANNOTATIONS,
        junction_exts: tuple[str, ...] = _defaults._DEFAULT_PROJECT_JUNCTIONS,
        junction_type: str = _defaults._DEFAULT_JUNCTION_TYPE,
        include_metadata: bool = _defaults._DEFAULT_INCLUDE_METADATA,
        include_bigwig: bool = _defaults._DEFAULT_INCLUDE_BIGWIG,
        strict: bool = True,
        deduplicate: bool = True,
        config: r3_config.Config | None = None,
    ) -> R3ResourceBundle:
        """Discover resources for one or more projects and return a bundle.

        It can operate on a single ``(organism, data_source, project)``
        triple or on the Cartesian product of multiple values for each
        identifier.

        When discovery spans more than one project, the returned bundle
        will contain resources from all projects and the bundle-level
        ``organism``, ``data_source``, and ``project`` attributes will be
        left as :data:`None` to avoid misrepresenting the identity.

        Args:
          organism: Single organism name or iterable of names.
          data_source: Single data source or iterable of data sources.
          project: Single project identifier or iterable of identifiers.
          genomic_units: Gene expression feature levels to include; for
            example, ``("gene", "exon")``. Pass an empty tuple to leave out gene
            and exon counts and their annotations.
          annotations: Annotation selection; either ``"default"``,
            ``"all"``, a single annotation code, or an iterable of codes
            or labels understood by :func:`recount3.search.annotation_ext`.
            An iterator supplies the same selection to every project.
          junction_exts: Junction file extensions to include; typically
            ``("MM",)`` for junction counts, with ``"RR"`` and/or
            ``"ID"`` added for coordinates or IDs. Junction experiments with
            genomic ranges need ``("MM", "RR")``.
          junction_type: Junction type selector, such as ``"ALL"``.
          include_metadata: Whether to include the project metadata
            tables in the result: five for SRA and four for GTEx/TCGA.
          include_bigwig: Whether to include per-sample BigWig coverage
            resources. Listing the samples downloads the data source's sample
            index; discovery needs no download otherwise.
          strict: If :data:`True`, propagate errors for invalid inputs, and for
            missing projects when ``include_bigwig`` is set. Without BigWigs,
            discovery does not check that a project exists. If :data:`False`,
            attempts that fail validation are skipped.
          deduplicate: If :data:`True`, remove duplicated resources across
            discovered projects.
          config: Mirror and cache settings for discovery and loading.

        Returns:
          A new :class:`R3ResourceBundle` populated with discovered
          resources. When discovery covers exactly one
          ``(organism, data_source, project)`` triple, the resulting
          bundle's ``organism``, ``data_source``, and ``project``
          attributes are set accordingly.

        Raises:
          ValueError: If any of ``organism``, ``data_source``, or
            ``project`` evaluates to an empty collection after
            normalization, the organism is not supported, or validation fails
            and ``strict`` is :data:`True`.
          KeyError: If an identifier is an empty string and ``strict`` is
            :data:`True`.
          recount3.errors.ConfigurationError: If ``config`` is omitted and the
            environment settings are invalid.
          recount3.errors.DownloadError: If ``include_bigwig`` is :data:`True`
            and the sample index cannot be retrieved.
          recount3.errors.LoadError: If ``include_bigwig`` is :data:`True` and
            the sample index cannot be parsed.

        Examples:
            Discover all default resources for a single project:

            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human",
            ...     data_source="sra",
            ...     project="SRP009615",
            ... )
            >>> len(bundle.resources)
            10

            Discover gene counts, their annotation and sample metadata across
            two projects. The annotation they share is listed once:

            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human",
            ...     data_source="sra",
            ...     project=["SRP009615", "SRP001558"],
            ...     genomic_units=("gene",),
            ...     junction_exts=(),
            ... )
            >>> len(bundle.resources)
            13
            >>> bundle.project is None
            True

            Include BigWig coverage files alongside counts::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human",
                    data_source="sra",
                    project="SRP009615",
                    include_bigwig=True,
                )
        """
        organism_values = search._normalize_to_tuple(organism)
        data_source_values = search._normalize_to_tuple(data_source)
        project_values = search._normalize_to_tuple(project)

        if not organism_values or not data_source_values or not project_values:
            raise ValueError(
                "Arguments 'organism', 'data_source', and 'project' must "
                "not be empty."
            )

        if annotations is not None and not isinstance(annotations, str):
            annotations = tuple(annotations)

        resources_list: list[r3_resource.R3Resource] = []
        identities: set[tuple[str, str, str]] = set()

        for org in organism_values:
            for src in data_source_values:
                for proj in project_values:
                    discovered = search.search_project_all(
                        organism=org,
                        data_source=src,
                        project=proj,
                        genomic_units=genomic_units,
                        annotations=annotations,
                        junction_extension=junction_exts,
                        junction_type=junction_type,
                        include_metadata=include_metadata,
                        include_bigwig=include_bigwig,
                        strict=strict,
                        deduplicate=deduplicate,
                        config=config,
                    )
                    if discovered:
                        resources_list.extend(discovered)
                        identities.add((org, src, proj))

        if deduplicate:
            unique: dict[tuple[str, str], r3_resource.R3Resource] = {}
            for res in resources_list:
                key = (res.url or "", res.description.url_path())
                if key not in unique:
                    unique[key] = res
            resources_list = list(unique.values())

        if len(identities) == 1:
            org, src, proj = next(iter(identities))
            return cls(
                resources=resources_list,
                organism=org,
                data_source=src,
                project=proj,
            )

        return cls(resources=resources_list)

    @classmethod
    def discover_collection(
        cls,
        *,
        collection: str,
        organism: str = "human",
        project: str | None = None,
        genomic_units: r3_types.StringOrIterable = (
            _defaults._DEFAULT_GENOMIC_UNITS
        ),
        annotations: r3_types.StringOrIterable = _defaults._DEFAULT_ANNOTATIONS,
        junction_exts: r3_types.StringOrIterable = (
            _defaults._DEFAULT_COLLECTION_JUNCTIONS
        ),
        junction_type: str = _defaults._DEFAULT_JUNCTION_TYPE,
        include_metadata: bool = _defaults._DEFAULT_INCLUDE_METADATA,
        include_bigwig: bool = _defaults._DEFAULT_INCLUDE_BIGWIG,
        config: r3_config.Config | None = None,
    ) -> R3ResourceBundle:
        """Discover resources for a collection and return a bundle.

        Discovery reads the membership table to locate the original study
        files and identify the samples used during experiment assembly.
        When only one project is selected, the bundle records its project
        identity as in :meth:`discover`.

        Args:
          collection: Collection name as listed by
            :func:`recount3.search.search_collections`.
          organism: Organism name, ``"human"`` or ``"mouse"``.
          project: Optional study identifier. By default, discover every
            project in the collection.
          genomic_units: Expression levels to include, ``"gene"`` or
            ``"exon"``.
          annotations: Annotation selection as in :meth:`discover`.
          junction_exts: Junction file extensions to include, such as
            ``("MM", "RR", "ID")``. Defaults to an empty tuple.
          junction_type: Junction type selector, such as ``"ALL"``.
          include_metadata: If :data:`True`, include study and custom
            metadata. The membership table is always included.
          include_bigwig: If :data:`True`, include per-sample BigWig
            coverage files for the selected collection members.
          config: Optional :class:`~recount3.config.Config` for the mirror
            and cache.

        Returns:
          A new :class:`R3ResourceBundle` with the discovered resources.

        Raises:
          KeyError: If ``collection`` is empty.
          ValueError: If the query is invalid, the collection membership is
            invalid, the requested project is absent, or the configuration
            disables caching, which reading the membership requires.
          recount3.errors.ConfigurationError: If ``config`` is omitted and the
            environment settings are invalid.
          recount3.errors.DownloadError: If the membership table cannot be
            retrieved, for example because the collection does not exist.
          recount3.errors.LoadError: If the membership table cannot be parsed.

        Examples:
            Discover gene counts for one collection member study::

                import recount3 as r3

                bundle = r3.R3ResourceBundle.discover_collection(
                    collection="geuvadis_smartseq",
                    project="ERP110066",
                    genomic_units=("gene",),
                )

            List the collections to choose from::

                for res in r3.search_collections(organism="human"):
                    print(res.description.collection)
        """
        resources = search.search_collection(
            collection=collection,
            organism=organism,
            project=project,
            genomic_units=genomic_units,
            annotations=annotations,
            junction_extension=junction_exts,
            junction_type=junction_type,
            include_metadata=include_metadata,
            include_bigwig=include_bigwig,
            config=config,
        )
        identities = {
            _selection._project_key(res)
            for res in resources
            if _selection._description_value(res, "project") is not None
        }
        if len(identities) == 1:
            organism, source, project = next(iter(identities))
            return cls(
                resources=resources,
                organism=organism,
                data_source=source,
                project=project,
            )
        return cls(resources=resources)

    def add(self, res: r3_resource.R3Resource) -> None:
        """Add a resource to the bundle.

        Args:
          res: The resource to append to :attr:`resources`.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle()
            >>> bundle.add(
            ...     r3.search_annotations(
            ...         organism="human",
            ...         genomic_unit="gene",
            ...         annotation_extension="G026",
            ...     )[0]
            ... )
            >>> len(bundle.resources)
            1
        """
        self.resources.append(res)

    def extend(
        self,
        resources_iter: Iterable[r3_resource.R3Resource],
    ) -> None:
        """Extend the bundle with additional resources.

        Args:
          resources_iter: Iterable of resources to add to the bundle. Resources
            already present are not removed or skipped.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle()
            >>> bundle.extend(
            ...     r3.search_annotations(
            ...         organism="human",
            ...         genomic_unit=("gene", "exon"),
            ...         annotation_extension="G026",
            ...     )
            ... )
            >>> len(bundle.resources)
            2
        """
        self.resources.extend(resources_iter)

    # -------------------------------------------------------------------
    # Loading and iteration
    # -------------------------------------------------------------------

    def load(
        self,
        *,
        strict: bool = True,
        force: bool = False,
    ) -> R3ResourceBundle:
        """Load all resources and cache their data on each instance.

        This method iterates over :attr:`resources` and calls
        :meth:`recount3.resource.R3Resource.load` on each one.
        It skips unpublished optional metadata for collection resources.

        Annotation files have no table form to load and raise
        :exc:`~recount3.errors.LoadError`. Leave them out with :meth:`filter`,
        or pass ``strict=False``. The experiment builders read them on their
        own.

        Args:
          strict: If :data:`True`, stop at the first exception and
            re-raise it. If :data:`False`, skip download, parsing and
            filesystem failures. Configuration and registry errors propagate.
          force: If :data:`True`, force a reload even when data is
            already cached on the resource.

        Returns:
          This :class:`R3ResourceBundle` instance, to enable chaining.

        Raises:
          recount3.errors.DownloadError: If a file cannot be retrieved and
            ``strict`` is :data:`True`.
          recount3.errors.LoadError: If a file cannot be parsed or its type
            cannot be loaded and ``strict`` is :data:`True`.
          OSError: If the cache cannot be accessed and ``strict`` is
              :data:`True`.
          ValueError: If the configuration disables caching, which loading
            requires.
          ImportError: If a BigWig resource is loaded without ``pyBigWig``, or
            the optional cache backend is unavailable.
          RuntimeError: If ``pyBigWig`` cannot open a BigWig file.
          recount3.errors.CacheError: If the shared cache registry fails.

        Examples:
            Load the counts and metadata of a project::

                bundle.filter(resource_type="annotations", invert=True).load()

            The data stay on the resources, which filtered bundles share::

                for res, data in bundle.only_counts().iter_loaded():
                    print(res.arcname, data.shape)
        """
        for res in self.resources:
            try:
                res.load(force=force)
            except (errors.DownloadError, errors.LoadError, OSError) as exc:
                if _selection._description_value(
                    res, "collection"
                ) is not None and res._is_unpublished_collection_metadata(exc):
                    logging.warning(
                        "Skipping unpublished metadata: %s", res.url
                    )
                elif strict:
                    raise
        return self

    def iter_loaded(
        self,
        *,
        resource_type: str | None = None,
        autoload: bool = False,
    ) -> Iterator[tuple[r3_resource.R3Resource, Any]]:
        """Yield ``(resource, data)`` pairs for resources with loaded data.

        When ``autoload`` is :data:`True`, resources that have not yet
        been loaded are passed through
        :meth:`~recount3.resource.R3Resource.load` before
        yielding. Download, parsing and filesystem failures skip that
        resource. Other exceptions propagate.

        Args:
          resource_type: Optional resource-type filter applied to
            ``res.description.resource_type``.
          autoload: If :data:`True`, automatically load resources that
            have not yet been loaded.

        Yields:
          Tuples of ``(resource, loaded_data)`` for each resource that
          matches the optional ``resource_type`` filter and either
          already has cached data or can be loaded successfully.

        Raises:
          ValueError: If ``autoload`` is :data:`True` and the configuration
            disables caching.
          ImportError: If ``autoload`` is :data:`True` and an optional package
            that a resource needs is unavailable.
          RuntimeError: If ``autoload`` is :data:`True` and ``pyBigWig`` cannot
            open a BigWig file.
          recount3.errors.CacheError: If ``autoload`` is :data:`True` and the
            shared cache registry fails.

        Examples:
            Load and inspect each metadata table::

                for res, frame in bundle.iter_loaded(
                    resource_type="metadata_files", autoload=True
                ):
                    print(res.description.table_name, frame.shape)
        """
        for res in self.resources:
            if resource_type is not None:
                rtype = getattr(res.description, "resource_type", None)
                if rtype != resource_type:
                    continue

            if not res.is_loaded():
                if autoload:
                    try:
                        res.load()
                    except (errors.DownloadError, errors.LoadError, OSError):
                        continue
                else:
                    continue

            obj = res.get_loaded()
            if obj is not None:
                yield res, obj

    def iter_bigwig(
        self,
        *,
        autoload: bool = True,
    ) -> Iterator[tuple[r3_resource.R3Resource, _bigwig.BigWigFile]]:
        """Yield ``(resource, bigwig)`` pairs for BigWig resources.

        Files that cannot be downloaded are skipped, as in :meth:`iter_loaded`.
        Each yielded file stays open until it is closed.

        Args:
          autoload: If :data:`True`, automatically load BigWig resources
            that have not yet been loaded.

        Yields:
          Pairs of :class:`recount3.resource.R3Resource` and
          :class:`recount3.BigWigFile` objects.

        Raises:
          ValueError: If ``autoload`` is :data:`True` and the configuration
            disables caching.
          ImportError: If ``autoload`` is :data:`True` and ``pyBigWig`` is not
            installed.
          RuntimeError: If ``autoload`` is :data:`True` and ``pyBigWig`` cannot
            open a file.

        Examples:
            Average the coverage of a region in every sample::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human",
                    data_source="sra",
                    project="SRP009615",
                    include_bigwig=True,
                )
                for res, bigwig in bundle.iter_bigwig():
                    with bigwig:
                        mean = bigwig.stats("chr1", 0, 1_000_000)
                    print(res.description.sample, mean)
        """
        for res, obj in self.iter_loaded(
            resource_type="bigwig_files",
            autoload=autoload,
        ):
            if isinstance(obj, _bigwig.BigWigFile):
                yield res, obj

    def get_loaded(
        self,
        *,
        resource_type: str | None = None,
        autoload: bool = False,
    ) -> list[Any]:
        """Return loaded data objects for resources in the bundle.

        Args:
          resource_type: Optional resource-type filter applied to
            ``res.description.resource_type``.
          autoload: If :data:`True`, automatically load any resources
            that are not yet loaded.

        Returns:
          A list of loaded data objects in bundle order. Resources without
          loaded data, including those that fail to load, are left out.

        Raises:
          ValueError: If ``autoload`` is :data:`True` and the configuration
            disables caching.
          ImportError: If ``autoload`` is :data:`True` and an optional package
            that a resource needs is unavailable.
          RuntimeError: If ``autoload`` is :data:`True` and ``pyBigWig`` cannot
            open a BigWig file.
          recount3.errors.CacheError: If ``autoload`` is :data:`True` and the
            shared cache registry fails.

        Examples:
            ::

                frames = bundle.get_loaded(
                    resource_type="metadata_files", autoload=True
                )
                [frame.shape for frame in frames]
        """
        return [
            obj
            for _, obj in self.iter_loaded(
                resource_type=resource_type,
                autoload=autoload,
            )
        ]

    # -------------------------------------------------------------------
    # Filtering and predicates
    # -------------------------------------------------------------------

    def filter(
        self,
        *,
        resource_type: r3_types.FieldSpec | None = None,
        organism: r3_types.FieldSpec | None = None,
        data_source: r3_types.FieldSpec | None = None,
        genomic_unit: r3_types.FieldSpec | None = None,
        project: r3_types.FieldSpec | None = None,
        collection: r3_types.FieldSpec | None = None,
        sample: r3_types.FieldSpec | None = None,
        table_name: r3_types.FieldSpec | None = None,
        junction_type: r3_types.FieldSpec | None = None,
        annotation_extension: r3_types.FieldSpec | None = None,
        junction_extension: r3_types.FieldSpec | None = None,
        predicate: Callable[[r3_resource.R3Resource], bool] | None = None,
        invert: bool = False,
    ) -> R3ResourceBundle:
        """Return a new bundle containing resources that match criteria.

        Each keyword argument corresponds to an attribute on
        :class:`recount3._descriptions.R3ResourceDescription`. Values are
        interpreted using :func:`recount3.search.match_spec`, allowing
        simple values, iterables of values, or callables. Each iterable is
        read once and its values are matched against every resource.

        Args:
          resource_type: Resource type filter.
          organism: Organism filter.
          data_source: Data source filter.
          genomic_unit: Genomic unit filter.
          project: Project identifier filter.
          collection: Collection name filter.
          sample: Sample identifier filter.
          table_name: Metadata table name filter.
          junction_type: Junction type filter.
          annotation_extension: Annotation code filter.
          junction_extension: Junction extension filter.
          predicate: Optional callback that receives each resource and
            returns :data:`True` if it should be kept. If it raises an
            :exc:`Exception`, the resource counts as not matching. Exceptions
            from callables passed for the other filters propagate.
          invert: If :data:`True`, invert the final match decision.

        Returns:
          A new :class:`R3ResourceBundle` containing only the resources that
          match all supplied filters and the optional predicate, or only the
          others with ``invert``. It keeps the project identity and shares the
          resource objects, with any data they have loaded.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human", data_source="sra", project="SRP009615"
            ... )

            Keep only gene-level resources, here the counts and their
            annotation:

            >>> len(bundle.filter(genomic_unit="gene").resources)
            2

            Keep gene or exon resources (iterable form):

            >>> len(bundle.filter(genomic_unit=["gene", "exon"]).resources)
            4

            Keep resources whose type contains "count" (callable form):

            >>> counts = bundle.filter(
            ...     resource_type=lambda name: "count" in (name or "")
            ... )
            >>> len(counts.resources)
            3

            Invert a filter to exclude metadata tables:

            >>> no_metadata = bundle.filter(
            ...     resource_type="metadata_files", invert=True
            ... )
            >>> len(no_metadata.resources)
            5
        """
        selected = _selection._filter_resources(
            self.resources,
            predicate=predicate,
            invert=invert,
            resource_type=resource_type,
            organism=organism,
            data_source=data_source,
            genomic_unit=genomic_unit,
            project=project,
            collection=collection,
            sample=sample,
            table_name=table_name,
            junction_type=junction_type,
            annotation_extension=annotation_extension,
            junction_extension=junction_extension,
        )
        return R3ResourceBundle(
            resources=selected,
            organism=self.organism,
            data_source=self.data_source,
            project=self.project,
        )

    def only_counts(self) -> R3ResourceBundle:
        """Return a bundle restricted to gene/exon or junction count files.

        Returns:
          A new :class:`R3ResourceBundle` containing only resources whose
          ``resource_type`` is ``"count_files_gene_or_exon"`` or
          ``"count_files_junctions"``.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human", data_source="sra", project="SRP009615"
            ... )
            >>> for res in bundle.only_counts().resources:
            ...     print(res.description.resource_type)
            count_files_gene_or_exon
            count_files_gene_or_exon
            count_files_junctions
        """
        return self.filter(
            resource_type=("count_files_gene_or_exon", "count_files_junctions")
        )

    def only_metadata(self) -> R3ResourceBundle:
        """Return a bundle restricted to metadata resources.

        Returns:
          A new :class:`R3ResourceBundle` with study and collection metadata.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human", data_source="sra", project="SRP009615"
            ... )
            >>> for res in bundle.only_metadata().resources:
            ...     print(res.description.table_name)
            recount_pred
            recount_project
            recount_qc
            recount_seq_qc
            sra
        """
        return self.filter(
            resource_type=("metadata_files", "collection_metadata")
        )

    def exclude_metadata(self) -> R3ResourceBundle:
        """Return a bundle with metadata resources removed.

        Returns:
          A new :class:`R3ResourceBundle` without study or collection metadata.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human", data_source="sra", project="SRP009615"
            ... )
            >>> len(bundle.resources), len(bundle.exclude_metadata().resources)
            (10, 5)
        """
        return self.filter(
            resource_type=("metadata_files", "collection_metadata"), invert=True
        )

    def where(
        self,
        predicate: Callable[[r3_resource.R3Resource], bool],
    ) -> R3ResourceBundle:
        """Predicate-based helper that forwards to :meth:`filter`.

        Args:
          predicate: Function that receives each resource and returns
            :data:`True` if it should be retained in the result. A resource for
            which it raises an :exc:`Exception` is dropped.

        Returns:
          A new :class:`R3ResourceBundle` with only resources for which
          ``predicate`` returned :data:`True`.

        Examples:
            >>> import recount3 as r3
            >>> bundle = r3.R3ResourceBundle.discover(
            ...     organism="human", data_source="sra", project="SRP009615"
            ... )
            >>> tables = bundle.where(lambda res: ".MD." in res.arcname)
            >>> len(tables.resources)
            5
        """
        return self.filter(predicate=predicate)

    def counts(self) -> R3ResourceBundle:
        """Return a sub-bundle containing only count-file resources.

        This is a convenience alias for :meth:`only_counts`.

        Returns:
          A new :class:`R3ResourceBundle` with gene/exon and junction count
          files.

        Examples:
            ::

                for res in bundle.counts().resources:
                    print(res.arcname)
        """
        return self.only_counts()

    def metadata(self) -> R3ResourceBundle:
        """Return a sub-bundle containing only metadata resources.

        This is a convenience alias for :meth:`only_metadata`.

        Returns:
          A new :class:`R3ResourceBundle` with study and collection metadata.

        Examples:
            ::

                for res in bundle.metadata().resources:
                    print(res.description.table_name)
        """
        return self.only_metadata()

    def bigwigs(self) -> R3ResourceBundle:
        """Return a sub-bundle containing only BigWig resources.

        Returns:
          A new :class:`R3ResourceBundle` containing only resources whose
          type is ``"bigwig_files"``.

        Examples:
            ::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human",
                    data_source="sra",
                    project="SRP009615",
                    include_bigwig=True,
                )
                len(bundle.bigwigs().resources)  # 12, one per sample
        """
        return self.filter(resource_type="bigwig_files")

    # -------------------------------------------------------------------
    # Project identity helpers
    # -------------------------------------------------------------------

    def _resolve_project_identity(
        self,
        organism: str | None,
        data_source: str | None,
        project: str | None,
    ) -> tuple[str, str, str]:
        """Resolve project identity from explicit arguments or attributes.

        Args:
          organism: Optional organism override.
          data_source: Optional data source override.
          project: Optional project override.

        Returns:
          A tuple ``(organism, data_source, project)``.

        Raises:
          ValueError: If any component of the identity is missing or if
            overrides conflict with the bundle's stored identity.

        Examples:
            >>> bundle = R3ResourceBundle(organism="human", data_source="sra")
            >>> bundle._resolve_project_identity(None, None, "SRP009615")
            ('human', 'sra', 'SRP009615')
            >>> bundle._resolve_project_identity(
            ...     "mouse", None, "SRP009615"
            ... )  # doctest: +ELLIPSIS
            Traceback (most recent call last):
                ...
            ValueError: Explicit 'organism' does not match the bundle's ...
        """
        resolved_organism = organism or self.organism
        resolved_data_source = data_source or self.data_source
        resolved_project = project or self.project

        if (
            not resolved_organism
            or not resolved_data_source
            or not resolved_project
        ):
            raise ValueError(
                "Project identity is incomplete. Provide explicit values for "
                "'organism', 'data_source', and 'project', or construct the "
                "bundle via 'R3ResourceBundle.discover' so the identity is "
                "recorded."
            )

        if (
            self.organism is not None
            and organism is not None
            and organism != self.organism
        ):
            raise ValueError(
                "Explicit 'organism' does not match the bundle's stored "
                f"organism: {organism!r} != {self.organism!r}."
            )

        if (
            self.data_source is not None
            and data_source is not None
            and data_source != self.data_source
        ):
            raise ValueError(
                "Explicit 'data_source' does not match the bundle's stored "
                f"data_source: {data_source!r} != {self.data_source!r}."
            )

        if (
            self.project is not None
            and project is not None
            and project != self.project
        ):
            raise ValueError(
                "Explicit 'project' does not match the bundle's stored "
                f"project: {project!r} != {self.project!r}."
            )

        return resolved_organism, resolved_data_source, resolved_project

    def samples(
        self,
        *,
        organism: str | None = None,
        data_source: str | None = None,
        project: str | None = None,
    ) -> list[str]:
        """Return the list of sample identifiers associated with a project.

        The default behavior uses the bundle's stored project identity, as
        recorded by :meth:`discover` or :meth:`discover_collection`. Explicit
        arguments can provide the identity for a bundle with multiple projects.
        For a collection-scoped project, look up its curated sample IDs.

        Args:
          organism: Optional organism identifier override.
          data_source: Optional data source override.
          project: Optional project identifier override.

        Returns:
          A sorted list of sample identifiers for the resolved project.

        Raises:
          ValueError: If the project identity is incomplete or conflicts with
            the bundle's, the project or collection membership cannot be
            validated, or the configuration disables caching.
          recount3.errors.ConfigurationError: If no resource of the project
            supplies a configuration and the environment settings are invalid.
          recount3.errors.DownloadError: If the sample index or membership table
            cannot be retrieved.
          recount3.errors.LoadError: If that table cannot be parsed.

        Examples:
            ::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human", data_source="sra", project="SRP009615"
                )
                "SRR387777" in bundle.samples()  # True

            Name the project of a bundle that holds several::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human",
                    data_source="sra",
                    project=["SRP009615", "SRP001558"],
                )
                samples = bundle.samples(
                    organism="human", data_source="sra", project="SRP001558"
                )
        """
        org, src, proj = self._resolve_project_identity(
            organism=organism,
            data_source=data_source,
            project=project,
        )
        by_project = _selection._group_by_project(self.resources)
        scopes = [
            (scope, scope.collection)
            for scope in by_project
            if scope[:3] == (org, src, proj) and scope.collection is not None
        ]
        unscoped = _selection._ProjectScope(org, src, proj, None, None)
        if scopes and unscoped not in by_project:
            sample_ids: set[str] = set()
            for scope, collection in scopes:
                collection_scope = scope._replace(source=None, project=None)
                tables = _selection._collection_tables(
                    by_project.get(collection_scope, ()), collection
                )
                members = search._collection_members(tables["recount_project"])
                matches = members["file_source"].eq(src) & members[
                    "project"
                ].eq(proj)
                sample_ids.update(members.loc[matches, "external_id"])
            return sorted(sample_ids)
        project_resources = by_project.get(unscoped)
        return search.samples_for_project(
            organism=org,
            data_source=src,
            project=proj,
            config=project_resources[0].config if project_resources else None,
        )

    # -------------------------------------------------------------------
    # Matrix stacking and BiocPy integration
    # -------------------------------------------------------------------

    def stack_count_matrices(
        self,
        *,
        join_policy: str = _defaults._DEFAULT_JOIN_POLICY,
        axis: int = 1,
        verify_integrity: bool = False,
        autoload: bool = True,
        compat: r3_types.CompatibilityMode = _defaults._DEFAULT_COMPATIBILITY,
    ) -> pd.DataFrame:
        """Concatenate count matrices (gene/exon or junction) as DataFrames.

        Every resource that :meth:`only_counts` selects is included. If the
        bundle has junction coordinates (``"RR"``) or sample IDs (``"ID"``),
        filter by ``junction_extension="MM"`` first. The matrices of several
        projects are joined by feature label; unlike the experiment builders,
        this method does not key junction rows by their coordinates.

        Args:
          join_policy: Join policy passed to :func:`pandas.concat`: ``"inner"``
            keeps shared features and ``"outer"`` keeps all of them. Features
            absent from a matrix have missing values, not zeros.
          axis: Concatenation axis passed to :func:`pandas.concat`. The default,
            1, places the samples of each matrix side by side.
          verify_integrity: If :data:`True`, raise when labels are not
            unique along the concatenation axis.
          autoload: If :data:`True`, load every selected count resource and
            stop if any load fails. If :data:`False`, stack only resources
            already loaded in memory.
          compat: Select the :data:`~recount3.types.CompatibilityMode` for
            validating the count resources before stacking.

        Returns:
          A :class:`pandas.DataFrame` containing the concatenated count
          matrices.

        Raises:
          recount3.errors.CompatibilityError: If incompatible count
            resources are mixed in a way that violates ``compat``.
          recount3.errors.DownloadError: If a count file cannot be retrieved.
          recount3.errors.LoadError: If a count file cannot be parsed.
          TypeError: If a loaded object is not a
            :class:`pandas.DataFrame`.
          ValueError: If no applicable resources are present, no loaded count
            matrices are found, ``compat`` or ``join_policy`` is unknown, labels
            repeat with ``verify_integrity``, or the configuration disables
            caching, which loading requires.

        Examples:
            Stack gene counts across all projects in the bundle::

                counts = bundle.filter(
                    resource_type="count_files_gene_or_exon",
                    genomic_unit="gene",
                ).stack_count_matrices()

            Require an identical feature space; fails if gene and exon are
            mixed (the annotation build is not constrained)::

                counts = bundle.filter(
                    resource_type="count_files_gene_or_exon",
                    genomic_unit="gene",
                ).stack_count_matrices(compat="feature")
        """
        return _stacking._stack_count_matrices(
            self.resources,
            join_policy=join_policy,
            axis=axis,
            verify_integrity=verify_integrity,
            autoload=autoload,
            compat=compat,
        )

    def to_summarized_experiment(
        self,
        *,
        genomic_unit: str,
        annotation_extension: str | None = None,
        assay_name: str = _defaults._DEFAULT_ASSAY_NAME,
        join_policy: str = _defaults._DEFAULT_JOIN_POLICY,
        metadata_join: str = _defaults._DEFAULT_METADATA_JOIN,
        autoload: bool = True,
    ) -> summarizedexperiment.SummarizedExperiment:
        """Build a BiocPy :class:`SummarizedExperiment` from this bundle.

        This method stacks compatible count matrices, merges available
        sample metadata, and constructs a BiocPy
        :class:`SummarizedExperiment` using the public, validated
        :mod:`summarizedexperiment` constructor.
        Sparse count inputs remain sparse in the assay.

        Note:
            Selecting and grouping ``R`` resources takes ``O(R)``. With
            recount3's bounded number of metadata tables per project, the
            work outside the feature index join is linear in the input and
            output sizes for dense counts and junction-loader sparse counts
            with matching text index dtypes. Building the outer join on text
            feature IDs of one dtype takes ``O(L)`` for ``L`` input labels.
            The default inner join can sort ``k`` matched positions at each
            pairwise intersection to preserve feature order, adding up to
            ``O(k log k)`` per intersection. See
            :func:`_stacking._merge_count_frames` for other count layouts.

        Args:
          genomic_unit: Genomic unit to summarize: ``"gene"``,
            ``"exon"``, or ``"junction"``.
          annotation_extension: Optional annotation code for gene or
            exon summarizations (for example, ``"G026"``). When provided
            and ``genomic_unit`` is gene or exon, only count resources
            with matching annotation are used. Required when the bundle holds
            counts for several annotations.
          assay_name: Count assay name. The default ``"raw_counts"`` becomes
            ``"counts"`` for junction experiments.
          join_policy: ``"inner"`` intersects feature rows; ``"outer"``
            unions them and fills only newly introduced rows with zero.
          metadata_join: ``"inner"`` selects the intersection of nonempty
            metadata tables within each project. ``"outer"`` retains all count
            samples. Collection experiments limit both joins to members.
          autoload: If :data:`True`, load resources when needed. If False,
            count and metadata resources must already be loaded.

        Returns:
          A BiocPy :class:`SummarizedExperiment` instance.

        Raises:
          ImportError: If BiocPy packages are not installed.
          ValueError: If counts, sample mappings, dimensions, or join policies
            are invalid, no selected counts are available, required resources
            are not loaded and ``autoload`` is :data:`False`, or the
            configuration disables caching.
          recount3.errors.CompatibilityError: If selected resources or feature
            identities cannot be combined unambiguously.
          recount3.errors.RangesError: If multi-project junction sidecars cannot
            supply valid coordinate identities.
          recount3.errors.LoadError: If counts or metadata fail to parse.
          recount3.errors.DownloadError: If required resource retrieval fails.
          TypeError: If loaded counts or metadata are not DataFrames, or the
            :class:`SummarizedExperiment` constructor rejects input types.

        Examples:
            ::

                import recount3 as r3

                bundle = r3.R3ResourceBundle.discover(
                    organism="human", data_source="sra", project="SRP009615"
                )
                experiment = bundle.to_summarized_experiment(
                    genomic_unit="gene"
                )
                experiment.assay("raw_counts").shape  # (features, samples)
                experiment.column_data.column_names  # Metadata fields

            Combine two studies, keeping every feature of either::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human",
                    data_source="sra",
                    project=["SRP009615", "SRP001558"],
                    genomic_units=("gene",),
                )
                experiment = bundle.to_summarized_experiment(
                    genomic_unit="gene", join_policy="outer"
                )
                experiment.metadata["project"]  # ["SRP009615", "SRP001558"]
        """
        counts, row_data, column_data, _, metadata = (
            _experiment._prepare_experiment(
                self.resources,
                experiment_type="se",
                genomic_unit=genomic_unit,
                annotation_extension=annotation_extension,
                join_policy=join_policy,
                metadata_join=metadata_join,
                autoload=autoload,
            )
        )
        return _experiment._construct_summarized_experiment(
            counts=counts,
            row_data=row_data,
            column_data=column_data,
            assay_name=_default_assay_name(
                _selection._normalize_genomic_unit(genomic_unit), assay_name
            ),
            metadata=metadata,
        )

    def to_ranged_summarized_experiment(
        self,
        *,
        genomic_unit: str,
        annotation_extension: str | None = None,
        prefer_rr_junction_coordinates: bool = True,
        assay_name: str = _defaults._DEFAULT_ASSAY_NAME,
        join_policy: str = _defaults._DEFAULT_JOIN_POLICY,
        metadata_join: str = _defaults._DEFAULT_METADATA_JOIN,
        autoload: bool = True,
        allow_fallback_to_se: bool = False,
    ) -> (
        summarizedexperiment.RangedSummarizedExperiment
        | summarizedexperiment.SummarizedExperiment
    ):
        """Build a BiocPy :class:`RangedSummarizedExperiment` when possible.

        For ``"gene"`` and ``"exon"`` genomic units, row ranges are
        derived from a matching GTF(.gz) annotation resource. For
        ``"junction"``, this method prefers an RR table (junction
        coordinates) when available.

        A range source may be missing, fail to download or parse, or fail
        to match the counts. For gene and exon annotation mismatches,
        check that ``annotation_extension`` matches the counts.
        When ranges cannot be resolved and ``allow_fallback_to_se`` is
        :data:`True`, a plain :class:`SummarizedExperiment` is returned
        instead.

        Note:
            The costs of :meth:`to_summarized_experiment`, plus the ranges:
            for genes and exons ``O(L + G * K)`` to parse an annotation of
            ``G`` rows, ``L`` characters of attributes and ``K`` attribute
            keys, then ``O((G + F) * K)`` to align it to ``F`` features; for
            junctions ``O(F)`` per coordinate sidecar. A repeated build from
            the same bundle and annotation reuses the aligned ranges.
            Parsing the annotation's attributes, one row at a time in Python,
            dominates an exon build because exon annotations are large.

        Args:
          genomic_unit: One of ``"gene"``, ``"exon"``, or ``"junction"``.
          annotation_extension: Annotation code for gene/exon
            assays, if desired.
          prefer_rr_junction_coordinates: Whether to use RR sidecars for
            junction ranges. Junction ranges require these sidecars;
            disabling this option raises a range error or uses an explicitly
            enabled SE fallback. Ignored for gene/exon experiments.
          assay_name: Count assay name. The default ``"raw_counts"`` becomes
            ``"counts"`` for junction experiments.
          join_policy: ``"inner"`` intersects features across projects;
            ``"outer"`` unions them and inserts zeros only for structurally
            absent features.
          metadata_join: ``"inner"`` intersects nonempty metadata tables
            within each project. ``"outer"`` retains all count
            samples. Collection experiments limit both joins to members.
            This is independent of the feature ``join_policy``.
          autoload: Whether to download and load resources as needed. With
            :data:`False`, counts and metadata must already be loaded and
            range files must be cached locally; no resources are retrieved.
          allow_fallback_to_se: If :data:`True`, return a plain
            :class:`SummarizedExperiment` instead of raising when genomic
            ranges cannot be derived. That object carries no genomic
            ranges, so anything requiring a
            :class:`RangedSummarizedExperiment` -- range queries, overlap
            operations, coordinate-based subsetting -- will not work on
            it. It only changes what is returned on failure: it does not
            retry a failed retrieval and does not repair a mismatched
            annotation. Failures in count or sample preparation, including
            multi-project junction alignment, always propagate.

        Returns:
          A :class:`RangedSummarizedExperiment` instance, or a plain
          :class:`SummarizedExperiment` when ``allow_fallback_to_se`` is
          :data:`True` and ranges are unavailable.

        Raises:
          ImportError: If BiocPy packages are not installed.
          ValueError: If counts, sample mappings, dimensions, or join policies
            are invalid, no selected counts are available, required resources
            are not loaded and ``autoload`` is :data:`False`, or the
            configuration disables caching.
          recount3.errors.CompatibilityError: If selected resources or feature
            identities cannot be combined unambiguously, or several annotations
            match the counts.
          recount3.errors.MissingRangesError: If no usable source of ranges
            is selected and ranges are required.
          recount3.errors.RangesRetrievalError: If the annotation or sidecar
            cannot be retrieved and ranges are required.
          recount3.errors.RangesParseError: If the annotation or sidecar
            is malformed and ranges are required.
          recount3.errors.RangesCoverageError: If the ranges do not match
            the counted features and ranges are required.
          recount3.errors.RangesError: The base class of the four range errors
            above. Multi-project junction alignment can raise them even with
            fallback enabled.
          recount3.errors.LoadError: If counts or metadata fail to parse.
          recount3.errors.DownloadError: If retrieval fails during count or
            metadata preparation.
          TypeError: If loaded counts or metadata are not DataFrames, or the
            :class:`RangedSummarizedExperiment` constructor rejects input types.

        Examples:
            Attach the matching annotation's gene ranges::

                import recount3 as r3

                bundle = r3.R3ResourceBundle.discover(
                    organism="human", data_source="sra", project="SRP009615"
                )
                rse = bundle.to_ranged_summarized_experiment(
                    genomic_unit="gene"
                )
                rse.row_ranges.seqnames[:3]
                rse.row_data.column_names  # Includes GTF attributes

            Junction ranges need the RR sidecar, which must be asked for::

                bundle = r3.R3ResourceBundle.discover(
                    organism="human",
                    data_source="sra",
                    project="SRP009615",
                    genomic_units=(),
                    junction_exts=("MM", "RR"),
                )
                rse = bundle.to_ranged_summarized_experiment(
                    genomic_unit="junction"
                )
                rse.row_names[0]  # Such as "chr1:14830-14969:-"
        """
        unit = _selection._normalize_genomic_unit(genomic_unit)
        counts, row_data, column_data, ranges, metadata = (
            _experiment._prepare_experiment(
                self.resources,
                experiment_type="se" if allow_fallback_to_se else "rse",
                genomic_unit=unit,
                annotation_extension=annotation_extension,
                join_policy=join_policy,
                metadata_join=metadata_join,
                autoload=autoload,
            )
        )
        try:
            if unit in {"gene", "exon"}:
                annotation = metadata["annotation_extension"]
                annotations = self.resources
                if isinstance(metadata["organism"], str):
                    annotations = _selection._filter_resources(
                        annotations, organism=metadata["organism"]
                    )
                selected = _selection._select_gtf_resource_for_unit(
                    annotations,
                    genomic_unit=unit,
                    annotation_extension=annotation,
                    autoload=autoload,
                )
                if selected is None:
                    raise errors.MissingRangesError(
                        "No matching annotation resource is available."
                    )
                with _ranges._range_file_errors("annotation"):
                    path = selected.ensure_cached(download=autoload)
                if selected.url not in metadata["resource_urls"]:
                    metadata["resource_urls"].append(selected.url)
                self._range_cache = _ranges._annotation_ranges(
                    path,
                    genomic_unit=unit,
                    feature_ids=row_data["feature_id"],
                    index=counts.index,
                    cached=self._range_cache,
                )
                ranges = self._range_cache[1]
                if (
                    ranges[["seqnames", "starts", "ends", "strand"]]
                    .isna()
                    .any()
                    .any()
                ):
                    raise errors.RangesCoverageError(
                        "Annotation does not contain ranges for all "
                        "count feature IDs."
                    )
            elif prefer_rr_junction_coordinates:
                if ranges is None:
                    ranges = _ranges._junction_ranges(
                        self.resources, counts, autoload=autoload
                    )
                    original = list(row_data["feature_id"])
                    counts.index = ranges.index
                    row_data = pd.DataFrame(
                        {"feature_id": list(ranges.index), "mm_row": original},
                        index=ranges.index,
                    )
            else:
                raise errors.MissingRangesError(
                    "prefer_rr_junction_coordinates is False; junction "
                    "ranges require RR coordinates."
                )
        except errors.RangesError as exc:
            reason = _ranges._classify_ranges_failure(
                exc,
                source=(
                    _ranges._RR_SOURCE if unit == "junction" else "annotation"
                ),
            )
            if not allow_fallback_to_se:
                raise type(exc)(
                    f"Could not derive genomic ranges: {reason}. "
                    "Pass allow_fallback_to_se=True to receive a plain "
                    "SummarizedExperiment with no genomic ranges; this neither "
                    "retries retrieval nor repairs a mismatched annotation."
                ) from (exc.__cause__ or exc)
            logging.warning(
                "Falling back to a plain SummarizedExperiment with no "
                "genomic ranges: %s (%s)",
                reason,
                exc,
            )
            metadata["ranges_error"] = str(exc)
            return _experiment._construct_summarized_experiment(
                counts=counts,
                row_data=row_data,
                column_data=column_data,
                assay_name=_default_assay_name(unit, assay_name),
                metadata=metadata,
            )

        extra = ranges.drop(
            columns=["seqnames", "starts", "ends", "strand", "feature_id"],
            errors="ignore",
        )
        row_data = row_data.join(extra)
        return _experiment._construct_ranged_summarized_experiment(
            counts=counts,
            row_data=row_data,
            column_data=column_data,
            ranges=ranges,
            assay_name=_default_assay_name(unit, assay_name),
            metadata=metadata,
        )

    def download(
        self,
        *,
        dest: r3_types.StrPath = ".",
        overwrite: bool = False,
        cache: r3_types.CacheMode = r3_config._DEFAULT_CACHE_MODE,
        max_workers: int = r3_config._DEFAULT_DOWNLOAD_THREADS,
    ) -> None:
        """Download all resources in the bundle to a local destination.

        This method is a convenience wrapper around
        :meth:`recount3.resource.R3Resource.download` for each contained
        resource. Downloading is I/O-bound, so by default the resources are
        fetched concurrently using a pool of worker threads (the same
        mechanism the ``recount3 download`` CLI command uses). For more
        advanced workflows (per-resource event logs, JSONL progress) prefer
        the command-line interface, ``recount3 download``.

        Concurrency is safe because per-resource downloads are coordinated by
        locks keyed by canonical cache destination and per-path locks for
        ``.zip`` archives within one process. Files are materialized
        atomically. These locks do not coordinate processes.
        ``create_rse()`` does not call this method automatically; prefetch
        explicitly to use worker threads before construction.
        See :mod:`recount3.resource` for refresh and failure semantics.
        Unpublished metadata files are skipped when downloading collections.

        Args:
          dest: Destination directory or ``.zip`` path, as a string or any
            :class:`os.PathLike` object such as :class:`pathlib.Path`. When a
            directory is provided, each resource is materialized as a separate
            file under that directory. When a path ending in ``.zip`` is
            provided, resources are written into that archive.
          overwrite: If :data:`True`, replace existing files in directory
            mode. By default, preserve them even when caching is disabled.
          cache: Cache behavior: ``"enable"``, ``"disable"``, or
            ``"update"`` as defined by :data:`recount3.types.CacheMode`.
          max_workers: Maximum number of parallel download threads. Values
            ``<= 1`` download sequentially. The effective worker count is
            also capped at the number of resources in the bundle.

        Raises:
          ValueError: If the cache mode is unknown, or ``dest`` has an
            unsupported format.
          ImportError: If the optional cache backend is selected and
              unavailable.
          recount3.errors.ConfigurationError: If a configured chunk size is
            not positive.
          recount3.errors.DownloadError: If a transfer fails after retries, or
            an existing ``.zip`` destination is not a valid archive.
          recount3.errors.CacheError: If the shared cache registry fails.
          OSError: If the cache or destination cannot be accessed or written.
            With several workers, the first failure is raised after the other
            downloads finish.

        Examples:
            Download a project's counts and metadata into a directory::

                import recount3 as r3

                bundle = r3.R3ResourceBundle.discover(
                    organism="human", data_source="sra", project="SRP009615"
                )
                tables = bundle.filter(
                    resource_type="annotations", invert=True
                )
                tables.download(dest="SRP009615")

            Write everything into one archive::

                bundle.download(dest="SRP009615.zip")
        """
        resources = self.resources

        def download_resource(res: r3_resource.R3Resource) -> None:
            """Download one resource, skipping unpublished collection metadata.

            Args:
                res: Resource to download with the enclosing call's options.

            Raises:
                recount3.errors.DownloadError: If a published file cannot be
                    transferred.
                OSError: If the cache or destination cannot be accessed.
            """
            try:
                res.download(path=dest, cache_mode=cache, overwrite=overwrite)
            except (errors.DownloadError, OSError) as exc:
                if not res._is_unpublished_collection_metadata(exc):
                    raise
                logging.warning("Skipping unpublished metadata: %s", res.url)

        if max_workers <= 1 or len(resources) <= 1:
            for res in resources:
                download_resource(res)
            return

        workers = min(max_workers, len(resources))
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            futures = [pool.submit(download_resource, res) for res in resources]
            for fut in concurrent.futures.as_completed(futures):
                fut.result()  # re-raise the first download error, if any
