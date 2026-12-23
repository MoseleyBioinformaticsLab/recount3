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
"""Resource descriptions and duffel URL-path construction.

This module defines a small set of resource description dataclasses for
recount3. A description is a validated, immutable-ish bundle of parameters
(organism, project, etc.) that can deterministically construct the relative
path to a resource in the repository.

The main entry point is :class:`R3ResourceDescription`, which acts as a
multi-factory: instantiating ``R3ResourceDescription(resource_type=...)``
returns an instance of the registered concrete subclass for that
``resource_type``.

Registered resource types
  ==========================================  ============================
  ``resource_type`` string                    Class
  ==========================================  ============================
  ``"annotations"``                           :class:`R3Annotations`
  ``"count_files_gene_or_exon"``              :class:`R3GeneOrExonCounts`
  ``"count_files_junctions"``                 :class:`R3JunctionCounts`
  ``"metadata_files"``                        :class:`R3ProjectMetadata`
  ``"bigwig_files"``                          :class:`R3BigWig`
  ``"data_sources"``                          :class:`R3DataSources`
  ``"data_source_metadata"``                  :class:`R3DataSourceMetadata`
  ``"collection_metadata"``                   :class:`R3CollectionMetadata`
  ==========================================  ============================

Valid values for the ``organism`` and ``data_source`` fields are exposed as
the module-level constants :data:`VALID_ORGANISMS` and
:data:`VALID_DATA_SOURCES`.

Typical usage example::

  import recount3 as r3

  desc = r3.R3ResourceDescription(
      resource_type="count_files_gene_or_exon",
      organism="human",
      data_source="sra",
      genomic_unit="gene",
      project="SRP107565",
      annotation_extension="G026",
  )
  path = desc.url_path()

  # Resource type can also be passed as the first positional argument:
  desc = r3.R3ResourceDescription("data_sources", organism="human")
"""

from __future__ import annotations

from collections.abc import Callable
import dataclasses
from typing import Any, cast, ClassVar

VALID_ORGANISMS: frozenset[str] = frozenset({"human", "mouse"})
VALID_DATA_SOURCES: frozenset[str] = frozenset({"sra", "gtex", "tcga"})
_VALID_GENOMIC_UNITS: frozenset[str] = frozenset({"gene", "exon"})


def _project_shard(project: str | None) -> str:
    """Return the 2-character directory shard for a project identifier.

    Project-level URLs (counts, junctions, metadata, BigWig) include a
    shard subdirectory derived from the last two characters of the project
    ID to limit directory fanout. For example, project ``SRP009615``
    produces the shard ``"15"``, yielding a path segment like
    ``.../gene_sums/15/SRP009615/...``.

    Args:
        project: Project identifier string (e.g., ``"SRP107565"``) or
            ``None``.

    Returns:
        The final two characters of ``project``. Returns the empty string
        when ``project`` is ``None`` or empty.

    Examples:
        >>> _project_shard("SRP009615")
        '15'
        >>> _project_shard(None)
        ''
    """
    if not project:
        return ""
    return project[-2:]


def _sample_shard(sample: str | None, data_source: str | None) -> str:
    """Return the 2-character directory shard for a BigWig sample identifier.

    BigWig coverage file URLs include a shard subdirectory derived from the
    sample identifier. The offset within the identifier depends on the data
    source:

    * GTEx: uses positions ``[-4:-2]`` (e.g., ``"GTEX-11DXZ-0526-SM-5EQRP"``
      produces ``"EQ"``).
    * SRA / TCGA: uses the final two characters ``[-2:]`` (e.g.,
      ``"SRR387777"`` produces ``"77"``).

    Args:
        sample: Sample identifier string (e.g., ``"SRR387777"`` or
            ``"GTEX-11DXZ-0526-SM-5EQRP"``).
        data_source: Data source identifier (e.g., ``"sra"``, ``"gtex"``).

    Returns:
        An uppercase shard string of at most two characters. An empty or
        missing sample returns an empty string; short identifiers follow
        normal slice semantics and may produce fewer than two characters.

    Examples:
        >>> _sample_shard("SRR387777", "sra")
        '77'
        >>> _sample_shard("GTEX-11DXZ-0526-SM-5EQRP", "gtex")
        'EQ'
        >>> _sample_shard(None, "sra")
        ''
    """
    if not sample:
        return ""
    is_gtex = isinstance(data_source, str) and "gtex" in data_source.lower()
    if is_gtex:
        return sample[-4:-2].upper()
    return sample[-2:].upper()


@dataclasses.dataclass(slots=True)
class _R3CommonFields:
    """Shared field schema for all resource description subclasses.

    Concrete resource description classes inherit from this dataclass to provide
    a uniform attribute surface area across all resource types. This enables
    generic code (e.g., serialization or filtering) to access common attributes
    without special-casing individual description subclasses.

    Only a subset of fields are required for a given resource type; each
    concrete subclass enforces its own required fields in `__post_init__`.

    Attributes:
        resource_type: The resource-type discriminator used by the factory.
        organism: Organism identifier (e.g., "human", "mouse").
        data_source: Source identifier (e.g., "sra", "gtex", "tcga").
        genomic_unit: Unit for feature-count matrices (e.g., "gene", "exon").
        project: Project identifier (e.g., SRP/TCGA project).
        sample: Sample/run identifier used by some resources (e.g., BigWig).
        annotation_extension: Annotation build tag (e.g., "G026").
        junction_type: Junction category selector (e.g., "ALL").
        junction_extension: Junction file format tag (e.g., "MM", "ID", "RR").
        table_name: Metadata table name (e.g., "recount_qc").
        collection: Collection name for collection-scoped resources.

    Examples:
        Fields that a resource type does not use stay None:

        >>> fields = _R3CommonFields("data_sources", organism="human")
        >>> fields.organism, fields.project
        ('human', None)
    """

    resource_type: str
    organism: str | None = None
    data_source: str | None = None
    genomic_unit: str | None = None
    project: str | None = None
    sample: str | None = None
    annotation_extension: str | None = None
    junction_type: str | None = None
    junction_extension: str | None = None
    table_name: str | None = None
    collection: str | None = dataclasses.field(default=None, kw_only=True)


class R3ResourceDescription:
    """Abstract base class and multi-factory for recount3 resource descriptors.

    Instantiate this class with a ``resource_type`` to obtain an instance of
    the registered concrete subclass.

    Concrete subclasses should:

    - Inherit from both ``_R3CommonFields`` and ``R3ResourceDescription``.
    - Validate required parameters in ``__post_init__``.
    - Implement ``url_path()`` to return the duffel-relative path.

    Attributes:
        _TYPE_REGISTRY: Mapping from resource-type strings to concrete
            classes. Mutable to allow dynamic registration.
        _RESOURCE_TYPE: Registration string key. Injected into concrete
            subclasses by the ``register_type()`` decorator.
        resource_type: Resource-type discriminator. Declared here for
            static typing; implemented by ``_R3CommonFields``.

    Examples:
        >>> import recount3 as r3
        >>> desc = r3.R3ResourceDescription(
        ...     resource_type="annotations",
        ...     organism="human",
        ...     genomic_unit="gene",
        ...     annotation_extension="G026",
        ... )
        >>> isinstance(desc, r3.R3Annotations)
        True
        >>> desc.url_path()
        'human/annotations/gene_sums/human.gene_sums.G026.gtf.gz'
    """

    _TYPE_REGISTRY: ClassVar[dict[str, type[R3ResourceDescription]]] = {}
    _RESOURCE_TYPE: str
    resource_type: str

    def __new__(  # noqa: PYI034 - The factory returns registered subclasses.
        cls,
        *args: Any,
        **kwargs: Any,
    ) -> R3ResourceDescription:
        """Constructs and returns an instance of the appropriate subclass.

        The factory accepts the resource type either as:
        - keyword argument `resource_type=...`, or
        - the first positional argument.

        Args:
            *args: Optional positional arguments; if present, `args[0]` may
                supply the resource type.
            **kwargs: Keyword arguments used to initialize the selected
                dataclass subclass.

        Returns:
            An instance of the concrete subclass registered for the selected
            resource type.

        Raises:
            KeyError: If ``resource_type`` is missing or empty, or a field that
                the selected type requires is missing or empty.
            ValueError: If ``resource_type`` is not registered or a field value
                is invalid.
            TypeError: If a keyword argument is not a description field.

        Examples:
            >>> import recount3 as r3
            >>> factory = r3.R3ResourceDescription
            >>> desc = factory("data_sources", organism="mouse")
            >>> type(desc).__name__
            'R3DataSources'
            >>> factory("genomes", organism="mouse")
            Traceback (most recent call last):
                ...
            ValueError: Unsupported resource_type: 'genomes'
        """
        if cls is not R3ResourceDescription:
            return super().__new__(cls)

        resource_type = kwargs.get("resource_type")
        if resource_type is None and args:
            resource_type = args[0]

        if not resource_type:
            raise KeyError(
                "resource_type is required to construct R3ResourceDescription."
            )

        subcls = cls._TYPE_REGISTRY.get(str(resource_type))
        if subcls is None:
            raise ValueError(f"Unsupported resource_type: {resource_type!r}")

        return cast(
            "R3ResourceDescription",
            object.__new__(subcls),
        )

    @classmethod
    def register_type(
        cls,
        resource_type: str,
    ) -> Callable[[type[R3ResourceDescription]], type[R3ResourceDescription]]:
        """Registers a concrete subclass for a given `resource_type`.

        This decorator binds `resource_type` to the provided subclass and also
        sets an internal `_RESOURCE_TYPE` attribute on that subclass.

        Args:
            resource_type: Resource-type string used as the factory key.

        Returns:
            A decorator that registers the decorated subclass.

        Example:
            Concrete subclasses register themselves at definition time, from
            inside this module, where the base class and the shared field
            mixin are in scope::

                @R3ResourceDescription.register_type("annotations")
                @dataclasses.dataclass(slots=True)
                class R3Annotations(_R3CommonFields, R3ResourceDescription):
                    ...
        """

        def _decorator(
            subcls: type[R3ResourceDescription],
        ) -> type[R3ResourceDescription]:
            """Register a subclass under the enclosing ``resource_type``.

            Args:
                subcls: Concrete description class.

            Returns:
                The same class, with ``_RESOURCE_TYPE`` set.
            """
            cls._TYPE_REGISTRY[resource_type] = subcls
            subcls._RESOURCE_TYPE = resource_type
            return subcls

        return _decorator

    def _require(self, *names: str) -> None:
        """Ensures that the given attributes are present and non-empty.

        Args:
            *names: Attribute names to validate.

        Raises:
            KeyError: If any named attribute is None or the empty string.

        Examples:
            >>> desc = R3DataSources("data_sources", organism="human")
            >>> desc._require("organism")
            >>> desc._require("organism", "project")
            Traceback (most recent call last):
                ...
            KeyError: 'Missing required field: project'
        """
        for name in names:
            if getattr(self, name, None) in (None, ""):
                raise KeyError(f"Missing required field: {name}")

    def _check_organism(self) -> None:
        """Validates that `organism` is one of the supported values.

        Raises:
            ValueError: If `organism` is not in `VALID_ORGANISMS`.

        Examples:
            >>> R3DataSources("data_sources", organism="rat")
            Traceback (most recent call last):
                ...
            ValueError: Invalid organism: 'rat'
        """
        organism = getattr(self, "organism", None)
        if organism not in VALID_ORGANISMS:
            raise ValueError(f"Invalid organism: {organism!r}")

    def _check_data_source(self) -> None:
        """Validates that `data_source` is one of the supported values.

        Raises:
            ValueError: If `data_source` is not in `VALID_DATA_SOURCES`.

        Examples:
            >>> R3DataSourceMetadata(
            ...     "data_source_metadata", organism="human", data_source="geo"
            ... )
            Traceback (most recent call last):
                ...
            ValueError: Invalid data_source: 'geo'
        """
        data_source = getattr(self, "data_source", None)
        if data_source not in VALID_DATA_SOURCES:
            raise ValueError(f"Invalid data_source: {data_source!r}")

    def _check_genomic_unit(self) -> None:
        """Validates that `genomic_unit` is one of the supported values.

        Raises:
            ValueError: If `genomic_unit` is not in `_VALID_GENOMIC_UNITS`.

        Examples:
            >>> R3Annotations(
            ...     "annotations",
            ...     organism="human",
            ...     genomic_unit="transcript",
            ...     annotation_extension="G026",
            ... )
            Traceback (most recent call last):
                ...
            ValueError: Invalid genomic_unit: 'transcript'
        """
        unit = getattr(self, "genomic_unit", None)
        if unit not in _VALID_GENOMIC_UNITS:
            raise ValueError(f"Invalid genomic_unit: {unit!r}")

    def url_path(self) -> str:
        """Return the duffel-relative URL path for this resource.

        `R3ResourceDescription` is a multi-factory and abstract interface:
        calling ``R3ResourceDescription(resource_type=...)`` returns an
        instance of a concrete registered subclass (e.g. `R3Annotations`).
        Those subclasses implement `url_path()` to construct a deterministic
        path within the duffel repository layout.

        This base-class method is not expected to be called directly; it
        exists to document the interface and provide a consistent method name
        across all description types.

        Implementations must return a path without a leading slash. Callers
        should join this value onto the configured base URL (and add any
        separators as needed).

        Returns:
            A duffel-relative path string, no leading slash.

        Raises:
            NotImplementedError: Always, in the base class. Concrete subclasses
                override this method.

        Examples:
            >>> import recount3 as r3
            >>> desc = r3.R3DataSources("data_sources", organism="human")
            >>> desc.url_path()
            'human/homes_index'
        """
        raise NotImplementedError


@R3ResourceDescription.register_type("annotations")
@dataclasses.dataclass(slots=True)
class R3Annotations(_R3CommonFields, R3ResourceDescription):
    """Descriptor for annotation GTF files.

    Required fields:
      - organism
      - genomic_unit
      - annotation_extension

    Duffel layout:
      {organism}/annotations/{genomic_unit}_sums/
        {organism}.{genomic_unit}_sums.{annotation_extension}.gtf.gz

    Examples:
        >>> import recount3 as r3
        >>> desc = r3.R3Annotations(
        ...     resource_type="annotations",
        ...     organism="human",
        ...     genomic_unit="gene",
        ...     annotation_extension="G026",
        ... )
        >>> print(desc.url_path())
        human/annotations/gene_sums/human.gene_sums.G026.gtf.gz
    """

    def __post_init__(self) -> None:
        """Validate the required fields.

        Raises:
            KeyError: If ``organism``, ``genomic_unit``, or
                ``annotation_extension`` is missing or empty.
            ValueError: If ``organism`` or ``genomic_unit`` is not supported.
        """
        self._require("organism", "genomic_unit", "annotation_extension")
        self._check_organism()
        self._check_genomic_unit()

    def url_path(self) -> str:
        """Return the duffel-relative URL path for this resource.

        Returns:
            A path without a leading slash, laid out as shown in the class
            description.
        """
        return (
            f"{self.organism}/annotations/{self.genomic_unit}_sums/"
            f"{self.organism}.{self.genomic_unit}_sums."
            f"{self.annotation_extension}.gtf.gz"
        )


@R3ResourceDescription.register_type("count_files_gene_or_exon")
@dataclasses.dataclass(slots=True)
class R3GeneOrExonCounts(_R3CommonFields, R3ResourceDescription):
    """Descriptor for per-project gene/exon count matrices.

    Required fields:
      - organism
      - data_source
      - genomic_unit
      - project
      - annotation_extension

    Duffel layout:
      {organism}/data_sources/{data_source}/{genomic_unit}_sums/
        {_project_shard(project)}/{project}/
        {data_source}.{genomic_unit}_sums.{project}.{annotation_extension}.gz

    Examples:
        >>> import recount3 as r3
        >>> desc = r3.R3GeneOrExonCounts(
        ...     resource_type="count_files_gene_or_exon",
        ...     organism="human",
        ...     data_source="sra",
        ...     genomic_unit="gene",
        ...     project="SRP009615",
        ...     annotation_extension="G026",
        ... )
        >>> folder, _, filename = desc.url_path().rpartition("/")
        >>> print(folder)
        human/data_sources/sra/gene_sums/15/SRP009615
        >>> print(filename)
        sra.gene_sums.SRP009615.G026.gz
    """

    def __post_init__(self) -> None:
        """Validate the required fields.

        Raises:
            KeyError: If ``organism``, ``data_source``, ``genomic_unit``,
                ``project``, or ``annotation_extension`` is missing or empty.
            ValueError: If ``organism``, ``data_source``, or ``genomic_unit`` is
                not supported.
        """
        self._require(
            "organism",
            "data_source",
            "genomic_unit",
            "project",
            "annotation_extension",
        )
        self._check_organism()
        self._check_data_source()
        self._check_genomic_unit()

    def url_path(self) -> str:
        """Return the duffel-relative URL path for this resource.

        Returns:
            A path without a leading slash, laid out as shown in the class
            description.
        """
        return (
            f"{self.organism}/data_sources/{self.data_source}/"
            f"{self.genomic_unit}_sums/"
            f"{_project_shard(self.project)}/{self.project}/"
            f"{self.data_source}.{self.genomic_unit}_sums.{self.project}."
            f"{self.annotation_extension}.gz"
        )


@R3ResourceDescription.register_type("count_files_junctions")
@dataclasses.dataclass(slots=True)
class R3JunctionCounts(_R3CommonFields, R3ResourceDescription):
    """Descriptor for per-project junction count files.

    Required fields:
      - organism
      - data_source
      - project
      - junction_type
      - junction_extension

    Duffel layout:
      {organism}/data_sources/{data_source}/junctions/
        {_project_shard(project)}/{project}/
        {data_source}.junctions.{project}.{junction_type}.
        {junction_extension}.gz

    Examples:
        >>> import recount3 as r3
        >>> desc = r3.R3JunctionCounts(
        ...     resource_type="count_files_junctions",
        ...     organism="human",
        ...     data_source="sra",
        ...     project="SRP009615",
        ...     junction_type="ALL",
        ...     junction_extension="MM",
        ... )
        >>> folder, _, filename = desc.url_path().rpartition("/")
        >>> print(folder)
        human/data_sources/sra/junctions/15/SRP009615
        >>> print(filename)
        sra.junctions.SRP009615.ALL.MM.gz
    """

    def __post_init__(self) -> None:
        """Validate the required fields.

        Raises:
            KeyError: If ``organism``, ``data_source``, ``project``,
                ``junction_type``, or ``junction_extension`` is missing or
                empty.
            ValueError: If ``organism`` or ``data_source`` is not supported.
        """
        self._require(
            "organism",
            "data_source",
            "project",
            "junction_type",
            "junction_extension",
        )
        self._check_organism()
        self._check_data_source()

    def url_path(self) -> str:
        """Return the duffel-relative URL path for this resource.

        Returns:
            A path without a leading slash, laid out as shown in the class
            description.
        """
        return (
            f"{self.organism}/data_sources/{self.data_source}/junctions/"
            f"{_project_shard(self.project)}/{self.project}/"
            f"{self.data_source}.junctions.{self.project}."
            f"{self.junction_type}.{self.junction_extension}.gz"
        )


@R3ResourceDescription.register_type("metadata_files")
@dataclasses.dataclass(slots=True)
class R3ProjectMetadata(_R3CommonFields, R3ResourceDescription):
    """Descriptor for per-project metadata tables.

    Required fields:
      - organism
      - data_source
      - project
      - table_name

    Duffel layout:
      {organism}/data_sources/{data_source}/metadata/
        {_project_shard(project)}/{project}/
        {data_source}.{table_name}.{project}.MD.gz

    Examples:
        >>> import recount3 as r3
        >>> desc = r3.R3ProjectMetadata(
        ...     resource_type="metadata_files",
        ...     organism="human",
        ...     data_source="sra",
        ...     project="SRP009615",
        ...     table_name="recount_qc",
        ... )
        >>> folder, _, filename = desc.url_path().rpartition("/")
        >>> print(folder)
        human/data_sources/sra/metadata/15/SRP009615
        >>> print(filename)
        sra.recount_qc.SRP009615.MD.gz
    """

    def __post_init__(self) -> None:
        """Validate the required fields.

        Raises:
            KeyError: If ``organism``, ``data_source``, ``project``, or
                ``table_name`` is missing or empty.
            ValueError: If ``organism`` or ``data_source`` is not supported.
        """
        self._require("organism", "data_source", "project", "table_name")
        self._check_organism()
        self._check_data_source()

    def url_path(self) -> str:
        """Return the duffel-relative URL path for this resource.

        Returns:
            A path without a leading slash, laid out as shown in the class
            description.
        """
        return (
            f"{self.organism}/data_sources/{self.data_source}/metadata/"
            f"{_project_shard(self.project)}/{self.project}/"
            f"{self.data_source}.{self.table_name}.{self.project}.MD.gz"
        )


@R3ResourceDescription.register_type("bigwig_files")
@dataclasses.dataclass(slots=True)
class R3BigWig(_R3CommonFields, R3ResourceDescription):
    """Descriptor for per-sample BigWig coverage files.

    Required fields:
      - organism
      - data_source
      - project
      - sample

    Duffel layout:
      {organism}/data_sources/{data_source}/base_sums/
        {_project_shard(project)}/{project}/
        {_sample_shard(sample, data_source)}/
        {data_source}.base_sums.{project}_{sample}.ALL.bw

    The sample shard subdirectory uses a different offset for GTEx samples
    compared to SRA/TCGA samples; see :func:`_sample_shard`.

    Examples:
        >>> import recount3 as r3
        >>> desc = r3.R3BigWig(
        ...     resource_type="bigwig_files",
        ...     organism="human",
        ...     data_source="sra",
        ...     project="SRP009615",
        ...     sample="SRR387777",
        ... )
        >>> folder, _, filename = desc.url_path().rpartition("/")
        >>> print(folder)
        human/data_sources/sra/base_sums/15/SRP009615/77
        >>> print(filename)
        sra.base_sums.SRP009615_SRR387777.ALL.bw
    """

    def __post_init__(self) -> None:
        """Validate the required fields.

        Raises:
            KeyError: If ``organism``, ``data_source``, ``project``, or
                ``sample`` is missing or empty.
            ValueError: If ``organism`` or ``data_source`` is not supported.
        """
        self._require("organism", "data_source", "project", "sample")
        self._check_organism()
        self._check_data_source()

    def url_path(self) -> str:
        """Return the duffel-relative URL path for this resource.

        Returns:
            A path without a leading slash, laid out as shown in the class
            description.
        """
        shard = _sample_shard(self.sample, self.data_source)
        return (
            f"{self.organism}/data_sources/{self.data_source}/base_sums/"
            f"{_project_shard(self.project)}/{self.project}/{shard}/"
            f"{self.data_source}.base_sums.{self.project}_{self.sample}.ALL.bw"
        )


@R3ResourceDescription.register_type("data_sources")
@dataclasses.dataclass(slots=True)
class R3DataSources(_R3CommonFields, R3ResourceDescription):
    """Descriptor for the organism-level data-source index (homes_index).

    Required fields:
      - organism

    Duffel layout:
      {organism}/homes_index

    Examples:
        >>> import recount3 as r3
        >>> desc = r3.R3DataSources(
        ...     resource_type="data_sources",
        ...     organism="human",
        ... )
        >>> print(desc.url_path())
        human/homes_index
    """

    def __post_init__(self) -> None:
        """Validate the required fields.

        Raises:
            KeyError: If ``organism`` is missing or empty.
            ValueError: If ``organism`` is not supported.
        """
        self._require("organism")
        self._check_organism()

    def url_path(self) -> str:
        """Return the duffel-relative URL path for this resource.

        Returns:
            A path without a leading slash, laid out as shown in the class
            description.
        """
        return f"{self.organism}/homes_index"


@R3ResourceDescription.register_type("data_source_metadata")
@dataclasses.dataclass(slots=True)
class R3DataSourceMetadata(_R3CommonFields, R3ResourceDescription):
    """Descriptor for source-level metadata listings.

    Required fields:
      - organism
      - data_source

    Duffel layout:
      {organism}/data_sources/{data_source}/metadata/
        {data_source}.recount_project.MD.gz

    Examples:
        >>> import recount3 as r3
        >>> desc = r3.R3DataSourceMetadata(
        ...     resource_type="data_source_metadata",
        ...     organism="human",
        ...     data_source="sra",
        ... )
        >>> print(desc.url_path())
        human/data_sources/sra/metadata/sra.recount_project.MD.gz
    """

    def __post_init__(self) -> None:
        """Validate the required fields.

        Raises:
            KeyError: If ``organism`` or ``data_source`` is missing or empty.
            ValueError: If ``organism`` or ``data_source`` is not supported.
        """
        self._require("organism", "data_source")
        self._check_organism()
        self._check_data_source()

    def url_path(self) -> str:
        """Return the duffel-relative URL path for this resource.

        Returns:
            A path without a leading slash, laid out as shown in the class
            description.
        """
        return (
            f"{self.organism}/data_sources/{self.data_source}/metadata/"
            f"{self.data_source}.recount_project.MD.gz"
        )


@R3ResourceDescription.register_type("collection_metadata")
@dataclasses.dataclass(slots=True)
class R3CollectionMetadata(_R3CommonFields, R3ResourceDescription):
    """Descriptor for per-collection metadata tables.

    Required fields:
      - organism
      - collection
      - table_name

    Duffel layout:
      {organism}/collections/{collection}/metadata/
        {collection}.{table_name}.gz

    The table name is ``"recount_project"`` for membership or ``"custom"``
    for curator-supplied metadata.

    Examples:
        >>> import recount3 as r3
        >>> desc = r3.R3CollectionMetadata(
        ...     resource_type="collection_metadata",
        ...     organism="human",
        ...     collection="ccle",
        ...     table_name="custom",
        ... )
        >>> print(desc.url_path())
        human/collections/ccle/metadata/ccle.custom.gz
    """

    def __post_init__(self) -> None:
        """Validate the required fields.

        Raises:
            KeyError: If ``organism``, ``collection``, or ``table_name`` is
                missing or empty.
            ValueError: If ``organism`` is not supported, ``collection`` is not
                a single URL path segment, or ``table_name`` is neither
                ``"recount_project"`` nor ``"custom"``.
        """
        self._require("organism", "collection", "table_name")
        self._check_organism()
        if self.collection in {".", ".."} or any(
            char in "/\\?#%" or char.isspace() or ord(char) < 32
            for char in str(self.collection)
        ):
            raise ValueError(f"Invalid collection: {self.collection!r}")
        if self.table_name not in {"recount_project", "custom"}:
            raise ValueError(f"Invalid collection table: {self.table_name!r}")

    def url_path(self) -> str:
        """Return the duffel-relative URL path for this resource.

        Returns:
            A path without a leading slash, laid out as shown in the class
            description.
        """
        return (
            f"{self.organism}/collections/{self.collection}/metadata/"
            f"{self.collection}.{self.table_name}.gz"
        )
