recount3
========

.. image:: https://img.shields.io/pypi/l/recount3.svg
   :target: https://github.com/MoseleyBioinformaticsLab/recount3/blob/main/LICENSE
   :alt: The Clear BSD License with Extra Clause

.. image:: https://img.shields.io/pypi/v/recount3.svg
   :target: https://pypi.org/project/recount3
   :alt: Current library version

.. image:: https://img.shields.io/pypi/pyversions/recount3.svg
   :target: https://pypi.org/project/recount3
   :alt: Supported Python versions

.. image:: https://codecov.io/gh/MoseleyBioinformaticsLab/recount3/branch/main/graph/badge.svg
   :target: https://codecov.io/gh/MoseleyBioinformaticsLab/recount3
   :alt: CodeCov

.. image:: https://img.shields.io/badge/DOI-10.1186%2Fs12864--026--13499--9-blue.svg
   :target: https://doi.org/10.1186/s12864-026-13499-9
   :alt: BMC Genomics publication

.. image:: https://img.shields.io/github/stars/MoseleyBioinformaticsLab/recount3.svg?style=social&label=Star
   :target: https://github.com/MoseleyBioinformaticsLab/recount3
   :alt: GitHub project

|

``recount3`` is a typed Python library and command-line tool for the `recount3`_
data repository, a uniformly processed collection of RNA-seq studies spanning
tens of thousands of human and mouse samples from SRA, GTEx, and TCGA. It
discovers, downloads, and assembles recount3 resources into analysis-ready
objects. These resources include gene, exon, and junction count matrices,
sample metadata, genome annotations, and BigWig coverage files.

The package provides two interfaces:

* A Python library that loads count matrices, sample metadata, and genomic
  coordinates and can assemble them into BiocPy ``SummarizedExperiment`` and
  ``RangedSummarizedExperiment`` objects. It provides recount3-compatible
  scaling and normalization utilities (approximate read counts, AUC- and
  mapped-reads-based scaling, and TPM).
* A command-line tool (``recount3``) that implements a
  discover -> manifest -> materialize workflow for scripts and pipelines. It
  emits JSONL/TSV manifests and materializes resources to a directory or a
  ``.zip`` archive with parallel downloads.


.. contents:: Contents
   :local:
   :backlinks: none


Links
~~~~~

   * recount3 @ GitHub_
   * recount3 @ PyPI_
   * Documentation @ Pages_
   * Questions & bug reports @ Issues_
   * `recount3 study explorer`_ (browse available studies interactively)


Installation
~~~~~~~~~~~~

Choose the core package or install it with all optional features. The core
package supports Python 3.10 through 3.15. Check Dependencies_ for the
platform requirements of ``all`` and the individual extras.

.. code:: bash

   python3 -m pip install recount3         # Core API and CLI
   python3 -m pip install "recount3[all]"  # All optional features

To install selected extras together, separate their names with commas, as in
``recount3[biocpy,parquet]``.

On Windows, substitute ``py -3 -m pip install ...``. Upgrade an existing
installation with ``python3 -m pip install --upgrade recount3``.


.. _recount3-dependencies:

Dependencies
~~~~~~~~~~~~

A ✓ marks a tested combination. **≤3.14** means testing on that platform
excludes Python 3.15.

=============================  ===================  =====  =====  ========
Install target                 Feature              Linux  macOS  Windows
=============================  ===================  =====  =====  ========
``recount3``                   Core API and CLI     ✓      ✓      ✓
``recount3[biocpy]``           BiocPy experiments   ✓      ✓      May fail
``recount3[bigwig]``           BigWig coverage      ✓      Build  Build
``recount3[parquet]``          Parquet output       ✓      ✓      ✓
``recount3[anndata]``          AnnData (.h5ad)      ≤3.14  ≤3.14  May fail
``recount3[pybiocfilecache]``  Shared cache with R  ✓      ✓      ✓
``recount3[all]``              All five extras      ≤3.14  Build  May fail
=============================  ===================  =====  =====  ========

* **Build** means pip may need to build ``pybigwig`` from source on
  macOS or Windows.
* On Windows, installing ``biocpy``, ``anndata``, or ``all`` **may fail**
  because ``iranges`` has no Windows wheels and may not build from source.
* On **Python 3.15**, ``h5py`` has no wheels. Installing ``anndata`` or
  ``all`` requires the HDF5 C library to build ``h5py`` from source.

===================  =================================  ========================
Core or extra        Direct dependencies                What it enables
===================  =================================  ========================
Core                 | ``numpy>=2.0,<3.0``              | Discovery, manifests,
                     | ``pandas>=2.2.2,<4.0``           | downloads, matrix
                     | ``scipy>=1.13,<2.0``             | stacking, CLI export
                                                        | to CSV, TSV, or TSV.gz
``biocpy``           | ``biocframe>=0.8.2``             | ``create_rse()`` and
                     | ``genomicranges>=0.8.5``         | ``.pkl`` output from
                     | ``summarizedexperiment>=0.8.1``  | ``bundle se`` and
                                                        | ``bundle rse``
``bigwig``           ``pybigwig>=0.3.18``               BigWig coverage
``parquet``          ``pyarrow>=23.0.1``                Parquet export
``anndata``          | ``anndata>=0.11``                | AnnData conversion
                     | ``delayedarray>=0.5.2``          | and ``.h5ad`` export
                     | ``recount3[biocpy]``
``pybiocfilecache``  ``pybiocfilecache>=0.8.1,<0.9``    | Shared downloads with
                                                        | R's BiocFileCache
``all``              All five extras above              All optional features
===================  =================================  ========================

For Parquet export, pandas can also use a compatible ``fastparquet``
installation.

The ``dev`` and ``docs`` extras provide the test and documentation toolchains.
See the `contributing guide`_ for setup.

See `Cache and configuration`_ for shared-cache setup, directory overrides,
maintenance, and benchmarks.


The three-layer API
~~~~~~~~~~~~~~~~~~~

``recount3`` exposes the same workflow at three levels of abstraction, so a
single project can be assembled in one call while multi-project or custom
workflows retain full control:

* **High level.** ``create_rse()`` builds one project into a
  ``RangedSummarizedExperiment`` and performs discovery, downloading, metadata
  merging, and range assembly in a single call.
* **Mid level.** ``R3ResourceBundle`` is a filterable container of resources
  for combining multiple projects, selecting subsets, and stacking matrices.
* **Low level.** ``R3Resource`` represents a single file and manages its URL,
  cache entry, and parser.

See the Tutorial_ for a complete walkthrough.


Quickstart
~~~~~~~~~~

To find a study you want to use, browse the `recount3 study explorer`_, then
use the study's project identifier and organism in the Python or CLI examples
below. Set ``data_source`` to match the source shown in the explorer's
``project_home``.

Python API
----------

The ``biocpy`` extra (see Dependencies_) enables assembly of a project into
a ``RangedSummarizedExperiment``.

.. code:: python

   >>> import recount3 as r3
   >>>
   >>> rse = r3.create_rse(
   ...     project="SRP009615",
   ...     organism="human",
   ...     annotation_label="gencode_v26",
   ... )
   >>> rse.shape
   (63856, 12)

For multi-project or custom workflows, use the bundle layer to filter
resources and stack matrices directly:

.. code:: python

   >>> import recount3 as r3
   >>>
   >>> bundle = r3.R3ResourceBundle.discover(
   ...     organism="human",
   ...     data_source="sra",
   ...     project="SRP009615",
   ... )
   >>> print(f"Found {len(bundle.resources)} resources.")
   Found 10 resources.
   >>>
   >>> gene_counts = bundle.filter(
   ...     resource_type="count_files_gene_or_exon",
   ...     genomic_unit="gene",
   ...     annotation_extension="G026",
   ... ).stack_count_matrices(compat="feature")
   >>> gene_counts.shape
   (63856, 12)

.. _recount3-cli-quickstart:

Command-line tool
-----------------

Discover resources, write a JSONL manifest, and download in parallel:

.. code:: bash

   # Search for gene-level count files and write a manifest.
   recount3 search gene-exon \
       organism=human data_source=sra genomic_unit=gene project=SRP009615 \
       --format=jsonl > manifest.jsonl

   # Materialize all resources from the manifest (8 parallel jobs).
   recount3 download --from=manifest.jsonl --dest=./downloads --jobs=8

Because both subcommands operate on JSONL via standard streams, search and
download compose into a single pipeline without an intermediate file:

.. code:: bash

   recount3 search annotations \
       organism=human genomic_unit=gene annotation_extension=G026 \
       --format=jsonl | \
   recount3 download --from=- --dest=./annotations

Stack the count matrices in the first manifest using the core package.

.. code:: bash

   recount3 bundle stack-counts --from=manifest.jsonl --out=counts.tsv.gz

With the ``biocpy`` extra, use a project manifest that includes genomic
annotations to build a ranged experiment. See Dependencies_ for other
output formats.

.. code:: bash

   recount3 search project \
       organism=human data_source=sra project=SRP009615 \
       genomic_unit=gene annotation_extension=G026 \
       --format=jsonl > experiment.jsonl
   recount3 bundle rse --from=experiment.jsonl --genomic-unit=gene --out=rse.pkl

**Note:** Read the full documentation on Pages_ for the complete API reference,
the CLI guide, and worked examples.


.. _recount3-mirrors:

Data mirrors
~~~~~~~~~~~~

recount3 publishes the same relative file layout on several interchangeable
public mirrors. ``recount3`` targets this layout rather than any single host, so
selecting a different mirror requires only a change to the base URL (the
``RECOUNT3_URL`` environment variable, the ``--base-url`` CLI flag, or the
``base_url`` field of ``recount3.config.Config``):

==============================  =======================================================
Mirror                          Base URL
==============================  =======================================================
Duffel load balancer (default)  ``http://duffel.rail.bio/recount3/``
AWS Open Data                   ``https://recount-opendata.s3.amazonaws.com/recount3/release/``
JHU IDIES (Dataverse)           ``https://data.idies.jhu.edu/recount3/data/``
==============================  =======================================================


Questions, Feature Requests, and Bug Reports
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Please submit questions, feature requests, and bug reports on Issues_.


License
~~~~~~~

This package is distributed under `The Clear BSD License with Extra Clause
<https://github.com/MoseleyBioinformaticsLab/recount3/blob/main/LICENSE>`_.


Citation
~~~~~~~~

When using the ``recount3`` Python package in published work, please cite:

* Alsalihi, A., Flight, R.M. & Moseley, H.N.B. The recount3 Python package for
  programmatic access to uniformly processed RNA-seq data. *BMC Genomics*
  (2026). https://doi.org/10.1186/s12864-026-13499-9

If your work uses the recount3 data resource, please also cite the original
recount3 publication:

* Wilks, C., Zheng, S.C., Chen, F.Y. *et al.* recount3: summaries and queries
  for large-scale RNA-seq expression and splicing. *Genome Biol* 22, 323
  (2021). https://doi.org/10.1186/s13059-021-02533-6

.. _recount3: https://rna.recount.bio
.. _recount3 study explorer: https://jhubiostatistics.shinyapps.io/recount3-study-explorer/
.. _GitHub: https://github.com/MoseleyBioinformaticsLab/recount3
.. _PyPI: https://pypi.org/project/recount3
.. _Pages: https://moseleybioinformaticslab.github.io/recount3/
.. _Tutorial: https://moseleybioinformaticslab.github.io/recount3/tutorial.html
.. _Issues: https://github.com/MoseleyBioinformaticsLab/recount3/issues
.. _contributing guide: https://github.com/MoseleyBioinformaticsLab/recount3/blob/main/CONTRIBUTING.rst
.. _Cache and configuration: https://moseleybioinformaticslab.github.io/recount3/tutorial.html#cache-and-configuration
