API Reference
=============

.. automodule:: recount3

recount3.config
---------------

.. automodule:: recount3.config
   :members:

recount3.resource
-----------------

.. automodule:: recount3.resource
   :members:

recount3.bundle
---------------

.. automodule:: recount3.bundle
   :members:

recount3.search
---------------

.. automodule:: recount3.search
   :members:

recount3.se
-----------

.. automodule:: recount3.se
   :members:

recount3.compute
----------------

.. automodule:: recount3.compute
   :members:

Resource descriptions
---------------------

A description holds the fields that identify one file on a recount3 mirror.
:class:`~recount3.R3ResourceDescription` creates the class registered for the
given ``resource_type``, and :class:`~recount3.resource.R3Resource` downloads
and loads the file.

.. code:: python

   import recount3 as r3

   desc = r3.R3ResourceDescription("data_sources", organism="human")
   path = desc.url_path()  # human/homes_index

.. autoclass:: recount3.R3ResourceDescription
   :members:

.. autoclass:: recount3.R3Annotations
   :members:

.. autoclass:: recount3.R3GeneOrExonCounts
   :members:

.. autoclass:: recount3.R3JunctionCounts
   :members:

.. autoclass:: recount3.R3ProjectMetadata
   :members:

.. autoclass:: recount3.R3BigWig
   :members:

.. autoclass:: recount3.R3DataSources
   :members:

.. autoclass:: recount3.R3DataSourceMetadata
   :members:

.. autoclass:: recount3.R3CollectionMetadata
   :members:

recount3.errors
---------------

.. automodule:: recount3.errors
   :members:

recount3.types
--------------

.. automodule:: recount3.types
   :members:

recount3.BigWigFile
-------------------

Install the ``bigwig`` extra with ``pip install "recount3[bigwig]"`` to read
coverage files. :meth:`~recount3.resource.R3Resource.load` returns a
:class:`~recount3.BigWigFile` for BigWig resources. You can also open a
local file directly.

.. code:: python

   import recount3 as r3

   reader = r3.BigWigFile("example.bw")
   with reader:
       lengths = reader.chroms()
       mean = reader.stats("chr1", 0, 1000, exact=True)[0]

.. autoclass:: recount3.BigWigFile
   :members:
