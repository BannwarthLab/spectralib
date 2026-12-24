Browse the Dataset
==================

With ``browse_dataset``, you can view the molecular structures alongside their CPL and LUM spectra in your browser. You can either view them online under `rwth-bannwarthlab.pages.git.nrw/spectralib/browse <https://rwth-bannwarthlab.pages.git.nrw/spectralib/browse/>`__ or build a local version yourself. To do this, you have to install ``spectralib`` with the ``browse`` extra (see :doc:`usage`) and run ``browse_dataset`` in the repository folder:

.. code-block:: bash

   pip install -e ".[browse]"
   browse_dataset

To use another port or data folder, see ``browse_dataset --help``. ``browse_dataset --export <folder>`` writes the online version as static files. The GitLab pipeline publishes it with the documentation. In both versions, the molecules are drawn with `xyzrender <https://github.com/aligfellow/xyzrender>`__ (see :doc:`acknowledgments`).

In the local version, you can also upload a spectrum of your own and compare it with the spectrum of the selected system in the dataset.

.. note::
  The online option is a static page that has some restrictions on the structure illustration. With the local build you can rotate the molecules freely, enable/disable display of hydrogen atoms, and compare a spectrum of your own with the dataset. 