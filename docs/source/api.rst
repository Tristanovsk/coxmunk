.. _api:

API reference
=============

The glint model is :class:`coxmunk.coxmunk.sunglint`. The other modules build on it:

* :mod:`coxmunk.slopes`: slope densities and moments, and statistics objects usable as ``stats``;
* :mod:`coxmunk.geometry`: glint angle, facet tilt, specular slopes;
* :mod:`coxmunk.wind`: wind speed retrieval, whitecaps, equivalent wind;
* :mod:`coxmunk.uncertainty`: uncertainty of the glint (slope statistics and wind), glint flags;
* :mod:`coxmunk.water`: refractive index of sea water from 300 to 2500 nm;
* :mod:`coxmunk.foam`: reflectance of the whitecap foam from 300 to 2500 nm;
* :mod:`coxmunk.transmission`: the glint in transmission, seen from under water looking up;
* :mod:`coxmunk.sun`: the limb-darkened solar disk;
* :mod:`coxmunk.kumatage`: the glitter path seen from the sea surface, flat or curved;
* :mod:`coxmunk.surface`: swell spectra and surfaces, glint of a tilted surface, swell rays on a current;
* :mod:`coxmunk.chunks`: the functions above over large maps in pieces, to bound the memory;
* :mod:`coxmunk.sentinel2`: simulation of Sentinel-2 MSI images of the glint (experimental);
* :mod:`coxmunk.visu`: polar plots (``coxmunk[plot]``).

.. autosummary::
   :toctree: coxmunk API
   :template: custom-module-template.rst
   :recursive:

   coxmunk.coxmunk
   coxmunk.slopes
   coxmunk.geometry
   coxmunk.wind
   coxmunk.uncertainty
   coxmunk.water
   coxmunk.foam
   coxmunk.transmission
   coxmunk.sun
   coxmunk.kumatage
   coxmunk.surface
   coxmunk.chunks
   coxmunk.sentinel2
   coxmunk.visu
