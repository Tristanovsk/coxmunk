# coding=utf-8
r'''
Refractive index of sea water from the UV to the SWIR (300--2500 nm).

The glint, through the Fresnel reflectance, depends on the refractive index :math:`m` of the water.
:class:`coxmunk.coxmunk.sunglint` takes ``m = 1.334`` by default, the value in the visible; in the SWIR
the index decreases, down to 1.300 at 2190 nm (Sentinel-2 B12), where the Fresnel reflectance at
normal incidence is 17 % lower than with 1.334. :func:`~coxmunk.water.refractive_index` gives the index at any
wavelength, to pass as ``m``:

>>> from coxmunk import sunglint
>>> from coxmunk.water import refractive_index
>>> I, Q, U, V = sunglint(30, 30, 180, m=refractive_index(2190)).sunglint(ws=5)

The default model is the composite of [Harmel2018]_ (used in the GRS atmospheric correction):

* below 800 nm, the parameterization of [QuanFry1995]_, with the temperature and salinity;
* from 800 to 1667 nm, the Sellmeier formula of [Kedenburg2012]_, shifted to meet the first one at 800 nm;
* above 1667 nm, the measurements of [MaxChapados2009]_, shifted to meet the second one at 1667 nm.

The temperature and salinity change the index through the offset of the first part, carried to the
other two (the composite is that of the ``n_harmel`` function of the mie_perso package).

References
----------
.. [Harmel2018] Harmel, T., Chami, M., Tormos, T., Reynaud, N. and Danis, P.-A. (2018). Sunglint
   correction of the Multi-Spectral Instrument (MSI)-SENTINEL-2 imagery over inland and sea waters
   from SWIR bands. *Remote Sens. Environ.*, 204, 308-321.
.. [QuanFry1995] Quan, X. and Fry, E. S. (1995). Empirical equation for the index of refraction of
   seawater. *Appl. Opt.*, 34(18), 3477-3480.
.. [Kedenburg2012] Kedenburg, S., Vieweg, M., Gissibl, T. and Giessen, H. (2012). Linear refractive
   index and absorption measurements of nonlinear optical liquids in the visible and near-infrared
   spectral region. *Opt. Mater. Express*, 2(11), 1588-1611.
.. [MaxChapados2009] Max, J.-J. and Chapados, C. (2009). Isotope effects in liquid water by infrared
   spectroscopy. III. H2O and D2O spectra from 6000 to 0 cm-1. *J. Chem. Phys.*, 131, 184505.
'''
import os

import numpy as np

#: wavelength (nm) where the composite changes from Quan and Fry to Kedenburg et al.
WL_QF_K = 800.
#: wavelength (nm) where the composite changes from Kedenburg et al. to Max and Chapados
WL_K_MC = 1667.

MODELS = ('harmel2018', 'quan_fry1995', 'kedenburg2012', 'max_chapados2009')

_MC2009 = None


def _max_chapados_table():
    global _MC2009
    if _MC2009 is None:
        path = os.path.join(os.path.dirname(__file__), 'data', 'water_index_max_chapados2009.txt')
        wl_um, n = np.loadtxt(path, unpack=True)
        _MC2009 = wl_um * 1e3, n
    return _MC2009


def quan_fry1995(wl, temperature=20., salinity=33.):
    r'''Refractive index of sea water of [QuanFry1995]_, valid from 400 to 700 nm (used up to 800 nm),
    0--30 °C, 0--35 PSU:

    .. math::

        n = n_0 + (n_1 + n_2 T + n_3 T^2) S + n_4 T^2 + \frac{n_5 + n_6 S + n_7 T}{\lambda}
            + \frac{n_8}{\lambda^2} + \frac{n_9}{\lambda^3}

    :param wl: wavelength (nm)
    :param temperature: temperature :math:`T` (°C)
    :param salinity: salinity :math:`S` (PSU)
    '''
    wl, T, S = (np.asarray(a, dtype=float) for a in (wl, temperature, salinity))
    a = (1.31405, 1.779e-4, -1.05e-6, 1.6e-8, -2.02e-6, 15.868, 1.155e-2, -4.23e-3, -4382., 1.1455e6)
    return (a[0] + (a[1] + a[2] * T + a[3] * T ** 2) * S + a[4] * T ** 2
            + (a[5] + a[6] * S + a[7] * T) / wl + a[8] / wl ** 2 + a[9] / wl ** 3)


def kedenburg2012(wl):
    r'''Refractive index of pure water of [Kedenburg2012]_ (Sellmeier formula, 500--1600 nm, 20 °C).

    :param wl: wavelength (nm)
    '''
    l2 = (np.asarray(wl, dtype=float) / 1e3) ** 2
    return np.sqrt(1 + 0.75831 * l2 / (l2 - 0.01007) + 0.08495 * l2 / (l2 - 8.91377))


def max_chapados2009(wl):
    '''Refractive index of pure water measured by [MaxChapados2009]_, interpolated linearly in the
    table (1667--2500 nm); NaN outside.

    :param wl: wavelength (nm)
    '''
    wl_t, n_t = _max_chapados_table()
    return np.interp(np.asarray(wl, dtype=float), wl_t, n_t, left=np.nan, right=np.nan)


def refractive_index(wl, temperature=20., salinity=33., model='harmel2018'):
    r'''
    Real refractive index of sea water at the wavelength ``wl``.

    :param wl: wavelength (nm, vacuum), number or array
    :param temperature: water temperature (°C); changes ``'harmel2018'`` and ``'quan_fry1995'``
    :param salinity: salinity (PSU); changes ``'harmel2018'`` and ``'quan_fry1995'``
    :param model: ``'harmel2018'`` (default, composite valid from 300 to 2500 nm, see :mod:`coxmunk.water`),
        ``'quan_fry1995'``, ``'kedenburg2012'`` or ``'max_chapados2009'`` (pure water, 1667--2500 nm)
    :return: refractive index, shape of the broadcast inputs (a number for numbers); NaN above 2500 nm for
        ``'harmel2018'`` and ``'max_chapados2009'``
    '''
    if model == 'quan_fry1995':
        n = quan_fry1995(wl, temperature, salinity)
    elif model == 'kedenburg2012':
        n = kedenburg2012(wl)
    elif model == 'max_chapados2009':
        n = max_chapados2009(wl)
    elif model == 'harmel2018':
        wl, T, S = np.broadcast_arrays(*(np.asarray(a, dtype=float) for a in (wl, temperature, salinity)))
        offset_k = quan_fry1995(WL_QF_K, T, S) - kedenburg2012(WL_QF_K)
        offset_mc = kedenburg2012(WL_K_MC) + offset_k - max_chapados2009(WL_K_MC)
        n = np.where(wl < WL_QF_K, quan_fry1995(wl, T, S),
                     np.where(wl < WL_K_MC, kedenburg2012(wl) + offset_k, max_chapados2009(wl) + offset_mc))
    else:
        raise ValueError(f'unknown model {model!r}, available: {MODELS}')
    return np.asarray(n)[()]
