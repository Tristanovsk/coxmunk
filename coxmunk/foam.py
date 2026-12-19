# coding=utf-8
r'''
Reflectance of the whitecap foam from the visible to the SWIR (300--2500 nm).

The foam of the whitecaps adds to the reflectance of the sea surface the term :math:`f_f\, R_{wc}(\lambda)`, with
:math:`f_f` the fraction of the surface covered by whitecaps (:func:`coxmunk.wind.whitecap_coverage`) and
:math:`R_{wc}` the effective reflectance of the foam, assumed Lambertian and unpolarized. :func:`foam_reflectance`
gives

.. math::

    R_{wc}(\lambda) = R_{wc}^{vis}\, a_{wc}(\lambda)

with :math:`R_{wc}^{vis} = 0.22` the effective reflectance in the visible of [Koepke1984]_ (foam patches and
streaks, with the efficiency factor of the ageing foam) and :math:`a_{wc}(\lambda)` the spectral factor relative to
the visible (:func:`spectral_factor`), 1 at 550 nm. The water inside and around the bubbles absorbs the light in the
near infrared and the SWIR, so that the foam reflectance decreases with the absorption coefficient of water:

* ``'dierssen2019'`` (default): the third-order polynomial in :math:`x = \log_{10} a_w` of [Dierssen2019]_
  (hyperspectral measurements from 400 to 2500 nm in Long Island Sound), normalized at 550 nm, with the absorption
  coefficient :math:`a_w = 4\pi k / \lambda` of liquid water from the imaginary index :math:`k` of
  [Segelstein1981]_ (:func:`water_absorption`):

  .. math::

      R_f(\%) = 0.47 x^3 - 1.62 x^2 - 8.66 x + 31.81

  This is the polynomial of Figs. 3B and 4A of [Dierssen2019]_; Eq. 7 of the paper prints :math:`+8.66 x`, which
  makes the reflectance grow with the absorption and is a typo. It is fitted for :math:`a_w` from about 0.01 to
  :math:`10^4` m\ :sup:`-1` and decreases between its turning points, 0.026 and 7600 m\ :sup:`-1`: the factor
  reaches 1.01 at 441 nm, and the reflectance rises from 1.28 % to 1.5 % in the core of the 1932 nm water band;

* ``'frouin1996'``: the measurements of [Frouin1996]_ in the surf zone: the foam reflectance is constant from 440 to
  650 nm and decreases, relative to 440 nm, by 40 % at 850 nm, 50 % at 1020 nm and 85 % at 1650 nm; interpolated
  linearly in wavelength between these values (1 below 650 nm, NaN above 1650 nm, where it was not measured).

The two agree within 0.08 at 665, 865, 1020 and 1650 nm (0.90 and 0.97, 0.64 and 0.59, 0.44 and 0.50, 0.14 and
0.15); the first one also gives the troughs of the water absorption bands (756, 980, 1200 nm), which the linear
interpolation of the second one misses (0.42 and 0.54 at 945 nm), and 0.064 at 2190 nm (Sentinel-2 B12). In the open ocean (9--12 m/s), [Moore2000]_ found a smaller
decrease of the whitecap signal, to about 0.8 at 860 nm, which they attribute to bubbles injected less deep than by
the breaking waves of the surf zone.

>>> from coxmunk.foam import foam_reflectance
>>> round(float(foam_reflectance(865)), 3)
0.14

The uncertainty of the whitecap term is dominated by the coverage: its scatter at a given wind speed is of the order
of the coverage itself [GordonWang1994]_.

References
----------
.. [Koepke1984] Koepke, P. (1984). Effective reflectance of oceanic whitecaps. *Appl. Opt.*, 23(11), 1816-1824,
   doi:10.1364/AO.23.001816.
.. [Frouin1996] Frouin, R., Schwindling, M. and Deschamps, P.-Y. (1996). Spectral reflectance of sea foam in the
   visible and near-infrared: in situ measurements and remote sensing implications. *J. Geophys. Res.*,
   101(C6), 14361-14371, doi:10.1029/96JC00629.
.. [Moore2000] Moore, K. D., Voss, K. J. and Gordon, H. R. (2000). Spectral reflectance of whitecaps: their
   contribution to water-leaving radiance. *J. Geophys. Res.*, 105(C3), 6493-6499, doi:10.1029/1999JC900334.
.. [Dierssen2019] Dierssen, H. M. (2019). Hyperspectral measurements, parameterizations, and atmospheric correction
   of whitecaps and foam from visible to shortwave infrared for ocean color remote sensing. *Front. Earth Sci.*,
   7, 14, doi:10.3389/feart.2019.00014.
.. [Segelstein1981] Segelstein, D. J. (1981). *The complex refractive index of water*. M.S. thesis, University of
   Missouri-Kansas City, http://hdl.handle.net/10355/11599.
.. [GordonWang1994] Gordon, H. R. and Wang, M. (1994). Influence of oceanic whitecaps on atmospheric correction of
   ocean-color sensors. *Appl. Opt.*, 33(33), 7754-7763, doi:10.1364/AO.33.007754.
'''
import os

import numpy as np

#: effective reflectance of the foam in the visible [Koepke1984]_
R_VIS = 0.22
#: wavelength (nm) where the spectral factor is 1
WL_REF = 550.
#: foam reflectance relative to 440 nm measured by [Frouin1996]_: wavelength (nm), factor (constant from 440 to
#: 650 nm, decreased by 40 % at 850 nm, 50 % at 1020 nm and 85 % at 1650 nm)
FROUIN1996 = (np.array([440., 650., 850., 1020., 1650.]), np.array([1., 1., 0.6, 0.5, 0.15]))
#: coefficients of the polynomial of [Dierssen2019]_ in x = log10(a_w), highest degree first, reflectance in %
DIERSSEN2019 = (0.47, -1.62, -8.66, 31.81)

MODELS = ('dierssen2019', 'frouin1996')

_SEGELSTEIN = None


def _segelstein_table():
    global _SEGELSTEIN
    if _SEGELSTEIN is None:
        path = os.path.join(os.path.dirname(__file__), 'data', 'water_k_segelstein1981.txt')
        wl_um, k = np.loadtxt(path, unpack=True)
        _SEGELSTEIN = wl_um * 1e3, k
    return _SEGELSTEIN


def water_absorption(wl):
    r'''
    Absorption coefficient of liquid water :math:`a_w = 4\pi k / \lambda` (m\ :sup:`-1`), with the imaginary
    refractive index :math:`k` of [Segelstein1981]_ (25 °C), interpolated in :math:`\log k` (295--2594 nm).

    :param wl: wavelength (nm), number or array
    :return: absorption coefficient (m\ :sup:`-1`), NaN outside the table
    '''
    wl_t, k_t = _segelstein_table()
    wl = np.asarray(wl, dtype=float)
    k = np.exp(np.interp(wl, wl_t, np.log(k_t), left=np.nan, right=np.nan))
    return (4 * np.pi * k / (wl * 1e-9))[()]


def _dierssen2019(wl):
    return np.polyval(DIERSSEN2019, np.log10(water_absorption(wl)))


def spectral_factor(wl, model='dierssen2019'):
    r'''
    Foam reflectance relative to 550 nm, :math:`a_{wc}(\lambda)`.

    :param wl: wavelength (nm), number or array
    :param model: ``'dierssen2019'`` (default, 300--2500 nm) or ``'frouin1996'`` (up to 1650 nm), see
        :mod:`coxmunk.foam`
    :return: spectral factor, NaN outside the range of the model
    '''
    wl = np.asarray(wl, dtype=float)
    if model == 'dierssen2019':
        a = _dierssen2019(wl) / _dierssen2019(WL_REF)
    elif model == 'frouin1996':
        wl_t, a_t = FROUIN1996
        a = np.interp(wl, wl_t, a_t, left=1., right=np.nan) / np.interp(WL_REF, wl_t, a_t)
        a = np.where(wl <= wl_t[-1], a, np.nan)
    else:
        raise ValueError(f'unknown model {model!r}, available: {MODELS}')
    return np.asarray(a)[()]


def foam_reflectance(wl, model='dierssen2019', r_vis=R_VIS):
    r'''
    Effective reflectance of the whitecap foam :math:`R_{wc}(\lambda) = R_{wc}^{vis}\, a_{wc}(\lambda)`, to be
    multiplied by the whitecap coverage (:func:`coxmunk.wind.whitecap_coverage`).

    :param wl: wavelength (nm), number or array
    :param model: spectral factor, ``'dierssen2019'`` (default) or ``'frouin1996'`` (:func:`spectral_factor`)
    :param r_vis: effective reflectance in the visible (default 0.22, [Koepke1984]_)
    :return: effective foam reflectance, NaN outside the range of the model
    '''
    return (r_vis * spectral_factor(wl, model))[()]
