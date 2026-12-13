# coding=utf-8
r'''
Uncertainty of the sunglint and quality flags, for the glint added to simulated or measured reflectances.

The glint of a scene is known only as well as the wave slope statistics and the wind. Its uncertainty is
taken as the half range of the glint of a set of plausible statistics
(:data:`~coxmunk.uncertainty.GLINT_ENSEMBLE`) at the wind :math:`U` and at :math:`U \pm \delta U`
(:data:`~coxmunk.uncertainty.WIND_UNC`):

.. math::

    \delta R_g = \frac{1}{2}\left[\max_{s,\,u} R_g(s, u) - \min_{s,\,u} R_g(s, u)\right],
    \qquad s \in \text{ensemble},\; u \in \{U - \delta U, U, U + \delta U\}

The flags (:func:`~coxmunk.uncertainty.glint_flags`) mark the level of the glint relative to the total
reflectance, and the geometries near the specular direction, where the model is the least reliable.
:func:`~coxmunk.uncertainty.flag_attrs` and :func:`~coxmunk.uncertainty.uncertain_attrs` give the CF
attributes of the flags for netCDF outputs.

These functions come from the radcalnet_oc package, where they flag the TOA simulations of the
RadCalNet ocean sites distributed for Cal/Val [Harmel2026]_.

>>> from coxmunk.uncertainty import glint_uncertainty
>>> unc, low, high = glint_uncertainty(sza=30, vza=20, azi=170, ws=5)
'''
from collections import namedtuple

import numpy as np

from .coxmunk import sunglint

#: sunglint flags (bitmask, CF ``flag_masks``): cumulative levels of the glint relative to the total reflectance
#: (a high-glint case has the three level bits set), and geometry close to the specular direction, where the
#: glint model is the least reliable (overestimated by ~40 % at glint angles of 20--25 deg on the Sentinel-2
#: matchups of the AERONET-OC platforms)
GLINT_FLAGS = {'glint_low': 1, 'glint_moderate': 2, 'glint_high': 4, 'glint_near_specular': 8}
#: glint fractions of the total reflectance of the levels low, moderate and high
GLINT_LEVELS = (0.01, 0.1, 0.5)
#: glint angle (deg, :func:`coxmunk.geometry.glint_angle`) below which ``glint_near_specular`` is set
GLINT_ANGLE_MIN = 30.
#: plausible wave slope statistics, keyword arguments of :meth:`coxmunk.coxmunk.sunglint.sunglint`: Cox and
#: Munk, Student t, heavy-tailed mixture, and the mixture retuned on the Sentinel-2 matchups of the AERONET-OC
#: platforms (preset ``'s2_aeronet_2026'``)
GLINT_ENSEMBLE = ({'stats': 'cm_iso'},
                  {'stats': 'cm_iso_t', 'nu': 7.},
                  {'stats': 'cm_iso_mix', 'f_tail': 0.05, 'sigma2_tail': 0.12},
                  {'preset': 's2_aeronet_2026'})
#: uncertainty of the wind speed in m s-1 (wind of a nearby station against the roughness of the scene)
WIND_UNC = 1.5
#: relative uncertainty of the total reflectance due to the glint above which a band is flagged uncertain
GLINT_UNC_THRESHOLD = 0.05

GlintUncertainty = namedtuple('GlintUncertainty', ['unc', 'low', 'high'])
GlintUncertainty.__doc__ = 'Uncertainty of the glint (half range), lowest and highest glint of the ensemble.'


def _member(m):
    '''Keyword arguments of one ensemble member: a dict, or ``(stats, kwargs)`` as in radcalnet_oc.'''
    if isinstance(m, dict):
        return dict(m)
    stats, kw = m
    return {'stats': stats, **kw}


def ensemble_names(ensemble=GLINT_ENSEMBLE):
    '''Names of the members of an ensemble of slope statistics: the preset, else the statistics.'''
    names = []
    for m in ensemble:
        m = _member(m)
        stats = m.get('stats', 'cm_dir')
        names.append(m.get('preset') or (stats if isinstance(stats, str) else type(stats).__name__))
    return names


def glint_uncertainty(sza, vza, azi, ws, ensemble=GLINT_ENSEMBLE, wind_unc=WIND_UNC, m=1.334, **kwargs):
    r'''
    Uncertainty of the surface glint reflectance: half range of the glint of the statistics of ``ensemble``
    at the wind speeds ``ws - wind_unc`` (at least 0), ``ws`` and ``ws + wind_unc``.

    The angles and the wind speed broadcast together (vectorized, as :class:`coxmunk.coxmunk.sunglint`).
    Negative glint values are set to 0.

    :param sza: solar zenith angle (deg)
    :param vza: viewing zenith angle (deg)
    :param azi: relative azimuth (deg), convention of :class:`~coxmunk.coxmunk.sunglint` (180 deg toward the
        specular point)
    :param ws: wind speed (m s-1)
    :param ensemble: plausible slope statistics: keyword arguments of
        :meth:`~coxmunk.coxmunk.sunglint.sunglint` (``stats``, ``preset``, ``nu``...), as dicts or as
        ``(stats, kwargs)`` pairs (default :data:`~coxmunk.uncertainty.GLINT_ENSEMBLE`)
    :param wind_unc: uncertainty of the wind speed (m s-1, default :data:`~coxmunk.uncertainty.WIND_UNC`)
    :param m: refractive index of the water (see :func:`coxmunk.water.refractive_index`)
    :param kwargs: other arguments of :meth:`~coxmunk.coxmunk.sunglint.sunglint` common to all the members
        (``wazi``, ``shadow``...); a member's own value wins
    :return: :class:`~coxmunk.uncertainty.GlintUncertainty` ``(unc, low, high)``: half range, minimum and
        maximum of the glint reflectance (first Stokes component, at the surface)
    '''
    g = sunglint(sza, vza, azi, m=m)
    ws = np.asarray(ws, dtype=float)
    values = []
    for member in ensemble:
        kw = {**kwargs, **_member(member)}
        for w in (np.maximum(ws - wind_unc, 0.), ws, ws + wind_unc):
            values.append(np.maximum(g.sunglint(w, **kw)[0], 0.))
    values = np.stack(np.broadcast_arrays(*values))
    low, high = values.min(0), values.max(0)
    return GlintUncertainty(((high - low) / 2)[()], low[()], high[()])


def glint_flags(fraction, angle, levels=GLINT_LEVELS, angle_min=GLINT_ANGLE_MIN):
    '''
    Sunglint bitmask (:data:`~coxmunk.uncertainty.GLINT_FLAGS`).

    :param fraction: glint divided by the total reflectance (with the glint), e.g. at a reference wavelength
    :param angle: glint angle (deg, :func:`coxmunk.geometry.glint_angle`)
    :param levels: fractions of the levels low, moderate and high
        (default :data:`~coxmunk.uncertainty.GLINT_LEVELS`)
    :param angle_min: glint angle below which the near-specular bit is set
        (default :data:`~coxmunk.uncertainty.GLINT_ANGLE_MIN`)
    :return: flags (uint8), shape of the broadcast inputs
    '''
    fraction, angle = np.broadcast_arrays(np.asarray(fraction, float), np.asarray(angle, float))
    flags = np.zeros(fraction.shape, dtype=np.uint8)
    for name, level in zip(['glint_low', 'glint_moderate', 'glint_high'], levels):
        flags |= np.where(fraction >= level, GLINT_FLAGS[name], 0).astype(np.uint8)
    flags |= np.where(angle < angle_min, GLINT_FLAGS['glint_near_specular'], 0).astype(np.uint8)
    return flags[()]


def glint_uncertain(unc, total, threshold=GLINT_UNC_THRESHOLD):
    '''Flag (uint8, 0 or 1) of the bands where the uncertainty of the glint ``unc`` exceeds ``threshold``
    times the total reflectance ``total`` (with the glint): bands too uncertain for Cal/Val, whatever the
    glint level.'''
    return (np.asarray(unc, float) > threshold * np.asarray(total, float)).astype(np.uint8)[()]


def flag_attrs(levels=GLINT_LEVELS, angle_min=GLINT_ANGLE_MIN, wl_ref=865.):
    '''CF attributes of the sunglint flags (:func:`~coxmunk.uncertainty.glint_flags`), for the fraction taken at
    ``wl_ref`` (nm).'''
    return {'flag_masks': np.array(list(GLINT_FLAGS.values()), dtype=np.uint8),
            'flag_meanings': ' '.join(GLINT_FLAGS),
            'description': f'sunglint flags: glint >= {levels[0]:g}, {levels[1]:g}, {levels[2]:g} of the total '
                           f'reflectance (with glint) at {wl_ref:g} nm (cumulative levels low, moderate, high); '
                           f'glint angle < {angle_min:g} deg (near specular, glint model least reliable)'}


def uncertain_attrs(threshold=GLINT_UNC_THRESHOLD, wind_unc=WIND_UNC, ensemble=GLINT_ENSEMBLE):
    '''CF attributes of the spectral flag of the glint uncertainty (:func:`~coxmunk.uncertainty.glint_uncertain`).'''
    return {'flag_values': np.array([0, 1], dtype=np.uint8), 'flag_meanings': 'glint_ok glint_uncertain',
            'description': f'1 where the uncertainty of the glint (half range of the slope statistics '
                           f'{ensemble_names(ensemble)} at the wind +/- {wind_unc:g} m s-1) exceeds '
                           f'{threshold:g} of the total reflectance with glint at this wavelength: band not '
                           f'suitable for Cal/Val',
            'threshold': threshold, 'wind_unc': wind_unc}
