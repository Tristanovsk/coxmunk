r'''
Sun-sensor geometry of the glint, with the conventions of :class:`coxmunk.coxmunk.sunglint`: angles in
degrees, relative azimuth :math:`\phi` = 180° when the Sun and the sensor are in opposition (the
sensor looks at the specular point). All the functions are vectorized.
'''

import numpy as np


def _cos_scat(sza, vza, azi):
    r = np.radians
    return np.cos(r(sza)) * np.cos(r(vza)), np.sin(r(sza)) * np.sin(r(vza)) * np.cos(r(azi))


def glint_angle(sza, vza, azi):
    r'''Angle (deg) between the viewing direction and the direction of specular reflection of the Sun
    on a flat sea: 0 at the specular point.

    .. math::

        \cos\theta_g = \cos\theta_s\cos\theta_v - \sin\theta_s\sin\theta_v\cos\phi
    '''
    a, b = _cos_scat(sza, vza, azi)
    return np.degrees(np.arccos(np.clip(a - b, -1, 1)))


def facet_tilt(sza, vza, azi):
    r'''Tilt :math:`\theta_n` (deg) of the facet that reflects the Sun toward the sensor: its normal is
    the bisector of the Sun and sensor directions,

    .. math::

        \cos\theta_n = \frac{\cos\theta_s + \cos\theta_v}
                            {\sqrt{2 + 2(\cos\theta_s\cos\theta_v + \sin\theta_s\sin\theta_v\cos\phi)}}
    '''
    a, b = _cos_scat(sza, vza, azi)
    r = np.radians
    mu = (np.cos(r(sza)) + np.cos(r(vza))) / np.sqrt(2 + 2 * (a + b))
    return np.degrees(np.arccos(np.clip(mu, -1, 1)))


def specular_slopes(sza, vza, azi, wazi=0.):
    r'''Slopes :math:`(z_{up}, z_{cr})` of the reflecting facet along the upwind and crosswind axes, for a
    wind blowing toward the azimuth ``wazi`` (deg, from the Sun azimuth), as in
    :meth:`coxmunk.coxmunk.sunglint.sunglint`.'''
    r = np.radians
    ts, tv, ph, w = r(sza), r(vza), r(azi), r(wazi)
    den = np.cos(ts) + np.cos(tv)
    zx = -(np.sin(tv) * np.cos(ph) + np.sin(ts)) / den
    zy = -(np.sin(tv) * np.sin(ph)) / den
    return np.cos(w) * zx + np.sin(w) * zy, -np.sin(w) * zx + np.cos(w) * zy


def principal_plane(sza, vza_signed):
    r'''``(vza, azi)`` of a scan in the principal plane: ``vza_signed`` > 0 on the side opposite to the
    Sun (azi = 180°, where the glint is), < 0 on the Sun side (azi = 0°).'''
    v = np.asarray(vza_signed, dtype=float)
    return np.abs(v), np.where(v >= 0, 180., 0.)
