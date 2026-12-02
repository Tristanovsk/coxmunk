r'''
Kumatage: the glitter path seen by an observer at the sea surface (ship deck, cliff, beach).

The observer looks at the sea below the horizon, at the depression angle :math:`\delta` (deg below
the horizontal) and the azimuth :math:`\alpha` from the Sun (deg). On a flat sea, the sea point is
seen at the viewing zenith angle :math:`90° - \delta`. With the Earth curvature (observer at the
height ``h``), the sea point lies at the distance :math:`d` and the central angle :math:`\gamma`
(:func:`sea_point`): the mean sea surface there is tilted by :math:`\gamma` toward the observer,
which :class:`coxmunk.coxmunk.sunglint` takes into account with ``tilt``.

:func:`deck_view` computes the Stokes image over :math:`(\delta, \alpha)` in one call, for a flat or
curved sea, a point Sun or the solar disk (:mod:`coxmunk.sun`), and a wind that may depend on the
distance.
'''

import numpy as np

from .coxmunk import sunglint
from .sun import glint_disk

R_EFF = 6371e3 / (1 - 0.13)
'''Effective Earth radius with standard refraction (m).'''


def horizon_dip(h, R=R_EFF):
    '''Dip of the horizon (deg) for an observer at the height ``h`` (m).'''
    return np.degrees(np.arccos(R / (R + h)))


def sea_point(delta, h, R=R_EFF):
    '''Distance (m) and central angle :math:`\\gamma` (deg) of the sea point seen at the depression
    ``delta`` (deg) by an observer at the height ``h`` (m); NaN above the horizon.'''
    d = np.radians(delta)
    a = R + h
    disc = (a * np.sin(d)) ** 2 - (2 * R * h + h ** 2)
    t = np.where(disc >= 0, a * np.sin(d) - np.sqrt(np.clip(disc, 0, None)), np.nan)
    gamma = np.arctan2(t * np.cos(d), a - t * np.sin(d))
    return R * gamma, np.degrees(gamma)


def deck_view(sun_elevation, delta, alpha, ws, wazi=0., h=None, sun_disk=False, n_rings=2, R=R_EFF, **kwargs):
    r'''Glint Stokes vector ``[I, Q, U, V]`` seen by the observer, each of shape
    ``(len(delta), len(alpha))``.

    Parameters
    ----------
    sun_elevation : float
        Elevation of the Sun (deg above the horizon).
    delta, alpha : array_like
        Depression angles below the horizontal and azimuths from the Sun (deg), 1-D.
    ws : float or array_like
        Wind speed (m/s); an array of the length of ``delta`` gives a wind that depends on the distance.
    wazi : float, optional
        Wind direction, as in :meth:`~coxmunk.coxmunk.sunglint.sunglint`.
    h : float, optional
        Height of the observer (m) for a curved sea; None (default): flat sea.
    sun_disk : bool, optional
        Glint of the limb-darkened solar disk (:func:`coxmunk.sun.glint_disk`, ``n_rings`` rings)
        instead of a point Sun.
    **kwargs
        Other arguments of :meth:`~coxmunk.coxmunk.sunglint.sunglint` (``stats``, ``shadow``...).

    Returns
    -------
    list of numpy.ndarray
        ``[I, Q, U, V]``; NaN above the horizon of a curved sea.
    '''
    delta, alpha = np.asarray(delta, dtype=float)[:, None], np.asarray(alpha, dtype=float)[None, :]
    ws = np.asarray(ws, dtype=float)
    ws = ws[:, None] if ws.ndim == 1 else ws
    sza, vza, azi = 90. - sun_elevation, 90. - delta, 180. + alpha
    if h is None:
        tilt, tilt_azi, above = 0., 0., np.zeros(delta.shape, bool)
    else:
        gamma = sea_point(delta, h, R)[1]
        above = np.isnan(gamma)
        tilt, tilt_azi = np.where(above, 0., gamma), alpha
    if sun_disk:
        S = glint_disk(sza, vza, azi, ws, wazi, n_rings=n_rings, tilt=tilt, tilt_azi=tilt_azi, **kwargs)
    else:
        S = sunglint(sza, vza, azi, tilt=tilt, tilt_azi=tilt_azi).sunglint(ws, wazi, **kwargs)
    shape = np.broadcast_shapes(delta.shape, alpha.shape)
    return [np.where(above, np.nan, np.broadcast_to(s_, shape)) for s_ in S]


def path_width(I, alpha, threshold=1.):
    '''Width (deg of azimuth) of the glitter path, where ``I`` > ``threshold``, for each row of ``I``
    (shape ``(len(delta), len(alpha))``).'''
    bright = I > threshold
    hi = np.where(bright, alpha, -np.inf).max(axis=1)
    lo = np.where(bright, alpha, np.inf).min(axis=1)
    return np.where(bright.any(axis=1), hi - lo, 0.)
