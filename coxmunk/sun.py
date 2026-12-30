r'''
The Sun as an extended, limb-darkened disk.

Seen from the Earth, the Sun is a disk of about 0.53° in diameter; each point of the disk illuminates
the sea from a slightly different direction. :func:`glint_disk` averages the glint of
:class:`coxmunk.coxmunk.sunglint` over sample points of the disk, weighted by a linear limb darkening
:math:`I(\mu)/I(1) = 1 - u(1 - \mu)`. The point-Sun approximation is accurate to 1-2% for a Sun higher
than about 10°; it fails for a Sun within a few degrees of the horizon (see the *Kumatage with the
apparent size of the Sun* tutorial).
'''

import numpy as np

from .coxmunk import sunglint

R_SUN = 0.2665
'''Apparent radius of the Sun (deg).'''


def disk_samples(n_rings=2, radius=R_SUN, u=0.6):
    '''Sample points of the solar disk: the center and ``n_rings`` rings of 6, 12, ... points (staggered
    from one ring to the next). Returns the offsets ``(d_elevation, d_horizontal)`` in deg, shape (n, 2),
    and the limb-darkened weights (sum 1), with the limb-darkening coefficient ``u`` (about 0.6 in the
    visible, smaller in the near infrared). ``n_rings=0``: the center only (point Sun).'''
    pts = [(0., 0.)]
    for k in range(1, n_rings + 1):
        r, n = radius * k / (n_rings + 0.5), 6 * k
        pts += [(r * np.cos(2 * np.pi * (m + 0.5 * (k % 2)) / n), r * np.sin(2 * np.pi * (m + 0.5 * (k % 2)) / n))
                for m in range(n)]
    pts = np.array(pts)
    mu = np.sqrt(np.clip(1 - (np.hypot(*pts.T) / radius) ** 2, 0, 1))
    w = 1 - u * (1 - mu)
    return pts, w / w.sum()


def sun_angles(sun_elevation, offsets):
    '''Zenith angles and azimuths (deg) of points of the disk at the ``offsets`` (deg, from
    :func:`disk_samples`) from the center, the center being at the elevation ``sun_elevation`` and at
    azimuth 0. ``sun_elevation`` can be an array: the outputs are then of shape ``sun_elevation.shape + (n,)``,
    ``(n,)`` for a number.'''
    e0 = np.radians(np.asarray(sun_elevation, dtype=float))[..., None, None]   # (..., 1, 1)
    zero = np.zeros_like(e0)
    s0 = np.concatenate([np.cos(e0), zero, np.sin(e0)], axis=-1)              # (..., 1, 3)
    e_up = np.concatenate([-np.sin(e0), zero, np.cos(e0)], axis=-1)
    e_h = np.array([0., 1., 0.])
    s = s0 + np.tan(np.radians(offsets[:, :1])) * e_up + np.tan(np.radians(offsets[:, 1:])) * e_h  # (..., n, 3)
    s /= np.linalg.norm(s, axis=-1, keepdims=True)
    return np.degrees(np.arccos(s[..., 2])), np.degrees(np.arctan2(s[..., 1], s[..., 0]))


def glint_disk(sza, vza, azi, ws, wazi=0., n_rings=2, u=0.6, tilt=0., tilt_azi=0., **kwargs):
    r'''Glint Stokes vector ``[I, Q, U, V]`` of the solar disk, the disk center being at the zenith
    angle ``sza`` (deg). Conventions of :class:`~coxmunk.coxmunk.sunglint`, all arguments broadcast.

    Each point :math:`j` of the disk has its own zenith angle :math:`\theta_{s,j}` and azimuth
    :math:`\phi_j`; the sensor, the wind and the slope of the sea keep their directions, so that the
    relative azimuths become ``azi - phi_j``, ``wazi - phi_j`` and ``tilt_azi - phi_j``. The glints are
    normalized by the irradiance of the disk center (factor
    :math:`\cos\theta_{s,j}/\cos\theta_s`) and averaged with the limb-darkened weights; the points
    below the horizon do not contribute. ``n_rings=0`` gives the point Sun.

    The disk points are computed together: the intermediate arrays take about 2 kB per geometry with
    ``n_rings=1`` (7 points) and 6 kB with ``n_rings=2`` (19 points); compute large maps in pieces with
    :func:`coxmunk.chunks.chunked`.'''
    off, w = disk_samples(n_rings, u=u)
    sza_j, phi_j = sun_angles(90. - np.asarray(sza, dtype=float), off)   # (..., n), all the disk centers at once
    up = sza_j < 90.
    ax = lambda a: np.asarray(a, dtype=float)[..., None]  # noqa: E731
    g = sunglint(sza_j, ax(vza), ax(azi) - phi_j, tilt=ax(tilt), tilt_azi=ax(tilt_azi) - phi_j)
    S = g.sunglint(ax(ws), ax(wazi) - phi_j, **kwargs)
    fac = np.where(up, w * np.cos(np.radians(sza_j)) / np.cos(np.radians(ax(sza))), 0.)
    return [np.sum(np.where(up, s_ * fac, 0.), axis=-1)[()] for s_ in S]
