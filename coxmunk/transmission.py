r'''
Sunglint in transmission: the Sun seen from below a wind-roughened sea surface.

An observer under water looking up sees the Sun refracted by the wave facets: the *underwater sun glitter*.
It is the transmitted counterpart of the reflected glint of :class:`coxmunk.coxmunk.sunglint`, with the same
facet model and slope statistics [CoxMunk1954]_. A facet transmits the sunlight towards the observer when its
normal is the *refraction half-vector*

.. math::

    \mathbf{h} = \frac{m\,\mathbf{u} - \mathbf{s}}{\lVert m\,\mathbf{u} - \mathbf{s}\rVert},

:math:`\mathbf{s}` being the direction towards the Sun (in air), :math:`\mathbf{u}` the looking direction of the
observer (towards the surface, in water) and :math:`m` the refractive index of water: the tangential components
of :math:`\mathbf{s}` and :math:`m\,\mathbf{u}` are equal (Snell's law). The radiance just below the surface is
given by the transmission part of the rough-dielectric microfacet model [Walter2007]_,

.. math::

    L_w(\mathbf{u}) = E_\odot\,\mu_s\, f_t, \qquad
    f_t = \frac{(\mathbf{s}\cdot\mathbf{h})\,(\mathbf{u}\cdot\mathbf{h})}{\mu_s\,\mu_u}\;
          \frac{m^2\,T_{11}(\omega)\,P(z_{up}, z_{cr})\,SH}
               {\cos^4\theta_n\,\left(\mathbf{s}\cdot\mathbf{h} - m\,\mathbf{u}\cdot\mathbf{h}\right)^2},

with :math:`E_\odot` the solar irradiance normal to the beam, :math:`\mu_s = \cos\theta_s`,
:math:`\mu_u = \cos\theta_u`, :math:`\omega` the angle of incidence on the facet
(:math:`\cos\omega = \mathbf{s}\cdot\mathbf{h}`), :math:`T_{11} = 1 - R_{11}` the Fresnel transmittance,
:math:`P` the slope density, :math:`\theta_n` the facet tilt and :math:`SH` the shadowing factor. The output of
:meth:`underwater_sunglint.sunglint` is :math:`\pi f_t`, the analogue of the glint reflectance
:math:`\pi f_r` of :class:`~coxmunk.coxmunk.sunglint`: the radiance in units of :math:`E_\odot\mu_s/\pi`. It
includes the :math:`m^2` gain of the radiance across the interface; ``basic=True`` divides it out (basic
radiance :math:`L/m^2`).

Geometry conventions
--------------------
* The Sun is at zenith angle :math:`\theta_s` and azimuth 0 (in air).
* The observer looks up along :math:`\mathbf{u} = (\sin\theta_u\cos\phi, \sin\theta_u\sin\phi, \cos\theta_u)`:
  :math:`\theta_u` (``uza``) is counted from the upward vertical (0: looking at the zenith) and the azimuth
  :math:`\phi` (``azi``) from the Sun azimuth, **0 when looking towards the Sun** (the refracted Sun is at
  :math:`\theta_u = \arcsin(\sin\theta_s/m)`, :math:`\phi = 0`). Note the difference with the reflection,
  where :math:`\phi = 180°` points to the specular direction.
* The wind azimuth :math:`\phi_w` (``wazi``) is the downwind direction counted from the Sun azimuth
  counterclockwise, as in :class:`~coxmunk.coxmunk.sunglint`.
* The facet slopes are :math:`z_x = -h_x/h_z`, :math:`z_y = -h_y/h_z` (same convention as the reflection).

A refracting facet exists only if both the Sun and the observer are above it: :math:`\mathbf{s}\cdot\mathbf{u} >
1/m`, i.e. the looking direction is within :math:`\arccos(1/m) \approx 41.4°` of the direction of the Sun (the
largest deviation of a refracted ray), and :math:`h_z > 0`. Elsewhere the transmitted glint is 0.

References
----------
.. [Walter2007] Walter, B., Marschner, S. R., Li, H. and Torrance, K. E. (2007). Microfacet models for refraction
   through rough surfaces. *Proc. Eurographics Symposium on Rendering*, 195-206.
'''
import numpy as np

from .coxmunk import sunglint as _reflection
from . import slopes as _slopes

_STATS = ('cm_iso', 'cm_iso_t', 'cm_iso_mix', 'cm_dir', 'bh2006')


def snell_window(m=1.334):
    '''Half-angle (deg) of Snell's window, :math:`\\arcsin(1/m)`: the whole sky above a flat surface is seen
    within this cone around the zenith.'''
    return np.degrees(np.arcsin(1. / m))


def refracted_sun(sza, m=1.334):
    '''Zenith angle (deg) of the Sun seen from under a flat surface, :math:`\\arcsin(\\sin\\theta_s/m)`.'''
    return np.degrees(np.arcsin(np.sin(np.radians(sza)) / m))


def fresnel_transmission(cos_i, m=1.334):
    r'''
    First column of the Fresnel transmission matrix of the air-water interface (light from the air), for the
    radiant flux: :math:`(T_{11}, T_{21})` with

    .. math::

        t_l = \frac{2\cos\omega}{m\cos\omega + \cos\omega_t}, \quad
        t_r = \frac{2\cos\omega}{\cos\omega + m\cos\omega_t}, \quad
        T_{11} = \frac{m\cos\omega_t}{2\cos\omega}(t_l^2 + t_r^2), \quad
        T_{21} = \frac{m\cos\omega_t}{2\cos\omega}(t_l^2 - t_r^2),

    :math:`\omega` the angle of incidence (cosine ``cos_i``) and :math:`\omega_t` the angle of refraction, so
    that :math:`T_{11} = 1 - R_{11}` (no absorption). :math:`T_{21} > 0`: the transmitted light is polarized
    parallel to the plane of incidence. Also returns :math:`T_{33} = \frac{m\cos\omega_t}{\cos\omega} t_l t_r`.
    '''
    cos_i = np.asarray(cos_i, dtype=float)
    sin_t2 = (1 - cos_i ** 2) / m ** 2
    cos_t = np.sqrt(np.clip(1 - sin_t2, 0, 1))
    tl = 2 * cos_i / (m * cos_i + cos_t)
    tr = 2 * cos_i / (cos_i + m * cos_t)
    k = np.divide(m * cos_t, cos_i, out=np.zeros_like(cos_t), where=cos_i > 0)
    return 0.5 * k * (tl ** 2 + tr ** 2), 0.5 * k * (tl ** 2 - tr ** 2), k * tl * tr


def slope_pdf(z_up, z_cr, ws, stats='cm_iso', nu=7., f_tail=0.05, sigma2_tail=0.12,
              sigma2_coef=(3e-3, 5.12e-3), preset=None):
    '''Slope density :math:`P(z_{up}, z_{cr})` of the statistics of :meth:`coxmunk.coxmunk.sunglint.sunglint`
    (same names, parameters and presets; or a statistics object of :mod:`coxmunk.slopes`), and the upwind and
    crosswind slope variances used by the shadowing. Returns ``(P, s_up2, s_cr2)``.'''
    if preset is not None:
        if preset not in _slopes.PRESETS:
            raise ValueError(f'unknown preset {preset!r}, available: {sorted(_slopes.PRESETS)}')
        p = _slopes.PRESETS[preset]
        stats = p['stats']
        nu, f_tail = p.get('nu', nu), p.get('f_tail', f_tail)
        sigma2_tail, sigma2_coef = p.get('sigma2_tail', sigma2_tail), p.get('sigma2_coef', sigma2_coef)
    ws = np.asarray(ws, dtype=float)
    if not isinstance(stats, str):
        if not (hasattr(stats, 'pdf') and hasattr(stats, 'variances')):
            raise ValueError('stats must be a name or a slope statistics object of coxmunk.slopes')
        s_up2, s_cr2 = stats.variances(ws)
        return stats.pdf(z_up, z_cr, ws), s_up2, s_cr2
    if stats not in _STATS:
        raise ValueError(f'unknown slope statistics {stats!r}')
    if stats in ('cm_dir', 'bh2006'):
        g = _slopes.GRAM_CHARLIER[stats]
        return _slopes.pdf_gram_charlier(z_up, z_cr, ws, stats), g['s_up2'](ws), g['s_cr2'](ws)
    sigma2 = sigma2_coef[0] + sigma2_coef[1] * ws
    t2 = z_up ** 2 + z_cr ** 2
    if stats == 'cm_iso':
        P, mss = _slopes.pdf_gaussian(t2, sigma2), sigma2
    elif stats == 'cm_iso_t':
        P, mss = _slopes.pdf_student(t2, sigma2, nu), sigma2
    else:
        P = _slopes.pdf_mixture(t2, sigma2, f_tail, sigma2_tail)
        mss = (1 - f_tail) * sigma2 + f_tail * sigma2_tail
    return P, mss / 2, mss / 2


class underwater_sunglint:
    r'''
    Transmitted sunglint seen by an observer under water looking up (see the module documentation for the
    model and the conventions).

    Parameters
    ----------
    sza : float or array_like
        Solar zenith angle :math:`\theta_s` (deg), in air.
    uza : float or array_like
        Zenith angle :math:`\theta_u` (deg) of the looking direction, counted from the upward vertical.
    azi : float or array_like
        Azimuth :math:`\phi` (deg) of the looking direction from the Sun azimuth (0: towards the Sun).
    m : float, optional
        Refractive index of water (default 1.334).

    Notes
    -----
    All angles broadcast together, and with ``ws`` and ``wazi`` of :meth:`sunglint`.

    Examples
    --------
    >>> from coxmunk.transmission import underwater_sunglint, refracted_sun
    >>> g = underwater_sunglint(sza=30, uza=refracted_sun(30), azi=0)
    >>> I, Q, U, V = g.sunglint(ws=5, stats='cm_iso')
    '''

    def __init__(self, sza, uza, azi, m=1.334):
        self.m = m
        sza, uza, azi = np.broadcast_arrays(*(np.radians(np.asarray(a, dtype=float)) for a in (sza, uza, azi)))
        self.sza, self.uza, self.azi = sza, uza, azi
        self.s = np.stack([np.sin(sza), 0. * sza, np.cos(sza)], axis=-1)
        self.u = np.stack([np.sin(uza) * np.cos(azi), np.sin(uza) * np.sin(azi), np.cos(uza)], axis=-1)

    def facet(self):
        '''Refracting facet: unit normal :math:`\\mathbf{h}` (..., 3), :math:`\\cos\\omega = \\mathbf{s}\\cdot
        \\mathbf{h}`, :math:`\\cos\\omega_t = \\mathbf{u}\\cdot\\mathbf{h}` and the validity mask.'''
        h = self.m * self.u - self.s
        h = h / np.linalg.norm(h, axis=-1, keepdims=True)
        cos_i = np.sum(self.s * h, axis=-1)
        cos_t = np.sum(self.u * h, axis=-1)
        valid = (h[..., 2] > 0) & (cos_i > 0) & (self.s[..., 2] > 0) & (self.u[..., 2] > 0)
        return h, cos_i, cos_t, valid

    def _rotation(self):
        '''angle chi (rad) from the meridian plane of the looking direction to the plane of incidence (which
        contains s and u), counterclockwise as seen by the observer'''
        u, s = self.u, self.s
        z = np.array([0., 0., 1.])
        em = z - u[..., 2:3] * u
        ei = s - np.sum(s * u, axis=-1, keepdims=True) * u
        nm, ni = np.linalg.norm(em, axis=-1), np.linalg.norm(ei, axis=-1)
        ok = (nm > 1e-12) & (ni > 1e-12)
        with np.errstate(invalid='ignore', divide='ignore'):
            em, ei = em / nm[..., None], ei / ni[..., None]
            chi = np.arctan2(np.sum(np.cross(em, ei) * (-u), axis=-1), np.sum(em * ei, axis=-1))
        return np.where(ok, chi, 0.)

    def sunglint(self, ws, wazi=0., stats='cm_iso', shadow=False, nu=7., f_tail=0.05, sigma2_tail=0.12,
                 sigma2_coef=(3e-3, 5.12e-3), preset=None, mean_slope=(0., 0.), basic=False, slope=False):
        r'''
        Transmitted glint, Stokes vector ``[I, Q, U, V]`` in units of :math:`E_\odot\mu_s/\pi` (i.e.
        :math:`\pi f_t`).

        Parameters
        ----------
        ws, wazi, stats, nu, f_tail, sigma2_tail, sigma2_coef, preset
            Wind speed (m/s), downwind azimuth (deg, from the Sun azimuth) and slope statistics, as in
            :meth:`coxmunk.coxmunk.sunglint.sunglint`.
        shadow : bool, optional
            Smith shadowing/hiding factor :math:`SH = 1/(1 + \Lambda(\theta_s) + \Lambda(\theta_u))` of
            [RossDion2005]_ (default False: the facet model then conserves the energy only approximately at
            grazing angles, see the tests).
        mean_slope : tuple of float, optional
            Slopes :math:`(\bar z_x, \bar z_y)` of the local mean surface in the Sun frame (x towards the Sun
            azimuth), e.g. the slope of a swell: the facet slopes are distributed around them (small-tilt
            approximation, method 4 of the tilted-plane tutorial). Arrays broadcast.
        basic : bool, optional
            Divide by :math:`m^2` (basic radiance :math:`L/m^2`, continuous across the interface).
        slope : bool or str, optional
            ``True``: return ``[z_up, z_cr, T_11, P]``; ``'check'``: ``[h, cos_i, cos_t, P, SH]``.

        Stokes parameters are referenced to the meridian plane of the looking direction (Q > 0: polarized in
        the vertical plane containing it), the angle of polarization counted counterclockwise as seen by the
        observer.
        '''
        m = self.m
        h, cos_i, cos_t, valid = self.facet()
        ws = np.asarray(ws, dtype=float)
        wazi = np.radians(np.asarray(wazi, dtype=float))
        with np.errstate(all='ignore'):
            zx = -h[..., 0] / h[..., 2] - mean_slope[0]
            zy = -h[..., 1] / h[..., 2] - mean_slope[1]
            z_up = np.cos(wazi) * zx + np.sin(wazi) * zy
            z_cr = -np.sin(wazi) * zx + np.cos(wazi) * zy
            P, s_up2, s_cr2 = slope_pdf(z_up, z_cr, ws, stats, nu, f_tail, sigma2_tail, sigma2_coef, preset)
            T11, T21, _ = fresnel_transmission(cos_i, m)
            mu_s, mu_u, cos_n = self.s[..., 2], self.u[..., 2], h[..., 2]
            if shadow:
                L = _reflection(0., 0., 0.).Lambda
                Ls = L(s_up2, s_cr2, np.cos(wazi) ** 2, self.sza)
                Lu = L(s_up2, s_cr2, np.cos(self.azi - wazi) ** 2, self.uza)
                SH = 1. / (1. + Ls + Lu)
            else:
                SH = 1.
            ft = (cos_i * cos_t / (mu_s * mu_u) * m ** 2 * P * SH
                  / (cos_n ** 4 * (cos_i - m * cos_t) ** 2))
            if basic:
                ft = ft / m ** 2
            I = np.pi * ft * T11
            pol = np.pi * ft * T21
            chi = self._rotation()
            Q, U = pol * np.cos(2 * chi), pol * np.sin(2 * chi)
        if slope == 'check':
            return [h, cos_i, cos_t, np.where(valid, P, np.nan), SH]
        if slope:
            return [np.where(valid, x, np.nan) for x in (z_up, z_cr, T11, P)]
        out = [np.where(valid, x, 0.) for x in (I, Q, U, 0. * I)]
        return [x[()] for x in out]


def transmitted_fraction(sza, ws, n_dev=400, n_psi=180, max_dev=None, m=1.334, **kwargs):
    r'''
    Fraction of the direct solar flux transmitted through the rough surface, by integration of the transmitted
    glint over the looking directions, :math:`\int f_t\,\mu_u\,d\Omega_u` (``basic=False``: the
    :math:`m^2` of the radiance is compensated by the compression of the solid angle). The directions are
    sampled around the refracted Sun (deviation from it, geometric spacing), which resolves the narrow lobe.
    ``kwargs`` go to :meth:`underwater_sunglint.sunglint` (slope statistics, ``shadow``).
    '''
    t0 = np.radians(refracted_sun(sza, m))
    max_dev = np.radians(max_dev if max_dev is not None else 60.)
    edges = np.concatenate([[0.], np.geomspace(1e-5, max_dev, n_dev)])
    dev = 0.5 * (edges[1:] + edges[:-1])
    psi = (np.arange(n_psi) + 0.5) * 2 * np.pi / n_psi
    D, PSI = np.meshgrid(dev, psi, indexing='ij')
    c = np.array([np.sin(t0), 0., np.cos(t0)])
    e1 = np.array([np.cos(t0), 0., -np.sin(t0)])
    e2 = np.array([0., 1., 0.])
    u = (np.cos(D)[..., None] * c + np.sin(D)[..., None] * (np.cos(PSI)[..., None] * e1
                                                             + np.sin(PSI)[..., None] * e2))
    uza = np.degrees(np.arccos(np.clip(u[..., 2], -1, 1)))
    azi = np.degrees(np.arctan2(u[..., 1], u[..., 0]))
    up = u[..., 2] > 0
    I = underwater_sunglint(sza, np.where(up, uza, 0.), azi, m=m).sunglint(ws, **kwargs)[0]
    dom = (np.cos(edges[:-1]) - np.cos(edges[1:]))[:, None] * (2 * np.pi / n_psi)
    return float(np.sum(np.where(up, I / np.pi * u[..., 2], 0.) * dom))


def transmitted_fraction_slopes(sza, ws, stats='cm_iso', n=801, zmax=None, m=1.334, **kwargs):
    r'''
    The same fraction computed in slope space, independently of the transmission function: each facet
    intercepts the share :math:`(\mathbf{s}\cdot\mathbf{n})/(\mu_s\cos\theta_n)` of the flux per unit
    horizontal area and transmits :math:`T_{11}`,

    .. math::

        T = \iint P(z_x, z_y)\,\frac{\mathbf{s}\cdot\mathbf{n}}{\mu_s\cos\theta_n}\,T_{11}(\mathbf{s}\cdot
        \mathbf{n})\,dz_x\,dz_y, \qquad \mathbf{s}\cdot\mathbf{n} > 0.

    No shadowing. A check of :func:`transmitted_fraction` (the Jacobian of the half-vector).
    '''
    ws = float(ws)
    if zmax is None:
        zmax = 12 * np.sqrt(0.003 + 0.00512 * ws) + 1.
    z = np.linspace(-zmax, zmax, n)
    ZX, ZY = np.meshgrid(z, z, indexing='ij')
    nrm = np.stack([-ZX, -ZY, np.ones_like(ZX)], axis=-1)
    nrm /= np.linalg.norm(nrm, axis=-1, keepdims=True)
    s = np.array([np.sin(np.radians(sza)), 0., np.cos(np.radians(sza))])
    cos_i = nrm @ s
    P = slope_pdf(ZX, ZY, ws, stats, **kwargs)[0]
    T11 = fresnel_transmission(np.clip(cos_i, 0, 1), m)[0]
    w = np.where(cos_i > 0, P * cos_i / (s[2] * nrm[..., 2]) * T11, 0.)
    return float(w.sum() * (z[1] - z[0]) ** 2)


def underwater_glint_disk(sza, uza, azi, ws, wazi=0., n_rings=2, u=0.6, m=1.334, **kwargs):
    r'''Transmitted glint ``[I, Q, U, V]`` of the limb-darkened solar disk (center at ``sza``), as
    :func:`coxmunk.sun.glint_disk` for the reflection: each point :math:`j` of the disk at
    :math:`(\theta_{s,j}, \phi_j)` gives the transmitted glint at the relative azimuths ``azi - phi_j`` and
    ``wazi - phi_j``, normalized by the irradiance of the disk center and averaged with the limb-darkened
    weights. All arguments broadcast, ``sza`` included; for large maps, see :func:`coxmunk.chunks.chunked`.'''
    from .sun import disk_samples, sun_angles
    off, w = disk_samples(n_rings, u=u)
    sza_j, phi_j = sun_angles(90. - np.asarray(sza, dtype=float), off)   # (..., n)
    ax = lambda a: np.asarray(a, dtype=float)[..., None]  # noqa: E731
    S = underwater_sunglint(sza_j, ax(uza), ax(azi) - phi_j, m=m).sunglint(ax(ws), ax(wazi) - phi_j, **kwargs)
    fac = np.where(sza_j < 90., w * np.cos(np.radians(sza_j)) / np.cos(np.radians(ax(sza))), 0.)
    return [np.sum(s_ * fac, axis=-1)[()] for s_ in S]


def transmitted_upwelling(vza, ws, L_u=None, wazi=0., n_dev=300, n_psi=144, max_dev=60., m=1.334, **kwargs):
    r'''
    Looking down: radiance above the surface, towards a sensor at the zenith angle ``vza`` (deg), of the
    upwelling radiance :math:`L_u` just below the rough surface, ``[I, Q, U]`` (Stokes parameters referenced to
    the meridian plane of the sensor, Q > 0 parallel to it).

    By the reciprocity of the transmission function (:math:`f_t(i\to o)/n_o^2 = f_t(o\to i)/n_i^2`,
    [Walter2007]_), the transmission from the water direction :math:`\mathbf{u}` (upwards) to the sensor
    direction :math:`\mathbf{v}` is that of :class:`underwater_sunglint` with the Sun at :math:`\mathbf{v}`,
    divided by :math:`m^2`:

    .. math::

        L(\mathbf{v}) = \int f_t^{a\to w}(\mathbf{v}\to\mathbf{u})\,\frac{1}{m^2}\,
        L_u(\mathbf{u})\,\mu_u\,d\Omega_u .

    For an isotropic :math:`L_u = 1`, :math:`I = T(\theta_v)/m^2`, :math:`T` the rough-surface transmittance of
    a beam from :math:`\theta_v` (:func:`transmitted_fraction`): the rough-surface counterpart of the flat-surface
    factor :math:`(1 - \rho(\theta_v))/m^2`.

    :param L_u: callable ``L_u(theta_w, phi_w)`` (deg) of the upwelling radiance just below the surface,
        travelling upwards in the direction of zenith angle ``theta_w`` and azimuth ``phi_w`` counted from the
        azimuth of the sensor (0: towards the sensor side); None: isotropic, 1.
    :param wazi: downwind azimuth (deg) counted from the azimuth of the sensor.

    The other arguments: as :func:`transmitted_fraction` and :meth:`underwater_sunglint.sunglint`.
    '''
    t0 = np.radians(refracted_sun(vza, m))
    max_dev = np.radians(max_dev)
    edges = np.concatenate([[0.], np.geomspace(1e-5, max_dev, n_dev)])
    dev = 0.5 * (edges[1:] + edges[:-1])
    psi = (np.arange(n_psi) + 0.5) * 2 * np.pi / n_psi
    D, PSI = np.meshgrid(dev, psi, indexing='ij')
    c = np.array([np.sin(t0), 0., np.cos(t0)])
    e1 = np.array([np.cos(t0), 0., -np.sin(t0)])
    e2 = np.array([0., 1., 0.])
    u = (np.cos(D)[..., None] * c + np.sin(D)[..., None] * (np.cos(PSI)[..., None] * e1
                                                             + np.sin(PSI)[..., None] * e2))
    up = u[..., 2] > 1e-9
    uza = np.degrees(np.arccos(np.clip(u[..., 2], -1, 1)))
    azi = np.degrees(np.arctan2(u[..., 1], u[..., 0]))
    g = underwater_sunglint(vza, np.where(up, uza, 0.), azi, m=m)
    I = g.sunglint(ws, wazi, basic=True, **kwargs)[0]
    _, cos_i, _, _ = g.facet()
    T11, T21, _ = fresnel_transmission(np.clip(cos_i, 0, 1), m)
    pol = np.where(T11 > 0, I * T21 / np.where(T11 > 0, T11, 1.), 0.)
    # rotation at the sensor: from its meridian plane to the plane of incidence (contains v and u)
    v = g.s
    em = np.array([0., 0., 1.]) - v[..., 2:3] * v
    ei = u - np.sum(u * v, axis=-1, keepdims=True) * v
    nm, ni = np.linalg.norm(em, axis=-1), np.linalg.norm(ei, axis=-1)
    with np.errstate(invalid='ignore', divide='ignore'):
        chi = np.arctan2(np.sum(np.cross(em / nm[..., None], ei / ni[..., None]) * v, axis=-1),
                         np.sum(em / nm[..., None] * ei / ni[..., None], axis=-1))
    chi = np.where((nm > 1e-12) & (ni > 1e-12), chi, 0.)
    Lu = 1. if L_u is None else L_u(uza, azi)
    w = np.where(up, Lu * u[..., 2] / np.pi, 0.) * \
        ((np.cos(edges[:-1]) - np.cos(edges[1:]))[:, None] * (2 * np.pi / n_psi))
    return [float(np.sum(I * w)), float(np.sum(pol * np.cos(2 * chi) * w)), float(np.sum(pol * np.sin(2 * chi) * w))]


def refracted_irradiance_1d(x, eta, sza, depths, m=1.334, nbins=None, slope=None):
    r'''
    Wave focusing: downward irradiance under a 1-D periodic surface :math:`\eta(x)` lit by the Sun in the
    :math:`(x, z)` plane, by ray tracing (vector Snell's law on the local surface, Fresnel transmittance).

    Each surface sample of width :math:`dx` intercepts the flux :math:`E_\odot\,\cos\omega\,\sqrt{1+\eta'^2}\,dx`
    (:math:`\omega` the local angle of incidence) and transmits :math:`T_{11}(\omega)` of it along the refracted
    ray, which crosses the depth :math:`D` (below the mean level) at
    :math:`x + (\eta + D)\,t_x/|t_z|`. The rays are binned at each depth; the irradiance is normalized by the
    irradiance on a horizontal surface above the water, :math:`E_\odot\cos\theta_s`, so that its mean over the
    period is the transmitted fraction (no attenuation by the water; shadowing of a facet by a crest ignored).
    The geometry is that of cylindrical waves: a 2-D sea focuses less sharply.

    :param x: uniform, periodic grid (m), the period being ``len(x) * dx``.
    :param eta: surface elevation (m) on ``x``.
    :param sza: solar zenith angle (deg); the Sun is towards +x (its light travels towards -x).
    :param depths: depths below the mean level (m).
    :param nbins: number of bins over the period (default ``len(x) // 8``).
    :param slope: :math:`\eta'(x)` if known (default: spectral derivative of ``eta``).
    :return: ``(xc, E)``, the bin centres and the irradiance, of shape ``(len(depths), nbins)``.
    '''
    x = np.asarray(x, dtype=float)
    eta = np.asarray(eta, dtype=float)
    n = len(x)
    dx = x[1] - x[0]
    L = n * dx
    if slope is None:
        k = 2 * np.pi * np.fft.rfftfreq(n, dx)
        slope = np.fft.irfft(1j * k * np.fft.rfft(eta), n)
    nbins = nbins or n // 8
    th = np.radians(sza)
    d = np.array([-np.sin(th), -np.cos(th)])                         # propagation of the sunlight
    norm = np.sqrt(1 + slope ** 2)
    nx, nz = -slope / norm, 1. / norm                                # upward normal
    cos_i = -(d[0] * nx + d[1] * nz)
    lit = cos_i > 0
    cos_i = np.clip(cos_i, 0, 1)
    cos_t = np.sqrt(1 - (1 - cos_i ** 2) / m ** 2)
    tx = d[0] / m + (cos_i / m - cos_t) * nx
    tz = d[1] / m + (cos_i / m - cos_t) * nz
    w = np.where(lit, cos_i * norm / np.cos(th) * fresnel_transmission(cos_i, m)[0], 0.)
    edges = np.linspace(x[0] - dx / 2, x[0] - dx / 2 + L, nbins + 1)
    E = np.empty((len(np.atleast_1d(depths)), nbins))
    for j, D in enumerate(np.atleast_1d(depths)):
        xl = x + (eta + D) * tx / np.abs(tz)
        xl = (xl - edges[0]) % L + edges[0]
        E[j] = np.histogram(xl, bins=edges, weights=w)[0] * dx / (L / nbins)
    return 0.5 * (edges[1:] + edges[:-1]), E


def water_mtf(kx, ky, path, scattering, theta0=0.05, cos_t=1., saa=0.):
    r'''
    Modulation transfer function of the water for the irradiance pattern carried by a beam, in the small-angle
    approximation of the scattering, with the phase function of Wells (1973),

    .. math::

        \tilde\beta(\boldsymbol\theta) = \frac{b_f}{2\pi}\,\frac{\theta_0}{(\theta_0^2 + \theta^2)^{3/2}},
        \qquad \int \tilde\beta\, d^2\theta = b_f ,

    whose 2-D Fourier transform is :math:`b_f\,e^{-\theta_0 s}`. A ray scattered at the distance :math:`z`
    along the path is displaced at the end of the path, of length :math:`r`, by :math:`(r - z)\,\theta`, so a
    pattern of spatial frequency :math:`\kappa` is multiplied by

    .. math::

        M(\kappa) = \exp\left(-b_f \int_0^r \left[1 - e^{-\theta_0 \kappa (r - z)}\right] dz\right)
                  = \exp\left(-b_f \left[r - \frac{1 - e^{-\theta_0 \kappa r}}{\theta_0 \kappa}\right]\right).

    :math:`M(0) = 1`: the forward-scattered light stays in the beam, only blurred; at high frequencies
    :math:`M \to e^{-b_f r}`, the unscattered fraction. On a horizontal plane under a beam refracted at
    :math:`\theta_t`, the displacements in the plane of incidence are stretched by :math:`1/\cos\theta_t`.

    :param kx, ky: spatial frequencies (rad/m) along x and y (broadcast).
    :param path: length of the path in the water (m).
    :param scattering: forward-scattering coefficient :math:`b_f` (1/m).
    :param theta0: angular width of the phase function (rad): half of the scattering within
        :math:`\sqrt{3}\,\theta_0` (5° for the default 0.05).
    :param cos_t: cosine of the zenith angle of the beam in the water.
    :param saa: azimuth of the plane of incidence (deg), from +x towards +y.
    '''
    ph = np.radians(saa)
    k_par = (kx * np.cos(ph) + ky * np.sin(ph)) / cos_t
    k_perp = -kx * np.sin(ph) + ky * np.cos(ph)
    u = theta0 * np.hypot(k_par, k_perp) * path
    with np.errstate(invalid='ignore', divide='ignore'):
        g = np.where(u > 1e-8, 1 - (1 - np.exp(-u)) / np.where(u > 1e-8, u, 1.), u / 2)   # 1 - (1-e^-u)/u
    return np.exp(-scattering * path * g)


def refracted_irradiance_2d(eta, dx, sza, depths, saa=0., m=1.334, nbins=None, slope_x=None, slope_y=None,
                            ray_noise=False, absorption=0., scattering=0., bb_ratio=0.0183, theta0=0.05):
    r'''
    Wave focusing on a 2-D sea: downward irradiance under a periodic surface :math:`\eta(x, y)`, by ray tracing
    (vector Snell's law on the local surface, Fresnel transmittance), the 2-D counterpart of
    :func:`refracted_irradiance_1d`, optionally attenuated by the water.

    Each surface cell of area :math:`dx^2` intercepts the flux :math:`E_\odot\cos\omega\,
    \sqrt{1+\eta_x^2+\eta_y^2}\,dx^2` and transmits :math:`T_{11}(\omega)` of it along the refracted ray
    :math:`\mathbf{t}`, which crosses the depth :math:`D` at :math:`(x, y) + (\eta + D)\,(t_x, t_y)/|t_z|`.
    The rays are binned at each depth (periodically); the irradiance is normalized by
    :math:`E_\odot\cos\theta_s`, so that without attenuation its mean is the transmitted fraction (shadowing of a
    facet by a crest ignored). The ray density must be much finer than the bins: use a grid finer than the
    shortest wave (e.g. 1 mm for 1 cm bins).

    **Water attenuation** (small-angle approximation): each ray loses
    :math:`e^{-(a + b_b)\,\ell}` along its own path :math:`\ell = (\eta + D)/|t_z|` (absorption and
    backscattering, :math:`b_b` = ``bb_ratio`` :math:`\times\,b`); the forward scattering
    :math:`b_f = b - b_b` does not remove light from the beam but blurs the pattern: the binned irradiance is
    filtered by :func:`water_mtf` along the path :math:`D/\cos\theta_t` of the refracted Sun. The light
    scattered outside the small angles, and the diffuse sky light, are not included.

    :param eta: surface elevation (m) on a square periodic grid, of shape ``(n, n)``, indexed ``[y, x]``.
    :param dx: grid spacing (m).
    :param sza: solar zenith angle (deg).
    :param depths: depths below the mean level (m).
    :param saa: solar azimuth (deg) counted from +x towards +y: the Sun is towards
        :math:`(\cos\phi_s, \sin\phi_s)` and its light travels the opposite way.
    :param nbins: number of bins along each axis (default ``n // 8``).
    :param slope_x, slope_y: :math:`\partial\eta/\partial x`, :math:`\partial\eta/\partial y` if known
        (default: spectral derivatives of ``eta``).
    :param ray_noise: also return, for each depth, the variance of the binned irradiance due to the finite number
        of rays, if they landed at random (the limit at depth, where the rays from neighbouring cells have
        crossed): :math:`\sum_i w_i^2\,(dx/\Delta)^4 / N_{bins}`, :math:`w_i` the ray weights and :math:`\Delta`
        the bin size, times the mean square of the MTF with scattering. Subtract it from the variance of the
        irradiance to remove the counting noise.
    :param absorption: absorption coefficient of the water :math:`a` (1/m).
    :param scattering: scattering coefficient :math:`b` (1/m).
    :param bb_ratio: backscattering ratio :math:`b_b/b` (default 0.0183, Petzold's average particle).
    :param theta0: angular width of the forward scattering (rad), see :func:`water_mtf`.
    :return: ``(xc, E)``: the bin centres along each axis (m, from 0) and the irradiance, of shape
        ``(len(depths), nbins, nbins)``, indexed ``[depth, y, x]`` (and the noise variance for each depth with
        ``ray_noise=True``).
    '''
    eta = np.asarray(eta, dtype=float)
    n = eta.shape[0]
    L = n * dx
    if slope_x is None or slope_y is None:
        k = 2 * np.pi * np.fft.fftfreq(n, dx)
        f = np.fft.fft2(eta)
        slope_x = np.real(np.fft.ifft2(1j * k[None, :] * f))
        slope_y = np.real(np.fft.ifft2(1j * k[:, None] * f))
    nbins = nbins or n // 8
    th, ph = np.radians(sza), np.radians(saa)
    d = np.array([-np.sin(th) * np.cos(ph), -np.sin(th) * np.sin(ph), -np.cos(th)])
    norm = np.sqrt(1 + slope_x ** 2 + slope_y ** 2)
    nx, ny, nz = -slope_x / norm, -slope_y / norm, 1. / norm
    cos_i = -(d[0] * nx + d[1] * ny + d[2] * nz)
    lit = cos_i > 0
    cos_i = np.clip(cos_i, 0, 1)
    cos_t = np.sqrt(1 - (1 - cos_i ** 2) / m ** 2)
    g = cos_i / m - cos_t
    tz = np.abs(d[2] / m + g * nz)
    sx = (d[0] / m + g * nx) / tz
    sy = (d[1] / m + g * ny) / tz
    w = (np.where(lit, cos_i * norm / np.cos(th) * fresnel_transmission(cos_i, m)[0], 0.)).ravel()
    del nx, ny, nz, cos_i, cos_t, g, lit, norm
    loss = absorption + bb_ratio * scattering
    inv_tz = (1. / tz).ravel()
    del tz
    xg = (np.arange(n) * dx)[None, :]
    yg = (np.arange(n) * dx)[:, None]
    db = L / nbins
    off = dx / 2                                   # bins aligned with the cells: exact for a flat surface
    depths = np.atleast_1d(depths)
    E = np.empty((len(depths), nbins, nbins))
    nv = np.empty(len(depths))
    cos_t0 = np.sqrt(1 - np.sin(th) ** 2 / m ** 2)
    kb = 2 * np.pi * np.fft.fftfreq(nbins, db)
    b_f = (1 - bb_ratio) * scattering
    for j, D in enumerate(depths):
        h = eta + D
        ix = (np.floor(((xg + h * sx + off) % L) / db).astype(np.int64) % nbins).ravel()
        iy = (np.floor(((yg + h * sy + off) % L) / db).astype(np.int64) % nbins).ravel()
        wj = w * np.exp(-loss * h.ravel() * inv_tz) if loss > 0 else w
        E[j] = np.bincount(iy * nbins + ix, weights=wj, minlength=nbins * nbins).reshape(nbins, nbins)
        nv[j] = np.sum(wj ** 2)
        if b_f > 0:
            M = water_mtf(kb[None, :], kb[:, None], D / cos_t0, b_f, theta0, cos_t0, saa)
            E[j] = np.real(np.fft.ifft2(np.fft.fft2(E[j]) * M))
            nv[j] *= np.mean(M ** 2)
    E *= dx * dx / (db * db)
    xc = (np.arange(nbins) + 0.5) * db - off
    if ray_noise:
        return xc, E, nv * (dx * dx / (db * db)) ** 2 / nbins ** 2
    return xc, E


class ShortWaveSea:
    r'''
    A random 2-D sea of short waves on a periodic square of side ``L`` (m), for the wave-focusing studies of
    :func:`refracted_irradiance_2d`.

    Saturation range (equal slope variance per octave, wavenumber spectrum :math:`F(k, \theta) \propto
    k^{-4} D(\theta)`) between the wavelengths ``lmin`` and ``lmax``, with the directional spreading
    :math:`D \propto \cos^{2s}((\theta - \theta_w)/2)` of waves travelling downwind. The spreading exponent
    :math:`s` and the level are set so that the slope variances along and across the wind are those of Cox and
    Munk, :math:`\sigma_u^2 = 3.16\times10^{-3}\,U` and :math:`\sigma_c^2 = 0.003 + 1.92\times10^{-3}\,U`
    (their ratio clipped to 1, isotropic, at low wind; a single realization scatters by a few percent around
    them). Random phases; the surface evolves with the dispersion relation of gravity-capillary waves,
    :math:`\omega^2 = g k + (\sigma/\rho) k^3`.

    :param L: side of the square (m); ``lmax`` must be at most ``L``.
    :param n: number of grid points along each axis.
    :param ws: wind speed (m/s).
    :param lmin, lmax: shortest and longest wavelengths (m).
    :param wazi: azimuth the wind blows to (deg), from +x towards +y.
    :param seed: random seed of the phases.

    Attributes: ``x`` (the grid along each axis), ``dx``, ``s2_up``, ``s2_cr`` (target slope variances) and
    ``s`` (spreading exponent).
    '''

    def __init__(self, L, n, ws, lmin=0.01, lmax=1., wazi=0., seed=0):
        self.L, self.n, self.dx = L, n, L / n
        self.x = np.arange(n) * self.dx
        k1 = 2 * np.pi * np.fft.fftfreq(n, self.dx)
        self.kx, self.ky = k1[None, :], k1[:, None]
        K = np.hypot(self.kx, self.ky)
        band = (K >= 2 * np.pi / lmax) & (K <= 2 * np.pi / lmin)
        TH = np.arctan2(self.ky, self.kx) - np.radians(wazi)
        self.s2_up, self.s2_cr = 3.16e-3 * ws, 3e-3 + 1.92e-3 * ws
        ratio = max(self.s2_up / self.s2_cr, 1.)
        th = np.linspace(-np.pi, np.pi, 3601)

        def r_of(s):      # ratio of the slope variances along and across the wind for cos^2s(theta/2)
            D = np.cos(th / 2) ** (2 * s)
            return np.sum(D * np.cos(th) ** 2) / np.sum(D * np.sin(th) ** 2)
        lo, hi = 0., 200.
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if r_of(mid) < ratio else (lo, mid)
        self.s = 0.5 * (lo + hi)
        F = np.zeros(K.shape)
        F[band] = K[band] ** -4 * np.abs(np.cos(TH[band] / 2)) ** (2 * self.s)
        dk = k1[1] - k1[0]
        F *= (self.s2_up + self.s2_cr) / (np.sum(K ** 2 * F) * dk * dk)
        phase = np.random.default_rng(seed).uniform(0, 2 * np.pi, K.shape)
        self._c0 = np.sqrt(2 * F * dk * dk) * np.exp(1j * phase) * n * n
        self._omega = np.sqrt(9.81 * K + 7.3e-5 * K ** 3)

    def fields(self, t=0., n_out=None):
        """
        elevation, slope along x and slope along y (m, indexed ``[y, x]``) at the time ``t`` (s), on the grid of
        ``n_out`` points along each axis (default ``n``; a finer grid, by Fourier interpolation, gives more rays
        to :func:`refracted_irradiance_2d` for the same sea)
        """
        n, N = self.n, n_out or self.n
        c = self._c0 * np.exp(-1j * self._omega * t)
        kx, ky = self.kx, self.ky
        if N != n:
            if N < n or n % 2:
                raise ValueError('n_out must be at least n, and n even')
            idx = np.r_[0:n // 2, N - n // 2:N]             # fftfreq ordering in the larger grid
            cc = np.zeros((N, N), complex)
            cc[np.ix_(idx, idx)] = c * (N / n) ** 2
            c = cc
            k1 = 2 * np.pi * np.fft.fftfreq(N, self.L / N)
            kx, ky = k1[None, :], k1[:, None]
        return (np.real(np.fft.ifft2(c)), np.real(np.fft.ifft2(1j * kx * c)), np.real(np.fft.ifft2(1j * ky * c)))
