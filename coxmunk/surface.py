r'''
Resolved sea surface: swell spectra and surfaces, the glint of a surface tilted by the swell, and the
refraction of swell by a current.

A long wave (swell) tilts the reference plane of the short wind waves: the glint of each point is the
glint of :class:`coxmunk.coxmunk.sunglint` over a plane tilted by the local swell slopes. The functions
here build such surfaces (:class:`SwellField`) and the glint as a function of the swell slopes
(:func:`glint_tilt_table`), as in Kudryavtsev et al. (2017a), and trace swell rays over a zonal current
jet as in Kudryavtsev et al. (2017b).

Conventions: wavenumber grids from :func:`numpy.fft.fftfreq`; elevation in m; time in s; gravity
:data:`G`.
'''

import numpy as np

from .coxmunk import sunglint

G = 9.81
'''Gravity (m/s2).'''


# --------------------------------------------------------------------------------------------
# spectra
# --------------------------------------------------------------------------------------------
def gaussian_spectrum(kx, ky, kp, theta_p, dk=0.2, dtheta=np.radians(15)):
    r'''Narrow swell spectrum (not normalized), Gaussian in wavenumber and direction:

    .. math::

        F \propto \exp\left[-\left(\frac{k - k_p}{\delta_k k_p}\right)^2
                            - \left(\frac{\theta - \theta_p}{\delta_\theta}\right)^2\right]

    with :math:`\theta = \arctan(k_y/k_x)` counted from the x axis (rad), :math:`\theta_p` the
    direction of propagation of the peak.'''
    k, th = np.hypot(kx, ky), np.arctan2(ky, kx)
    return np.exp(-((k - kp) / (dk * kp)) ** 2 - (np.angle(np.exp(1j * (th - theta_p))) / dtheta) ** 2)


def jonswap_spectrum(k_east, k_north, Tp, wave_to, gamma=3.3, s_spread=20):
    r'''JONSWAP spectrum of peak period ``Tp`` (s) converted to wavenumbers (deep water,
    :math:`F(\mathbf{k}) = S(\omega)\,\frac{d\omega}{dk}/k`), with a :math:`\cos^{2s}` spreading
    around the azimuth ``wave_to`` (deg, clockwise from North, toward which the waves travel). Not
    normalized; 0 at :math:`k = 0`.'''
    K = np.hypot(k_east, k_north)
    wp = 2 * np.pi / Tp
    with np.errstate(divide='ignore', invalid='ignore'):
        om = np.sqrt(G * K)
        sig = np.where(om <= wp, 0.07, 0.09)
        S_om = om ** -5 * np.exp(-1.25 * (wp / om) ** 4) * gamma ** np.exp(-(om - wp) ** 2 / (2 * sig ** 2 * wp ** 2))
        return np.nan_to_num(S_om * (0.5 * G / om) / K
                             * np.cos((np.arctan2(k_east, k_north) - np.radians(wave_to)) / 2) ** (2 * s_spread))


# --------------------------------------------------------------------------------------------
# surfaces
# --------------------------------------------------------------------------------------------
class SwellField:
    r'''Linear random swell on a periodic square grid.

    Parameters
    ----------
    F : numpy.ndarray
        Directional spectrum on the FFT wavenumber grid (shape (n, n), rows: y or North, columns: x
        or East), from :func:`gaussian_spectrum` or :func:`jonswap_spectrum`.
    k1 : numpy.ndarray
        The 1-D wavenumbers of the grid, ``2 pi fftfreq(n, dx)`` (rad/m).
    Hs : float
        Significant wave height (m): the spectrum is normalized so that the elevation variance is
        :math:`(H_s/4)^2`.
    rng : numpy.random.Generator
        Random phases (one draw of ``uniform(0, 2 pi, F.shape)``).
    current : tuple, optional
        Uniform current (m/s) along x (East) and y (North), which Doppler-shifts the frequencies:
        :math:`\Omega = \sqrt{g k} + \mathbf{k}\cdot\mathbf{u}`.

    Attributes
    ----------
    F : numpy.ndarray
        Normalized spectrum (m^2 per (rad/m)^2).
    KX, KY, K : numpy.ndarray
        Wavenumber grids.
    '''

    def __init__(self, F, k1, Hs, rng, current=(0., 0.)):
        self.n = len(k1)
        self.KX, self.KY = np.meshgrid(k1, k1)
        self.K = np.hypot(self.KX, self.KY)
        self.dk2 = (k1[1] - k1[0]) ** 2
        self.F = F * (Hs / 4) ** 2 / (F.sum() * self.dk2)
        self.amp = np.sqrt(2 * self.F * self.dk2) * np.exp(1j * rng.uniform(0, 2 * np.pi, F.shape))
        self.current = current

    def fields(self, t=0., current=None, which=('elevation', 'slope_x', 'slope_y')):
        r'''Fields at time ``t`` (s): any of ``'elevation'``, ``'slope_x'``, ``'slope_y'`` (East and
        North slopes) and ``'elevation_k'`` (elevation filtered by :math:`|k|`, the swell
        orbital-velocity divergence up to a factor), as a list in the order of ``which``.'''
        cx, cy = self.current if current is None else current
        A = self.amp * np.exp(-1j * (np.sqrt(G * self.K) + self.KX * cx + self.KY * cy) * t) * self.n * self.n
        mult = {'elevation': 1., 'slope_x': 1j * self.KX, 'slope_y': 1j * self.KY, 'elevation_k': self.K}
        return [np.real(np.fft.ifft2(mult[w] * A)) for w in which]


def glint_tilt_table(sza, vza, azi, ws, wazi=0., slopes=np.linspace(-0.08, 0.08, 21), stats='bh2006',
                     method='cubic'):
    r'''Interpolator of :math:`\ln I` as a function of the swell slopes :math:`(\zeta_x, \zeta_y)` and of
    the wind speed, for one Sun-sensor geometry: the glint of :class:`~coxmunk.coxmunk.sunglint` over a
    reference plane tilted by the swell (x toward the Sun azimuth). Called on points
    ``(zeta_x, zeta_y, U)``; computed in one vectorized call.'''
    from scipy.interpolate import RegularGridInterpolator
    ws = np.asarray(ws, dtype=float)
    a, b = np.meshgrid(slopes, slopes, indexing='ij')
    tilt = np.degrees(np.arctan(np.hypot(a, b)))[..., None]
    tilt_azi = np.degrees(np.arctan2(-b, -a))[..., None]
    I = sunglint(sza, vza, azi, tilt=tilt, tilt_azi=tilt_azi).sunglint(ws, wazi, stats=stats)[0]
    return RegularGridInterpolator((slopes, slopes, ws), np.log(I), method=method)


# --------------------------------------------------------------------------------------------
# swell over a zonal current jet u(y) along x
# --------------------------------------------------------------------------------------------
def jet(y, U0, W):
    r'''Gaussian zonal jet :math:`u_x = -U_0 e^{-(y/W)^2}` (toward -x for ``U0`` > 0) and its derivative
    :math:`\partial u_x/\partial y`.'''
    e = np.exp(-(y / W) ** 2)
    return -U0 * e, 2 * y / W ** 2 * U0 * e


def trace_rays(x0, y0, kx0, ky0, current, duration, nt=3000):
    r'''Swell rays over a zonal current :math:`u_x(y)`: Hamilton's equations with
    :math:`\Omega = \sqrt{g k} + k_x u_x(y)` (Kudryavtsev et al., 2017b, eqs. 2-3),

    .. math::

        \dot x = c_g\frac{k_x}{k} + u_x, \quad \dot y = c_g\frac{k_y}{k}, \quad
        \dot k_x = 0, \quad \dot k_y = -k_x \frac{\partial u_x}{\partial y},

    integrated with a 4th-order Runge-Kutta scheme. ``current(y)`` returns ``(u_x, du_x/dy)``.
    Returns the positions, shape ``(nt + 1, 2, nrays)``.'''
    def rhs(x, y, kx, ky):
        k = np.hypot(kx, ky)
        cg = 0.5 * np.sqrt(G / k)
        u, du = current(y)
        return cg * kx / k + u, cg * ky / k, 0 * kx, -kx * du

    s = tuple(np.asarray(v, dtype=float) for v in np.broadcast_arrays(x0, y0, kx0, ky0))
    out, dt = [np.array(s[:2])], duration / nt
    for _ in range(nt):
        a = rhs(*s)
        b = rhs(*[s[j] + dt / 2 * a[j] for j in range(4)])
        c = rhs(*[s[j] + dt / 2 * b[j] for j in range(4)])
        d = rhs(*[s[j] + dt * c[j] for j in range(4)])
        s = tuple(s[j] + dt / 6 * (a[j] + 2 * b[j] + 2 * c[j] + d[j]) for j in range(4))
        out.append(np.array(s[:2]))
    return np.array(out)


def jet_energy_profile(ys, U0, W, kp, theta_p, dtheta, direction=1, k=None, theta=None):
    r'''Swell energy across a Gaussian zonal jet (:func:`jet`), relative to the incoming energy, for a
    swell entering from the south (y < 0) with a spectrum Gaussian around ``kp`` (width 0.2 ``kp``) and
    ``theta_p`` (rad from +x, width ``dtheta``); ``direction=-1`` mirrors it (waves heading toward -x,
    with a jet toward -x).

    The jet is uniform along x, so :math:`k_x` and :math:`\Omega` are conserved along the rays; the
    wavenumber at each ``y`` maps back analytically to the incoming one, and the wave action spectral
    density is conserved, :math:`E(\mathbf{k}) = E_0(\mathbf{k}_0)\,\omega(\mathbf{k})/\omega(\mathbf{k}_0)`.
    Waves with a turning point are tracked: those reflected north of ``y`` are counted twice, those
    that cannot come from the south are not counted.'''
    k = np.linspace(0.5, 1.8, 260) * kp if k is None else k
    theta = np.radians(np.linspace(-180, 180, 721)) if theta is None else theta
    KK, TH = np.meshgrid(k, theta)
    KX, KY = KK * np.cos(TH), KK * np.sin(TH)

    def E0(kx_, ky_):
        if direction < 0:  # mirror image: waves heading toward -x
            kx_ = -kx_
        return np.exp(-((np.hypot(kx_, ky_) - kp) / (0.2 * kp)) ** 2
                      - (np.angle(np.exp(1j * (np.arctan2(ky_, kx_) - theta_p))) / dtheta) ** 2)

    om = np.sqrt(G * KK)
    crit = np.sqrt(G * np.abs(KX))
    e = lambda y: np.exp(-(y / W) ** 2)  # noqa: E731
    sigma_min = lambda Om, emax: Om + KX * U0 * np.where(KX > 0, 0., emax)  # noqa: E731 (min intrinsic freq.)
    out = []
    for y in ys:
        Om = om + KX * jet(y, U0, W)[0]
        from_south = sigma_min(Om, e(min(y, 0.))) > crit           # no turning point on the way from the south
        turns_north = sigma_min(Om, e(max(y, 0.))) <= crit         # reflected north of y
        k0 = Om ** 2 / G
        k0y = np.sqrt(np.clip(k0 ** 2 - KX ** 2, 0, None))
        ok = np.where(KY > 0, from_south, from_south & turns_north) & (k0 > np.abs(KX))
        E = np.where(ok, E0(KX, k0y) * om / np.sqrt(G * k0), 0.)
        out.append((E * KK).sum())
    out = np.array(out)
    return out / out[0]


# --------------------------------------------------------------------------------------------
# glint of a surface tilted by resolved slopes, in geographic conventions
# --------------------------------------------------------------------------------------------
def glint_reflectance(sza, saa, vza, vaa, ws, wind_to, slope_east=0., slope_north=0., stats='bh2006', m=1.334,
                      **kwargs):
    r'''Glint reflectance of a sea surface tilted by resolved slopes, in the conventions of satellite
    metadata: azimuths in degrees clockwise from North (``saa``, ``vaa``: toward the Sun and the
    sensor; ``wind_to``: toward which the wind blows), slopes :math:`\partial\zeta/\partial E` and
    :math:`\partial\zeta/\partial N`. Vectorized over all inputs.

    The reference plane of the wind waves is tilted by the slopes (slope :math:`\arctan|\nabla\zeta|`,
    normal leaning toward :math:`-\nabla\zeta`). The result is normalized by the irradiance on a
    **horizontal** surface, :math:`\rho_g = \pi L_g / (E_s \cos\theta_s)`, i.e. the reflectance of
    :class:`~coxmunk.coxmunk.sunglint` (relative to the tilted plane) times
    :math:`\cos\theta_s'/\cos\theta_s`; it is 0 where the Sun or the sensor is below the plane.'''
    d = np.radians
    saa = np.asarray(saa, dtype=float)
    cs, ss = np.cos(d(saa)), np.sin(d(saa))
    zx, zy = slope_east * ss + slope_north * cs, slope_east * cs - slope_north * ss   # Sun frame of the package
    g = sunglint(sza, vza, np.asarray(vaa) - saa, m=m,
                 tilt=np.degrees(np.arctan(np.hypot(zx, zy))), tilt_azi=np.degrees(np.arctan2(-zy, -zx)))
    I = g.sunglint(ws, np.asarray(wind_to) - saa, stats=stats, **kwargs)[0]
    return I * g.mu0 / np.cos(d(sza))


def glint_tilt_gradient(sza, saa, vza, vaa, ws, wind_to, h=1e-3, **kwargs):
    r'''Gradient :math:`\mathbf{g} = \partial\ln\rho_g / \partial(\zeta_E, \zeta_N)` of
    :func:`glint_reflectance` at zero slope (centred differences of step ``h``): the linear
    transfer from the swell slopes to the glint modulation (Kudryavtsev et al., 2017a). Returns
    ``(g_E, g_N)``.'''
    f = lambda e, n: np.log(glint_reflectance(sza, saa, vza, vaa, ws, wind_to, e, n, **kwargs))  # noqa: E731
    return np.array([f(h, 0) - f(-h, 0), f(0, h) - f(0, -h)]) / (2 * h)


def glint_slope_shift(sza, vza, azi, tilt, tilt_azi, ws, wazi=0., stats='bh2006', local_cosines=True, m=1.334):
    r'''Small-tilt approximation of the glint over a tilted reference plane: the slopes of the reflecting
    facet, computed in the horizontal frame, are shifted by the slope of the plane,
    :math:`z \to z + \tan\beta\,(\cos\phi_p, \sin\phi_p)`, as in two-scale models. Angles in degrees,
    conventions of :class:`~coxmunk.coxmunk.sunglint`; Gram-Charlier ``stats``; no shadowing.

    Returns the glint normalized by the irradiance on a horizontal surface; with ``local_cosines``, the
    viewing and facet cosines are taken relative to the plane (variant 4b of the *tilted reference
    plane* tutorial, median error about 1% per degree of tilt), otherwise relative to the vertical (4a).
    The exact result is :class:`~coxmunk.coxmunk.sunglint` with ``tilt`` and ``tilt_azi``.'''
    from .slopes import pdf_gram_charlier
    r = np.radians
    ts, tv, ph, b, p = (r(np.asarray(a, dtype=float)) for a in (sza, vza, azi, tilt, tilt_azi))
    s = np.stack(np.broadcast_arrays(np.sin(ts), 0 * ph, np.cos(ts)))
    v = np.stack(np.broadcast_arrays(np.sin(tv) * np.cos(ph), np.sin(tv) * np.sin(ph), np.cos(tv)))
    s, v = np.broadcast_arrays(s, v)
    n = (s + v) / np.sqrt(((s + v) ** 2).sum(0))
    zx = -n[0] / n[2] + np.tan(b) * np.cos(p)
    zy = -n[1] / n[2] + np.tan(b) * np.sin(p)
    w = r(wazi)
    zup, zcr = np.cos(w) * zx + np.sin(w) * zy, -np.sin(w) * zx + np.cos(w) * zy
    omega = np.arccos(np.clip((s * n).sum(0), -1, 1))
    if local_cosines:
        muv = sunglint._to_plane(*v, b, p)[2]
        mun = sunglint._to_plane(*n, b, p)[2]
    else:
        muv, mun = v[2], n[2]
    c = np.cos(omega)
    rac = np.sqrt(m ** 2 - np.sin(omega) ** 2)
    R11 = 0.5 * (((rac - m ** 2 * c) / (rac + m ** 2 * c)) ** 2 + ((c - rac) / (c + rac)) ** 2)
    return np.pi * pdf_gram_charlier(zup, zcr, ws, stats) * R11 / (4 * s[2] * muv * mun ** 4)
