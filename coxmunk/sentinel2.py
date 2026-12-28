r'''
Simulation of Sentinel-2 MSI images of the sun glint over a resolved sea surface (experimental).

The pieces of the *Simulating a Sentinel-2 L1C image of swell in the sun glint* tutorial:

* :class:`~coxmunk.sentinel2.MSIGeometry`: idealized viewing geometry of the push-broom MSI: 12 staggered detectors, the
  parallax between the odd and even ones, the along-track offsets of the bands, hence a viewing
  direction **and an acquisition time** per band and detector;
* the refractive index of the water at the wavelength of each band (:func:`~coxmunk.sentinel2.band_index`,
  :func:`coxmunk.water.refractive_index`), for the glint and the Fresnel-reflected paths;
* :class:`~coxmunk.sentinel2.Atmosphere`: single-scattering path reflectance (Rayleigh + Henyey-Greenstein aerosol, with
  the Fresnel-reflected paths), direct and diffuse transmittances, ozone;
* :class:`~coxmunk.sentinel2.Scene`: a swell field (:class:`coxmunk.surface.SwellField`) seen by one band: glint of the
  tilted surface at the band's time and direction, atmosphere, MTF, pixel aggregation, noise and
  L1C digital numbers;
* :func:`~coxmunk.sentinel2.cross_spectrum_analysis`: direction and phase speed of the swell from the cross-spectrum of
  two bands acquired at different times (Kudryavtsev et al., 2017a, b).

Azimuths are in degrees clockwise from North; distances in m; the band constants (:data:`~coxmunk.sentinel2.BANDS`)
are the ESA values used in the tutorial. This is a controlled model for method studies, not a
replacement of the real per-band angle grids of the L1C metadata.
'''

import numpy as np

from .surface import G, glint_reflectance
from .water import refractive_index

TIME_OFFSETS = {
    'B02': 0.000, 'B08': 0.264, 'B03': 0.527, 'B10': 0.851, 'B04': 1.005, 'B05': 1.269, 'B11': 1.468,
    'B06': 1.525, 'B07': 1.790, 'B8A': 2.055, 'B12': 2.085, 'B01': 2.314, 'B09': 2.586,
}
'''Acquisition time of each of the 13 bands after B02 (s): the ESA table of the inter-band time delays
(Copernicus technical guide, as published by Binet et al., 2022, Table 2), in the order of the bands in the
focal planes (B02, B08, B03, B10, B04, B05, B11, B06, B07, B8A, B12, B01, B09). Mean values over the field
of view, time and satellites; the true delays vary by up to about 2 % along and across track (Binet et al.,
2022). The ``tau`` of :data:`~coxmunk.sentinel2.BANDS` are these values.'''

BANDS = {
    # band: wavelength (nm), resolution (m), solar irradiance E0 (W m-2 um-1), reference radiance
    # Lref (W m-2 sr-1 um-1) and SNR at Lref (requirements), time offset to B02 (s), water-leaving
    # reflectance of clear oceanic water
    'B01': dict(wl=443, res=60, E0=1884.69, Lref=129.0, SNR=129, tau=TIME_OFFSETS['B01'], rho_w=0.0150),
    'B02': dict(wl=492, res=10, E0=1941.63, Lref=128.0, SNR=154, tau=TIME_OFFSETS['B02'], rho_w=0.0120),
    'B03': dict(wl=560, res=10, E0=1822.61, Lref=128.0, SNR=168, tau=TIME_OFFSETS['B03'], rho_w=0.0050),
    'B04': dict(wl=665, res=10, E0=1512.79, Lref=108.0, SNR=142, tau=TIME_OFFSETS['B04'], rho_w=0.0008),
    'B05': dict(wl=704, res=20, E0=1424.64, Lref=74.5, SNR=117, tau=TIME_OFFSETS['B05'], rho_w=0.0003),
    'B06': dict(wl=740, res=20, E0=1287.61, Lref=68.0, SNR=89, tau=TIME_OFFSETS['B06'], rho_w=0.0),
    'B07': dict(wl=783, res=20, E0=1162.08, Lref=67.0, SNR=105, tau=TIME_OFFSETS['B07'], rho_w=0.0),
    'B08': dict(wl=833, res=10, E0=1036.39, Lref=103.0, SNR=174, tau=TIME_OFFSETS['B08'], rho_w=0.0),
    'B8A': dict(wl=865, res=20, E0=955.32, Lref=52.5, SNR=72, tau=TIME_OFFSETS['B8A'], rho_w=0.0),
    'B11': dict(wl=1614, res=20, E0=245.59, Lref=4.0, SNR=100, tau=TIME_OFFSETS['B11'], rho_w=0.0),
    'B12': dict(wl=2202, res=20, E0=85.25, Lref=1.5, SNR=100, tau=TIME_OFFSETS['B12'], rho_w=0.0),
}
'''Band constants: wavelength, resolution, solar irradiance, reference radiance and SNR, time offset to
B02 and water-leaving reflectance of clear oceanic water. A band may also give the refractive index of the
water ``m`` (see :func:`~coxmunk.sentinel2.band_index`). All the bands but the atmospheric B09 (water vapour)
and B10 (cirrus), which the single-scattering atmosphere of :class:`~coxmunk.sentinel2.Atmosphere` does not
model (their time offsets are in :data:`~coxmunk.sentinel2.TIME_OFFSETS`). B01, B05-B07 and B8A: central
wavelength and E0 of the S2A L1C metadata, Lref and SNR of Drusch et al. (2012, Table 1).'''


def band_index(band, bands=BANDS):
    '''Refractive index of the water in ``band``: the band's ``m`` if given, else
    :func:`coxmunk.water.refractive_index` at its wavelength (20 °C, 33 PSU): 1.343 in B02, 1.320 in B11,
    1.299 in B12. Give ``m=1.334`` in the band constants to keep the index of the visible.'''
    b = bands[band]
    return b['m'] if 'm' in b else float(refractive_index(b['wl']))


# --------------------------------------------------------------------------------------------
# viewing geometry
# --------------------------------------------------------------------------------------------
class MSIGeometry:
    r'''Idealized MSI viewing geometry.

    Each line of sight points along track by :math:`\pm d_b = \pm V (t_0 + \tau_b)`, forward for the
    odd detectors and backward for the even ones; the ground point is seen at :math:`t = \mp d_b/V`;
    the viewing zenith angle includes the Earth curvature. :math:`t_0` = 1.16 s is half the odd/even
    lag of B02 (Krauss, 2021).

    Parameters
    ----------
    heading : float
        Azimuth of the ground track (deg; 192 for a descending orbit at mid latitudes).
    '''
    H = 786e3              #: altitude (m)
    R_E = 6371e3           #: Earth radius (m)
    SWATH = 290e3          #: swath width (m)
    NDET = 12              #: number of detectors
    T0_DET = 2.32 / 2      #: half odd/even lag of B02 (s)

    def __init__(self, heading=192., bands=BANDS):
        self.heading = heading
        self.bands = bands
        self.V = np.sqrt(3.986e14 / (self.R_E + self.H)) * self.R_E / (self.R_E + self.H)   # ground speed
        self.W_DET = self.SWATH / self.NDET
        h = np.radians(heading)
        self.a_hat = np.array([np.sin(h), np.cos(h)])      # along track (E, N)
        self.c_hat = np.array([np.cos(h), -np.sin(h)])     # right of the track (E, N)

    def detector(self, X):
        '''Detector number (1-12) for the across-track distance ``X`` (m, right of the track).'''
        return np.clip(((np.asarray(X) + self.SWATH / 2) // self.W_DET).astype(int) + 1, 1, self.NDET)

    def view(self, X, band):
        '''Viewing zenith and azimuth (deg) and acquisition time (s, relative to the ground track) of a
        ground point at the across-track distance ``X``, for one band.'''
        odd = self.detector(X) % 2 == 1
        along = np.where(odd, 1., -1.) * self.V * (self.T0_DET + self.bands[band]['tau'])
        t = -along / self.V
        dE = -X * self.c_hat[0] - along * self.a_hat[0]            # horizontal vector toward the satellite
        dN = -X * self.c_hat[1] - along * self.a_hat[1]
        dist = np.hypot(dE, dN)
        vza = np.degrees(np.arctan(dist / self.H) + dist / self.R_E)
        vaa = np.degrees(np.arctan2(dE, dN)) % 360
        return vza, vaa, t


# --------------------------------------------------------------------------------------------
# atmosphere
# --------------------------------------------------------------------------------------------
def tau_rayleigh(wl_nm):
    '''Rayleigh optical thickness at sea level (Bodhaine-like fit), wavelength in nm.'''
    l = wl_nm / 1e3  # noqa: E741
    return 0.008569 * l ** -4 * (1 + 0.0113 * l ** -2 + 0.00013 * l ** -4)


def _fresnel_r11(theta, m=1.334):
    c = np.cos(theta)
    rac = np.sqrt(m ** 2 - np.sin(theta) ** 2)
    return 0.5 * (((rac - m ** 2 * c) / (rac + m ** 2 * c)) ** 2 + ((c - rac) / (c + rac)) ** 2)


class Atmosphere:
    r'''Single-scattering atmosphere over the sea.

    The path reflectance has the direct backscattering and the two paths with one Fresnel reflection,
    for Rayleigh and Henyey-Greenstein aerosol phase functions; the transmittances are Beer's law,
    with a diffuse transmittance that keeps the forward-scattered aerosol light; ozone absorbs in
    ``tau_o3``.

    Parameters
    ----------
    sza, saa : float
        Sun zenith and azimuth angles (deg).
    taua550, angstrom, omega_a, g_a : float
        Aerosol optical thickness at 550 nm, Angstrom exponent, single-scattering albedo and asymmetry
        parameter.
    tau_o3 : dict
        Ozone optical thickness per band.
    bands : dict
        Band constants (:data:`~coxmunk.sentinel2.BANDS`); the Fresnel reflectance uses the refractive index of
        each band (:func:`~coxmunk.sentinel2.band_index`).
    '''

    def __init__(self, sza, saa, taua550=0.08, angstrom=1.0, omega_a=0.95, g_a=0.7, tau_o3=None, bands=BANDS):
        self.sza, self.saa = sza, saa
        self.taua550, self.angstrom, self.omega_a, self.g_a = taua550, angstrom, omega_a, g_a
        # 300 DU; B01, B05-B07, B8A: gasabs (REPTRAN) ozone optical thickness averaged over the band (S2A L1C limits)
        self.tau_o3 = tau_o3 if tau_o3 is not None else {
            'B01': 0.001, 'B02': 0.007, 'B03': 0.031, 'B04': 0.016, 'B05': 0.007, 'B06': 0.004, 'B07': 0.002,
            'B08': 0.001, 'B8A': 0.0004, 'B11': 0., 'B12': 0.}
        self.bands = bands

    def components(self, band, vza, vaa):
        '''``rho_path``, ``T_dir``, ``t_diff`` and ``t_gas`` of one band for the viewing directions.'''
        wl = self.bands[band]['wl']
        tr, ta = tau_rayleigh(wl), self.taua550 * (wl / 550.) ** -self.angstrom
        sza, G_A, OMEGA_A = self.sza, self.g_a, self.omega_a
        ms, mv = np.cos(np.radians(sza)), np.cos(np.radians(vza))
        ss, sv = np.sin(np.radians(sza)), np.sin(np.radians(vza))
        cphi = np.cos(np.radians(vaa - self.saa))
        c_minus = -ms * mv - ss * sv * cphi            # direct backscattering
        c_plus = ms * mv - ss * sv * cphi              # paths with one Fresnel reflection
        m = band_index(band, self.bands)
        rF = _fresnel_r11(np.radians(sza), m) + _fresnel_r11(np.radians(vza), m)
        p_ray = lambda c: 0.75 * (1 + c ** 2)  # noqa: E731
        p_hg = lambda c: (1 - G_A ** 2) / (1 + G_A ** 2 - 2 * G_A * c) ** 1.5  # noqa: E731
        airmass = 1 / ms + 1 / mv
        return dict(
            rho_path=(tr * (p_ray(c_minus) + rF * p_ray(c_plus))
                      + OMEGA_A * ta * (p_hg(c_minus) + rF * p_hg(c_plus))) / (4 * ms * mv),
            T_dir=np.exp(-(tr + ta) * airmass),
            t_diff=np.exp(-(tr / 2 + ta * (1 - OMEGA_A * (1 + G_A) / 2)) * airmass),
            t_gas=np.exp(-self.tau_o3[band] * airmass))

    def toa(self, band, vza, vaa, rho_g):
        r'''TOA reflectance :math:`t_{gas}(\rho_{path} + T_{dir}\rho_g + t_{diff}\rho_w)`.'''
        a = self.components(band, vza, vaa)
        return a['t_gas'] * (a['rho_path'] + a['T_dir'] * rho_g + a['t_diff'] * self.bands[band]['rho_w'])


# --------------------------------------------------------------------------------------------
# sensor
# --------------------------------------------------------------------------------------------
def mtf(freq, res, mtf_nyquist=0.30):
    '''Gaussian optical MTF on the spatial frequencies ``freq`` (cycles/m) such that optics x pixel
    integration equals ``mtf_nyquist`` at the Nyquist frequency of the resolution ``res`` (m).'''
    fn = 1 / (2 * res)
    s2_psf = -np.log(mtf_nyquist / np.sinc(0.5)) / (2 * np.pi ** 2 * fn ** 2)
    return np.exp(-2 * np.pi ** 2 * s2_psf * freq ** 2)


def aggregate(a, f):
    '''Mean over blocks of ``f`` x ``f`` pixels.'''
    return a.reshape(a.shape[0] // f, f, a.shape[1] // f, f).mean((1, 3))


def dn_to_reflectance(dn, quantification=1e4, offset=-1000):
    '''TOA reflectance from L1C digital numbers (processing baseline >= 04.00).'''
    return (np.asarray(dn, dtype=float) + offset) / quantification


class Scene:
    r'''A swell field seen by the MSI.

    Parameters
    ----------
    swell : coxmunk.surface.SwellField
        The resolved surface, on a grid of step ``dx`` with East along the columns.
    X : numpy.ndarray
        Across-track distance (m) of each grid cell.
    dx : float
        Grid step (m).
    sza, saa : float
        Sun zenith and azimuth (deg).
    ws, wind_to : float
        Wind speed (m/s) and direction toward which it blows (deg).
    atmosphere : Atmosphere
    geometry : MSIGeometry, optional
    rng : numpy.random.Generator, optional
        For the radiometric noise.
    stats : str or object, optional
        Slope statistics of the wind waves.
    bands : dict
        Band constants (:data:`~coxmunk.sentinel2.BANDS`); the glint uses the refractive index of each band
        (:func:`~coxmunk.sentinel2.band_index`).
    '''

    def __init__(self, swell, X, dx, sza, saa, ws, wind_to, atmosphere, geometry=None, rng=None, stats='bh2006',
                 bands=BANDS):
        self.swell, self.X, self.dx = swell, X, dx
        self.sza, self.saa, self.ws, self.wind_to = sza, saa, ws, wind_to
        self.atmosphere = atmosphere
        self.geometry = geometry or MSIGeometry()
        self.rng = rng if rng is not None else np.random.default_rng()
        self.stats, self.bands = stats, bands
        n = X.shape[0]
        self.freq = np.hypot(*np.meshgrid(np.fft.fftfreq(n, dx), np.fft.fftfreq(n, dx)))

    def slopes_seen(self, band):
        '''Swell slopes (East, North) at the acquisition time of each pixel in ``band``.'''
        _, _, t = self.geometry.view(self.X, band)
        sx, sy = np.empty(self.X.shape), np.empty(self.X.shape)
        for ti in np.unique(t):                       # one surface per acquisition time
            a1, a2 = self.swell.fields(ti, which=('slope_x', 'slope_y'))
            sel = t == ti
            sx[sel], sy[sel] = a1[sel], a2[sel]
        return sx, sy

    def glint(self, band, slopes=(0., 0.)):
        '''Glint reflectance in the viewing directions of ``band``.'''
        vza, vaa, _ = self.geometry.view(self.X, band)
        return glint_reflectance(self.sza, self.saa, vza, vaa, self.ws, self.wind_to, *slopes, stats=self.stats,
                                 m=band_index(band, self.bands))

    def simulate_band(self, band, time_from=None, view_from=None, res=None, noise=True):
        '''TOA reflectance (noise-free), L1C digital numbers and noise standard deviation of one band, on
        its native grid unless ``res`` is given. ``time_from`` / ``view_from``: take the acquisition time
        / viewing direction of another band.'''
        b = self.bands[band]
        res = int(res or b['res'])
        vza, vaa, _ = self.geometry.view(self.X, view_from or band)
        sx, sy = self.slopes_seen(time_from or band)
        rho_g = glint_reflectance(self.sza, self.saa, vza, vaa, self.ws, self.wind_to, sx, sy, stats=self.stats,
                                  m=band_index(band, self.bands))
        rho = self.atmosphere.toa(band, vza, vaa, rho_g)
        rho = aggregate(np.real(np.fft.ifft2(np.fft.fft2(rho) * mtf(self.freq, res))), int(res / self.dx))
        mus = np.cos(np.radians(self.sza))
        L = rho * b['E0'] * mus / np.pi
        sigma_rho = b['Lref'] / b['SNR'] * np.sqrt(L / b['Lref']) * np.pi / (b['E0'] * mus)
        noisy = rho + (self.rng.normal(size=rho.shape) * sigma_rho if noise else 0.)
        dn = np.clip(np.round(noisy * 1e4) + 1000, 0, 65535).astype(np.uint16)
        return rho, dn, sigma_rho


# --------------------------------------------------------------------------------------------
# swell from two bands
# --------------------------------------------------------------------------------------------
def k_mean_direction(kE, kN, w):
    '''Mean direction (deg clockwise from North) of the wavenumbers ``(kE, kN)`` with weights ``w``.'''
    return np.degrees(np.arctan2((w * kE).sum(), (w * kN).sum())) % 360


def cross_spectrum_analysis(a, b, dt, res, kp, wave_to=None, k_range=(0.4, 3.), threshold=0.1):
    r'''Direction of propagation and phase speed of the swell from the cross-spectrum of two images
    acquired ``dt`` seconds apart (image ``b`` after ``a``): the phase of :math:`B A^*` is
    :math:`-\Omega\,dt`, so its sign selects the true direction among :math:`\pm\mathbf{k}` and its value
    gives the phase speed (Kudryavtsev et al., 2017a, eq. 21).

    Returns a dict: ``direction`` (deg, mean over the energetic components propagating along +k),
    ``ambiguity_removed`` (fraction of their energy on the side of ``wave_to``, if given) and
    ``c_ratio`` (phase speed / deep-water phase speed).'''
    w = np.outer(np.hanning(a.shape[0]), np.hanning(a.shape[1]))
    A, B = (np.fft.fft2((x - x.mean()) * w) for x in (a, b))
    kk = 2 * np.pi * np.fft.fftfreq(a.shape[0], res)
    kE, kN = np.meshgrid(kk, kk)
    k = np.hypot(kE, kN)
    P = np.abs(A * B)
    sel = (P > threshold * P.max()) & (k > k_range[0] * kp) & (k < k_range[1] * kp)
    phi = np.angle(B * np.conj(A))
    fwd = sel & (np.sign(phi) == -np.sign(dt))          # components propagating along +k
    c_ratio = (-phi[fwd] / (k[fwd] * dt)) / np.sqrt(G / k[fwd])
    out = dict(direction=k_mean_direction(kE[fwd], kN[fwd], P[fwd]),
               c_ratio=np.average(c_ratio, weights=P[fwd]))
    if wave_to is not None:
        right_side = np.cos(np.arctan2(kE, kN) - np.radians(wave_to)) > 0
        out['ambiguity_removed'] = P[fwd & right_side].sum() / P[fwd].sum()
    return out
