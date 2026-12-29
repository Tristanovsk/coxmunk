# coding=utf-8
r'''
Polarized sunglint reflectance of a wind-roughened sea surface.

The sea surface is modelled as a collection of plane facets whose slopes follow
the statistics of [CoxMunk1954]_. Light from the Sun is specularly reflected
toward the sensor by the facets tilted at the exact orientation linking the two
directions. The Stokes vector of the glint is

.. math::

    \begin{pmatrix} I \\ Q \\ U \\ V \end{pmatrix}_{glint}
    = \frac{\pi \, P(z_{up}, z_{cr}) \, SH}{4 \, \mu_s \, \mu_v \cos^4\theta_n}
      \; \mathbf{L}(\pi - \sigma_2) \, \mathbf{R}_F(\omega) \, \mathbf{L}(-\sigma_1)
      \begin{pmatrix} 1 \\ 0 \\ 0 \\ 0 \end{pmatrix}

where

* :math:`\mu_s = \cos\theta_s` and :math:`\mu_v = \cos\theta_v` are the cosines of
  the solar and viewing zenith angles,
* :math:`P` is the probability density of the facet slopes (see
  :meth:`sunglint.sunglint`),
* :math:`\theta_n` is the tilt of the reflecting facet,
* :math:`\omega` is the angle of incidence on the facet,
* :math:`\mathbf{R}_F` is the Fresnel reflection matrix (see :meth:`sunglint.fresnel`),
* :math:`\mathbf{L}` are rotation matrices from the meridian planes to the
  scattering plane,
* :math:`SH` is the shadowing/hiding factor (see :meth:`sunglint.Lambda`).

The glint is expressed in reflectance units for an unpolarized incident
irradiance, without atmospheric attenuation.

Geometry conventions
--------------------
* The Sun azimuth is 0 in the reference frame.
* The relative azimuth :math:`\phi` is 180° when the Sun and the sensor are in
  opposition (i.e. the sensor looks at the specular point).
* The wind azimuth :math:`\phi_w` is the downwind direction counted from the Sun
  direction counterclockwise.

References
----------
.. [CoxMunk1954] Cox, C. and Munk, W. (1954). Measurement of the roughness of the sea
   surface from photographs of the Sun's glitter. *J. Opt. Soc. Am.*, 44(11), 838-850.
.. [BreonHenriot2006] Bréon, F.-M. and Henriot, N. (2006). Spaceborne observations of
   ocean glint reflectance and modeling of wave slope distributions.
   *J. Geophys. Res.*, 111, C06005.
.. [Munk2009] Munk, W. (2009). An inconvenient sea truth: spread, steepness, and
   skewness of surface slopes. *Annu. Rev. Mar. Sci.*, 1, 377-415.
.. [Harmel2026] Harmel, T. (2026). radcalnet_oc: validation of the TOA simulations
   on Sentinel-2 L1C matchups at AERONET-OC sites, heavy-tailed slope statistics of
   the sunglint (validation report, November 2026).
.. [RossDion2005] Ross, V., Dion, D. and Potvin, G. (2005). Detailed analytical approach
   to the Gaussian surface bidirectional reflectance distribution function
   specular component applied to the sea surface. *J. Opt. Soc. Am. A*, 22(11), 2442-2453.
.. [RossDion2007] Ross, V. and Dion, D. (2007). Sea surface slope statistics derived from
   Sun glint radiance measurements and their apparent dependence on sensor
   elevation. *J. Geophys. Res.*, 112, C09015.
'''
import numpy as np
from scipy import special


def _where(cond, a, b):
    """np.where, with a plain test for numbers (much faster for a single geometry)."""
    if np.ndim(cond) == 0 and np.ndim(a) == 0 and np.ndim(b) == 0:
        return a if cond else b
    return np.where(cond, a, b)


class sunglint:
    r'''
    Sunglint computation for a given Sun/sensor geometry.

    Parameters
    ----------
    sza : float or array_like
        Solar zenith angle :math:`\theta_s` (deg).
    vza : float or array_like
        Viewing zenith angle :math:`\theta_v` (deg).
    azi : float or array_like
        Relative azimuth :math:`\phi` (deg); 180° when Sun and sensor are in
        opposition, the Sun azimuth being 0 in the reference frame.
    m : float, optional
        Refractive index of water (default 1.334).
    tau_atm : float, optional
        Atmospheric optical thickness. Not used yet: transmittances are set to 1.
    tilt : float or array_like, optional
        Slope :math:`\beta` (deg) of the reference plane on which the wave
        facets are distributed (default 0: horizontal sea surface).
    tilt_azi : float or array_like, optional
        Azimuth :math:`\phi_p` (deg) toward which the normal of the reference
        plane leans (the downslope direction), counted from the Sun azimuth with
        the same convention as ``azi`` (``tilt_azi=0``: plane facing the Sun).
    pol_ref : {'global', 'local'}, optional
        Reference plane of the output Stokes vector for a tilted surface: the
        meridian plane containing the vertical (``'global'``, default) or the
        normal of the tilted plane (``'local'``).

    Notes
    -----
    ``sza``, ``vza`` and ``azi`` are always given in the horizontal frame. With
    a tilted plane, they are converted into angles relative to the plane (see
    :meth:`local_geometry`) and all the computations of :meth:`sunglint` are done
    with these local angles, stored in ``sza``, ``vza`` and ``azi`` (rad); the
    horizontal ones are kept in ``sza_h``, ``vza_h`` and ``azi_h``. The glint is
    then a reflectance relative to the irradiance received by the tilted plane;
    multiply by :math:`\cos\theta_s'/\cos\theta_s` to normalize it by the
    irradiance on a horizontal surface. When the Sun or the sensor is below the
    tilted plane (``visible`` is False), the glint is zero.

    The angles can be numpy arrays (with the tilt too): they broadcast together,
    and so do the wind speed and direction given to :meth:`sunglint`, so that a
    whole image is computed in one call. With numbers only, the outputs are
    numbers.

    Examples
    --------
    >>> from coxmunk import sunglint
    >>> I, Q, U, V = sunglint(sza=30, vza=30, azi=180).sunglint(ws=5, stats='bh2006')

    Same geometry over a plane sloping by 10° toward the Sun:

    >>> I, Q, U, V = sunglint(30, 30, 180, tilt=10, tilt_azi=0).sunglint(ws=5, stats='bh2006')
    '''

    def __init__(self, sza, vza, azi, m=1.334, tau_atm=0, tilt=0, tilt_azi=0, pol_ref='global'):
        degrad = np.pi / 180.
        self.m = m
        self.tau_atm = tau_atm
        if pol_ref not in ('global', 'local'):
            raise ValueError(f"pol_ref must be 'global' or 'local', not {pol_ref!r}")
        self.pol_ref = pol_ref

        # all the angles broadcast together (numbers stay numbers: faster for one geometry)
        if all(np.ndim(a) == 0 for a in (sza, vza, azi, tilt, tilt_azi)):
            sza, vza, azi, tilt, tilt_azi = (np.float64(a) for a in (sza, vza, azi, tilt, tilt_azi))
        else:
            sza, vza, azi, tilt, tilt_azi = np.broadcast_arrays(
                *(np.asarray(a, dtype=float) for a in (sza, vza, azi, tilt, tilt_azi)))

        # geometry given in the horizontal (global) frame
        self.sza_h = sza * degrad
        self.vza_h = vza * degrad
        self.azi_h = azi * degrad
        self.tilt = tilt * degrad
        self.tilt_azi = tilt_azi * degrad
        # horizontal reference plane everywhere (the usual case): no change of frame
        self._flat = not np.any(self.tilt)

        # angles relative to the mean (reference) plane of the sea surface
        sza_l, vza_l, azi_l, self.psi = self.local_geometry(
            self.sza_h, self.vza_h, self.azi_h, self.tilt, self.tilt_azi)
        self.sza = sza_l
        self.mu0 = np.cos(self.sza)
        self.sin0 = np.sin(self.sza)
        self.vza = vza_l
        self.azi = azi_l
        # Sun and sensor must both be above the reference plane
        self.visible = (np.asarray(sza_l) < np.pi / 2) & (np.asarray(vza_l) < np.pi / 2)
        if self.visible.ndim == 0:
            self.visible = bool(self.visible)

    @staticmethod
    def _to_plane(x, y, z, tilt, tilt_azi):
        '''Coordinates in the frame of the tilted plane, :math:`\\mathbf{M}^T (x, y, z)` (see
        :meth:`local_geometry`), vectorized: R_z(phi_p) R_y(-beta) R_z(-phi_p).'''
        cp, sp, cb, sb = np.cos(tilt_azi), np.sin(tilt_azi), np.cos(tilt), np.sin(tilt)
        x1, y1 = cp * x + sp * y, -sp * x + cp * y
        x2, z2 = cb * x1 - sb * z, sb * x1 + cb * z
        return cp * x2 - sp * y1, sp * x2 + cp * y1, z2

    def local_wind_azimuth(self, wazi):
        r'''Azimuth (deg, in [0, 360)) in the tilted plane, counted from the local Sun azimuth, of the
        horizontal wind direction ``wazi`` (deg, from the Sun azimuth): what ``wind_ref='global'`` uses.
        Equal to ``wazi`` for a horizontal plane.'''
        return np.degrees(self._local_wind_azimuth(np.radians(wazi))) % 360

    def _local_wind_azimuth(self, wazi):
        '''Azimuth (rad) of a horizontal wind direction `wazi` (rad, from the Sun azimuth) once projected
        in the tilted plane, counted from the local Sun azimuth.'''
        if self._flat:
            return np.broadcast_to(wazi, np.broadcast_shapes(np.shape(self.tilt), np.shape(wazi)))[()]
        wx, wy, wz = self._to_plane(np.cos(wazi), np.sin(wazi), 0. * wazi, self.tilt, self.tilt_azi)
        sx, sy, _ = self._to_plane(np.sin(self.sza_h), 0. * self.sza_h, np.cos(self.sza_h),
                                   self.tilt, self.tilt_azi)
        return _where(self.tilt == 0, wazi, np.arctan2(wy, wx) - np.arctan2(sy, sx))

    @staticmethod
    def local_geometry(sza, vza, azi, tilt, tilt_azi):
        r'''
        Sun and viewing angles relative to a tilted reference plane.

        The directions toward the Sun and toward the sensor are, in the
        horizontal frame (Sun azimuth 0),

        .. math::

            \mathbf{s} = (\sin\theta_s, 0, \cos\theta_s), \qquad
            \mathbf{v} = (\sin\theta_v\cos\phi, \sin\theta_v\sin\phi, \cos\theta_v)

        The reference plane has the slope :math:`\beta` and its normal points
        toward the azimuth :math:`\phi_p` (the downslope direction, counted from
        the Sun azimuth with the same convention as :math:`\phi`):

        .. math::

            \mathbf{n}_p = (\sin\beta\cos\phi_p, \sin\beta\sin\phi_p, \cos\beta)

        The local frame is obtained by rotating the horizontal frame by
        :math:`\beta` around the horizontal axis perpendicular to
        :math:`\phi_p`, :math:`\mathbf{M} = R_z(\phi_p) R_y(\beta) R_z(-\phi_p)`,
        and the local coordinates are :math:`\mathbf{M}^T\mathbf{s}` and
        :math:`\mathbf{M}^T\mathbf{v}`. The local zenith angles are
        :math:`\cos\theta_s' = \mathbf{s}\cdot\mathbf{n}_p` and
        :math:`\cos\theta_v' = \mathbf{v}\cdot\mathbf{n}_p`, and the local
        relative azimuth is :math:`\phi' = \phi_v' - \phi_s'`.

        The angle :math:`\psi` rotates the Stokes vector from the local
        meridian plane of the viewing direction (containing :math:`\mathbf{n}_p`
        and :math:`\mathbf{v}`) to the horizontal one (containing the vertical
        and :math:`\mathbf{v}`), this plane being the reference of the Stokes
        vector returned by :meth:`sunglint`.

        Parameters
        ----------
        sza, vza, azi : float
            Solar zenith, viewing zenith and relative azimuth angles in the
            horizontal frame (rad).
        tilt : float
            Slope :math:`\beta` of the reference plane (rad).
        tilt_azi : float
            Azimuth :math:`\phi_p` of the plane normal (rad).

        Returns
        -------
        tuple
            ``(sza', vza', azi', psi)`` in rad; ``azi'`` is in :math:`[0, 2\pi)`.
        '''
        if not np.any(tilt):  # horizontal plane everywhere (scalar or array of zeros): nothing to do
            shape = np.broadcast_shapes(np.shape(sza), np.shape(vza), np.shape(azi), np.shape(tilt),
                                        np.shape(tilt_azi))
            if shape == ():
                return sza, vza, azi, 0.
            return tuple(np.broadcast_to(np.asarray(a, dtype=float), shape) for a in (sza, vza, azi)) + (
                np.zeros(shape),)
        sza, vza, azi, tilt, tilt_azi = np.broadcast_arrays(
            *(np.asarray(a, dtype=float) for a in (sza, vza, azi, tilt, tilt_azi)))
        flat = tilt == 0

        v = np.stack([np.sin(vza) * np.cos(azi), np.sin(vza) * np.sin(azi), np.cos(vza)])
        s_l = sunglint._to_plane(np.sin(sza), 0. * sza, np.cos(sza), tilt, tilt_azi)
        v_l = sunglint._to_plane(*v, tilt, tilt_azi)
        # arctan2 rather than arccos: accurate near the zenith of the plane
        sza_l = np.arctan2(np.hypot(s_l[0], s_l[1]), s_l[2])
        vza_l = np.arctan2(np.hypot(v_l[0], v_l[1]), v_l[2])
        azi_l = (np.arctan2(v_l[1], v_l[0]) - np.arctan2(s_l[1], s_l[0])) % (2 * np.pi)

        # rotation between the local and horizontal meridian planes of the viewing direction,
        # the plane to which the Stokes vector of sunglint() is referenced
        normal = np.stack([np.sin(tilt) * np.cos(tilt_azi), np.sin(tilt) * np.sin(tilt_azi), np.cos(tilt)])
        zenith = np.stack([0. * sza, 0. * sza, 1. + 0. * sza])

        def meridian(z):
            t = z - (z * v).sum(0) * v
            norm = np.sqrt((t * t).sum(0))
            return t / np.where(norm > 1e-12, norm, 1.), norm > 1e-12

        t_h, ok_h = meridian(zenith)
        t_l, ok_l = meridian(normal)
        psi = np.arctan2((np.cross(t_l, t_h, axis=0) * -v).sum(0), (t_l * t_h).sum(0))
        psi = np.where(ok_h & ok_l, psi, 0.)

        # a horizontal plane keeps the input angles unchanged
        return (np.where(flat, sza, sza_l)[()], np.where(flat, vza, vza_l)[()],
                np.where(flat, azi, azi_l)[()], np.where(flat, 0., psi)[()])

    def sunglint(self, ws, wazi=0, stats='cm_dir', shadow=True, slope=False, nu=7., f_tail=0.05,
                 sigma2_tail=0.12, sigma2_coef=(3e-3, 512e-5), wind_ref='local', preset=None):
        r'''
        Compute the Stokes vector of the sunglint for a given wind.

        **Facet orientation.** The scattering angle :math:`\Theta` (see
        :meth:`scat_angle`) gives the angle of incidence on the reflecting facet
        and its tilt :math:`\theta_n`:

        .. math::

            \omega = \frac{\pi - \Theta}{2}, \qquad
            \cos\theta_n = \frac{\mu_s + \mu_v}{2\cos\omega}

        The facet slopes in the Sun frame are

        .. math::

            z_x = -\frac{\sin\theta_v \cos\phi + \sin\theta_s}{\mu_s + \mu_v}, \qquad
            z_y = -\frac{\sin\theta_v \sin\phi}{\mu_s + \mu_v}

        and are rotated into the wind frame (upwind/crosswind) with the wind
        azimuth :math:`\phi_w`:

        .. math::

            z_{up} = \cos\phi_w \, z_x + \sin\phi_w \, z_y, \qquad
            z_{cr} = -\sin\phi_w \, z_x + \cos\phi_w \, z_y

        **Isotropic statistics** (``stats='cm_iso'``, [CoxMunk1954]_), with the
        wind speed :math:`U` in m/s:

        .. math::

            \sigma^2 = 0.003 + 5.12\times10^{-3}\,U, \qquad
            P = \frac{1}{\pi\sigma^2} \exp\left(-\frac{\tan^2\theta_n}{\sigma^2}\right)

        The coefficients of :math:`\sigma^2 = s_0 + s_1 U` can be changed with
        ``sigma2_coef = (s0, s1)``.

        **Heavy-tailed isotropic statistics** (``stats='cm_iso_t'`` or
        ``'cm_iso_mix'``), fitted on Sentinel-2 matchups at AERONET-OC platforms
        in the radcalnet_oc package [Harmel2026]_. With
        :math:`t^2 = \tan^2\theta_n` and the same :math:`\sigma^2` as
        ``cm_iso``:

        * ``cm_iso_t``: 2-D Student t with :math:`\nu` degrees of freedom and
          the same mean square slope,

          .. math::

              P = \frac{1}{2\pi s^2}\left(1 + \frac{t^2}{\nu s^2}\right)^{-(\nu+2)/2},
              \qquad s^2 = \sigma^2\,\frac{\nu - 2}{2\nu}

        * ``cm_iso_mix``: the Gaussian plus a fraction :math:`f` of wide slopes
          of mean square slope :math:`\sigma_t^2`,

          .. math::

              P = \frac{1 - f}{\pi\sigma^2} e^{-t^2/\sigma^2}
                + \frac{f}{\pi\sigma_t^2} e^{-t^2/\sigma_t^2}

        Both reduce to ``cm_iso`` for :math:`\nu \to \infty` and :math:`f = 0`.
        The shadowing uses the mean square slope of the distribution
        (:math:`(1-f)\sigma^2 + f\sigma_t^2` for the mixture).

        **Anisotropic statistics** (``stats='cm_dir'`` or ``'bh2006'``). The
        Gram-Charlier expansion is written with the convention of [Munk2009]_,
        with :math:`\xi = z_{up}/\sigma_{up}` and :math:`\eta = z_{cr}/\sigma_{cr}`:

        .. math::

            P(\xi, \eta) = \frac{e^{-(\xi^2 + \eta^2)/2}}{2\pi\,\sigma_{up}\,\sigma_{cr}}
            \Big[ 1
            + \tfrac{c_{12}}{2}\,\xi\,(1 - \eta^2)
            + \tfrac{c_{30}}{6}\,\xi\,(3 - \xi^2)
            + \tfrac{c_{04}}{24}\,(3 - 6\xi^2 + \xi^4)
            + \tfrac{c_{22}}{4}\,(1 - \xi^2)(1 - \eta^2)
            + \tfrac{c_{40}}{24}\,(3 - 6\eta^2 + \eta^4)
            \Big]

        where :math:`c_{12} = -c_{21}` and :math:`c_{30} = -c_{03}`, with the
        coefficients given in the convention of [CoxMunk1954]_ and
        [BreonHenriot2006]_, whose first index counts the powers of the
        crosswind slope: the crosswind peakedness :math:`c_{40}` multiplies the
        polynomial in :math:`\eta`, the upwind peakedness :math:`c_{04}` the
        polynomial in :math:`\xi` ([Munk2009]_, Eq. 9):

        .. list-table::
           :header-rows: 1

           * - Parameter
             - ``cm_dir`` [CoxMunk1954]_
             - ``bh2006`` [BreonHenriot2006]_
           * - :math:`\sigma_{cr}^2`
             - :math:`0.003 + 1.92\times10^{-3}\,U`
             - :math:`0.003 + 1.85\times10^{-3}\,U`
           * - :math:`\sigma_{up}^2`
             - :math:`3.16\times10^{-3}\,U`
             - :math:`0.001 + 3.16\times10^{-3}\,U`
           * - :math:`c_{21}`
             - :math:`0.01 - 8.6\times10^{-3}\,U`
             - :math:`-9\times10^{-4}\,U^2`
           * - :math:`c_{03}`
             - :math:`0.04 - 0.033\,U`
             - :math:`-0.45 / (1 + e^{7 - U})`
           * - :math:`c_{40}`
             - 0.40
             - 0.30
           * - :math:`c_{22}`
             - 0.12
             - 0.12
           * - :math:`c_{04}`
             - 0.23
             - 0.40

        **Polarization.** The Fresnel matrix :math:`\mathbf{R}_F(\omega)` (see
        :meth:`fresnel`) is rotated from the meridian planes into the scattering
        plane, :math:`\mathbf{R} = \mathbf{L}(\pi - \sigma_2)\,\mathbf{R}_F\,\mathbf{L}(-\sigma_1)`,
        with

        .. math::

            \mathbf{L}(\chi) =
            \begin{pmatrix}
            1 & 0 & 0 & 0 \\
            0 & \cos 2\chi & \sin 2\chi & 0 \\
            0 & -\sin 2\chi & \cos 2\chi & 0 \\
            0 & 0 & 0 & 1
            \end{pmatrix},
            \qquad
            \cos\sigma_1 = \frac{-\mu_v - \mu_s\cos\Theta}{\sin\theta_s \sin\Theta},
            \qquad
            \cos\sigma_2 = \frac{\mu_s + \mu_v\cos\Theta}{\sin\theta_v \sin\Theta}

        :math:`\sigma_1` is the angle at the Sun direction and :math:`\sigma_2`
        the angle at the viewing direction, so that the reflected Stokes vector
        is referenced to the meridian plane of the sensor.

        The signs of :math:`\sigma_1` and :math:`\sigma_2` are reversed when
        :math:`\sin\phi > 0`. No rotation is applied when :math:`\theta_v`,
        :math:`\theta_s` or :math:`\Theta` is zero.

        **Glint.** The Stokes vector is the first column of :math:`\mathbf{R}`
        multiplied by the weighted slope density:

        .. math::

            \begin{pmatrix} I \\ Q \\ U \\ V \end{pmatrix}
            = \mathbf{R}_{\cdot,1} \;
              \frac{\pi\,P\,SH}{4\,\mu_s\,\mu_v\cos^4\theta_n}

        where :math:`SH = 1` if ``shadow`` is False or :math:`\theta_v = 0`;
        otherwise it is computed from :meth:`Lambda`:

        .. math::

            SH = \frac{1}{1 + \Lambda(\theta_s, -\phi_w) + \Lambda(\theta_v, \phi - \phi_w)}

        where the second argument is the azimuth of the Sun or viewing direction
        relative to the upwind axis.

        Parameters
        ----------
        ws : float or array_like
            Wind speed :math:`U` (m/s).
        wazi : float or array_like, optional
            Downwind direction :math:`\phi_w` (deg) counted counterclockwise from
            the Sun direction (e.g., ``wazi=0`` means the wind blows toward the Sun).
            For a tilted plane, see ``wind_ref``.
        stats : {'cm_iso', 'cm_dir', 'bh2006', 'cm_iso_t', 'cm_iso_mix'} or object, optional
            Wave slope statistics, a name or an object of :mod:`coxmunk.slopes`
            (e.g. ``slopes.Compound(0.2)``, ``slopes.LognormalMosaic(1.3)``, or any
            object with ``pdf(z_up, z_cr, ws)`` and ``variances(ws)``). The names are:

            * ``'cm_iso'``: isotropic Cox-Munk statistics [CoxMunk1954]_,
            * ``'cm_dir'``: directional Cox-Munk statistics [CoxMunk1954]_,
            * ``'bh2006'``: reassessment of [BreonHenriot2006]_,
            * ``'cm_iso_t'``: isotropic Student t with the Cox-Munk mean square
              slope (heavy tail),
            * ``'cm_iso_mix'``: isotropic Cox-Munk Gaussian plus a fraction
              ``f_tail`` of wide slopes (heavy tail).
        shadow : bool, optional
            If True, apply the shadowing/hiding correction of
            [RossDion2005]_ and [RossDion2007]_. With ``'cm_iso'``, the upwind
            and crosswind variances are both set to :math:`\sigma^2/2`.
        slope : bool or str, optional
            Selects the output (see Returns).
        nu : float, optional
            Degrees of freedom of ``'cm_iso_t'`` (> 2).
        f_tail : float, optional
            Fraction of wide slopes of ``'cm_iso_mix'``.
        sigma2_tail : float, optional
            Total mean square slope of the wide component of ``'cm_iso_mix'``.
        sigma2_coef : tuple of float, optional
            ``(s0, s1)`` of the mean square slope :math:`\sigma^2 = s_0 + s_1 U`
            of the isotropic statistics (``'cm_iso'``, ``'cm_iso_t'``, core of
            ``'cm_iso_mix'``); Cox-Munk (0.003, 0.00512) by default.
            (0.003, 0.0035), with ``f_tail=0.10`` and ``sigma2_tail=0.08``, fits
            the Sentinel-2 matchups of [Harmel2026]_ with the wind of the
            platform.

        wind_ref : {'local', 'global'}, optional
            Frame of ``wazi`` for a tilted plane. ``'local'`` (default): ``wazi``
            is counted in the plane from the local Sun azimuth (see
            :meth:`local_geometry`). ``'global'``: ``wazi`` is the horizontal wind
            direction, counted from the Sun azimuth; it is projected into the plane
            and counted from the local Sun azimuth there. Both are the same for a
            horizontal surface.

        preset : str, optional
            Named set of statistics and parameters of :data:`coxmunk.slopes.PRESETS`, which replaces
            ``stats``, ``nu``, ``f_tail``, ``sigma2_tail`` and ``sigma2_coef``; e.g.
            ``preset='s2_aeronet_2026'``, the heavy-tailed mixture fitted on Sentinel-2 matchups.

        All the arguments that are numbers (``ws``, ``wazi`` and the angles given
        to the class) can be arrays: they broadcast together, and each output is
        then an array of the broadcast shape.

        Returns
        -------
        list
            * ``slope=False`` (default): ``[I, Q, U, V]``, the glint Stokes
              vector in reflectance units.
            * ``slope=True``: ``[z_up, z_cr, R_11, P]``, the upwind and crosswind
              slopes, the first Fresnel term and the slope probability density.
            * ``slope='check'``: ``[R_11, R_21, R_31, R_41, P, cos(theta_n), SH]``,
              the first column of the rotated Fresnel matrix, the slope
              probability density, the facet tilt cosine and the shadowing factor.
        '''
        stats, nu, f_tail, sigma2_tail, sigma2_coef = self._resolve_stats(
            stats, nu, f_tail, sigma2_tail, sigma2_coef, preset, wind_ref)

        ws = np.asarray(ws, dtype=float)
        wazi = np.asarray(wazi, dtype=float) * np.pi / 180.
        if wind_ref == 'global':
            wazi = self._local_wind_azimuth(wazi)

        sza = self.sza
        vza = self.vza
        azi = self.azi
        scalar = np.ndim(sza) == 0 and ws.ndim == 0 and np.ndim(wazi) == 0

        with np.errstate(all='ignore'):  # NaN/inf in the hidden geometries are masked below
            muv = np.cos(vza)
            sinv = np.sin(vza)
            mu0 = self.mu0
            sin0 = self.sin0
            muazi = np.cos(azi)
            sinazi = np.sin(azi)
            scat = self.scat_angle()
            omega = (np.pi - scat) / 2
            thetaN = np.arccos(np.clip((mu0 + muv) / (2. * np.cos(omega)), -1, 1))

            rl, rr = self._fresnel_amplitudes(omega)
            R11 = 0.5 * (rl ** 2 + rr ** 2)
            R21 = 0.5 * (rl ** 2 - rr ** 2)

            zx = -1 * (sinv * muazi + sin0) / (mu0 + muv)
            zy = -1 * (sinv * sinazi) / (mu0 + muv)
            Pdist_, s_up2, s_cr2, z_up, z_cr = self._slope_pdf(
                ws, wazi, zx, zy, np.tan(thetaN) ** 2, stats, nu, f_tail, sigma2_tail, sigma2_coef)

            # ---------------------------------------------------------------------*
            #                    Rotation in the reference plane
            # ---------------------------------------------------------------------*
            # For an unpolarized Sun only the first column of L2 Rf L1 is needed; L1 (incident
            # side) leaves it unchanged, L2 rotates it by 2 (pi - sigma2), sigma2 being the angle
            # at the viewing direction between the meridian and the scattering planes.
            R21, R31 = self._meridian_rotation(R21, muv, sinv, scat)
            R41 = 0. * R11

            SH = self._shadowing(s_up2, s_cr2, wazi) if shadow else 1.

            # ---------------------------------------------------------------------*
            #        Sun glint Stokes component (in reflectance unit) at TOA
            # ---------------------------------------------------------------------*
            Pdist = SH * (np.pi * Pdist_) / (4. * mu0 * muv * np.cos(thetaN) ** 4)

            Td = 1.
            Tu = 1.
            Pdist = Td * Tu * Pdist
            Iglint = R11 * Pdist
            Qglint = R21 * Pdist
            Uglint = R31 * Pdist
            Vglint = R41 * Pdist

            Qglint, Uglint = self._to_global(Qglint, Uglint)

        if slope == "check":
            out, hidden = [R11, R21, R31, R41, Pdist_, np.cos(thetaN), SH], np.nan
        elif slope:
            out, hidden = [z_up, z_cr, R11, Pdist_], np.nan
        else:
            out, hidden = [Iglint, Qglint, Uglint, Vglint], 0.
        return self._mask(out, hidden, scalar)

    def _meridian_rotation(self, R21, muv, sinv, scat):
        '''Second and third Fresnel terms (R_21, R_31) of the first column of L(pi - sigma_2) R_F L(-sigma_1).'''
        rotate = (sinv != 0) & (self.sin0 != 0) & (scat != 0)
        cos_sigma2 = np.clip((self.mu0 + muv * np.cos(scat)) / (sinv * np.sin(scat)), -1, 1)
        sigma2_v = np.arccos(cos_sigma2)
        sigma2_v = _where(np.sin(self.azi) > 0, -sigma2_v, sigma2_v)
        R21_rot = np.cos(2 * (np.pi - sigma2_v)) * R21
        R31_rot = -np.sin(2. * (np.pi - sigma2_v)) * R21
        return _where(rotate, R21_rot, R21), _where(rotate, R31_rot, 0. * R21)

    def _to_global(self, Q, U):
        '''Q and U from the local to the horizontal meridian plane when ``pol_ref='global'`` (psi = 0 on a flat
        sea: unchanged).'''
        if self.pol_ref == 'global' and not self._flat:
            psi = self.psi
            c2, s2 = np.cos(2 * psi), np.sin(2 * psi)
            Q_g, U_g = c2 * Q + s2 * U, -s2 * Q + c2 * U
            Q, U = _where(psi != 0, Q_g, Q), _where(psi != 0, U_g, U)
        return Q, U

    def intensity(self, ws, wazi=0, stats='cm_dir', shadow=True, nu=7., f_tail=0.05, sigma2_tail=0.12,
                  sigma2_coef=(3e-3, 512e-5), wind_ref='local', preset=None):
        r'''
        Intensity of the sunglint: the first Stokes component of :meth:`sunglint`, with the same arguments
        (but ``slope``), faster.

        The terms that depend only on the geometry and on the refractive index (Fresnel reflectance, facet
        tilt and slopes) are computed at the first call and kept for the next ones, and the polarization
        (rotation of Q and U) is skipped: for many winds or slope statistics over the same geometry
        (e.g. :func:`coxmunk.uncertainty.glint_uncertainty`), each call costs about a quarter of
        :meth:`sunglint`. The values equal ``sunglint(...)[0]`` to rounding (1e-15 relative). The kept
        terms take 32 bytes per geometry; they are recomputed if ``m`` or the local angles are replaced.

        Returns
        -------
        float or numpy.ndarray
            :math:`I`, the glint reflectance, 0 where the Sun or the sensor is below the reference plane.
        '''
        return self._kept_glint(ws, wazi, stats, shadow, nu, f_tail, sigma2_tail, sigma2_coef, wind_ref, preset)[0]

    def _kept_glint(self, ws, wazi=0, stats='cm_dir', shadow=True, nu=7., f_tail=0.05, sigma2_tail=0.12,
                    sigma2_coef=(3e-3, 512e-5), wind_ref='local', preset=None, polarized=False):
        ''':meth:`intensity`, and with ``polarized`` ``[I, Q, U]`` (:meth:`sunglint` to rounding), from the
        kept geometry terms: Q and U are I times the ratios Q/I and U/I of the geometry, kept too (16 more
        bytes per geometry). Used by the wind retrieval (:func:`coxmunk.wind.retrieve_wind_speed`).'''
        stats, nu, f_tail, sigma2_tail, sigma2_coef = self._resolve_stats(
            stats, nu, f_tail, sigma2_tail, sigma2_coef, preset, wind_ref)
        ws = np.asarray(ws, dtype=float)
        wazi = np.asarray(wazi, dtype=float) * np.pi / 180.
        if wind_ref == 'global':
            wazi = self._local_wind_azimuth(wazi)
        scalar = np.ndim(self.sza) == 0 and ws.ndim == 0 and np.ndim(wazi) == 0

        zx, zy, tan2, fresnel_geom = self._intensity_terms()
        with np.errstate(all='ignore'):  # NaN/inf in the hidden geometries are masked below
            Pdist_, s_up2, s_cr2, _, _ = self._slope_pdf(
                ws, wazi, zx, zy, tan2, stats, nu, f_tail, sigma2_tail, sigma2_coef)
            SH = self._shadowing(s_up2, s_cr2, wazi) if shadow else 1.
            I = SH * Pdist_ * fresnel_geom
            if polarized:
                q, u = self._polarization_terms()
                return self._mask([I, I * q, I * u], 0., scalar)
        return self._mask([I], 0., scalar)

    def _kept(self, name):
        '''Terms ``name`` kept by :meth:`_intensity_terms` or :meth:`_polarization_terms`, if they still belong
        to the current refractive index, angles and polarization frame.'''
        key = (self.m, self.sza, self.vza, self.azi, self.pol_ref)
        cache = getattr(self, name, None)
        if cache is not None and all(a is b for a, b in zip(cache[0], key)):
            return key, cache[1]
        return key, None

    def _polarization_terms(self):
        '''Ratios Q/I and U/I of the glint, which depend only on the geometry (Fresnel matrix, rotation into the
        meridian plane, and into the horizontal frame with ``pol_ref='global'``).'''
        key, terms = self._kept('_pterms')
        if terms is not None:
            return terms
        with np.errstate(all='ignore'):
            muv = np.cos(self.vza)
            sinv = np.sin(self.vza)
            scat = self.scat_angle()
            rl, rr = self._fresnel_amplitudes((np.pi - scat) / 2)
            R11 = 0.5 * (rl ** 2 + rr ** 2)
            R21, R31 = self._meridian_rotation(0.5 * (rl ** 2 - rr ** 2), muv, sinv, scat)
            terms = self._to_global(R21 / R11, R31 / R11)
        self._pterms = (key, terms)
        return terms

    def _intensity_terms(self):
        '''Geometry terms of :meth:`intensity`: slopes z_x, z_y, tan^2(theta_n) and
        R_11 pi / (4 mu_s mu_v cos^4 theta_n), kept with the objects they come from.'''
        key, terms = self._kept('_iterms')
        if terms is not None:
            return terms
        with np.errstate(all='ignore'):
            muv = np.cos(self.vza)
            sinv = np.sin(self.vza)
            mu0, sin0 = self.mu0, self.sin0
            omega = (np.pi - self.scat_angle()) / 2
            thetaN = np.arccos(np.clip((mu0 + muv) / (2. * np.cos(omega)), -1, 1))
            rl, rr = self._fresnel_amplitudes(omega)
            R11 = 0.5 * (rl ** 2 + rr ** 2)
            zx = -1 * (sinv * np.cos(self.azi) + sin0) / (mu0 + muv)
            zy = -1 * (sinv * np.sin(self.azi)) / (mu0 + muv)
            terms = (zx, zy, np.tan(thetaN) ** 2, R11 * np.pi / (4. * mu0 * muv * np.cos(thetaN) ** 4))
        self._iterms = (key, terms)
        return terms

    @staticmethod
    def _resolve_stats(stats, nu, f_tail, sigma2_tail, sigma2_coef, preset, wind_ref):
        '''Statistics and parameters of :meth:`sunglint` after the preset, checked.'''
        if preset is not None:
            from .slopes import PRESETS
            if preset not in PRESETS:
                raise ValueError(f'unknown preset {preset!r}, available: {sorted(PRESETS)}')
            p = PRESETS[preset]
            stats = p['stats']
            nu, f_tail = p.get('nu', nu), p.get('f_tail', f_tail)
            sigma2_tail, sigma2_coef = p.get('sigma2_tail', sigma2_tail), p.get('sigma2_coef', sigma2_coef)
        custom = not isinstance(stats, str)
        if custom and not (hasattr(stats, 'pdf') and hasattr(stats, 'variances')):
            raise ValueError('stats must be a name or a slope statistics object with pdf() and variances() '
                             '(see coxmunk.slopes)')
        if not custom and stats not in ('cm_iso', 'cm_iso_t', 'cm_iso_mix', 'cm_dir', 'bh2006'):
            raise ValueError(f'unknown slope statistics {stats!r}')
        if wind_ref not in ('local', 'global'):
            raise ValueError(f"wind_ref must be 'local' or 'global', not {wind_ref!r}")
        return stats, nu, f_tail, sigma2_tail, sigma2_coef

    @staticmethod
    def _slope_pdf(ws, wazi, zx, zy, tan2, stats, nu, f_tail, sigma2_tail, sigma2_coef):
        '''Slope probability density of :meth:`sunglint` at the slopes (zx, zy) of the Sun frame, with
        tan2 = tan^2(theta_n): returns the density, the upwind and crosswind variances for the shadowing,
        and the slopes in the wind frame.'''
        custom = not isinstance(stats, str)
        if custom:  # statistics object (coxmunk.slopes): variances for the shadowing
            s_up2, s_cr2 = stats.variances(ws)
        elif stats in ('cm_iso', 'cm_iso_t', 'cm_iso_mix'):  # isotropic statistics
            sigma2 = sigma2_coef[0] + sigma2_coef[1] * ws
            # mean square slope of the distribution, for the shadowing
            sigma2_sh = (1 - f_tail) * sigma2 + f_tail * sigma2_tail if stats == 'cm_iso_mix' else sigma2
            s_cr2 = sigma2_sh / 2
            s_up2 = sigma2_sh / 2
        elif stats == 'cm_dir':  # historical values from directional COX MUNK
            s_cr2 = 0.003 + 1.92e-3 * ws
            s_up2 = 3.16e-3 * ws
            c21 = 0.01 - 8.6e-3 * ws
            c03 = 0.04 - 33.e-3 * ws
            c40, c22, c04 = 0.40, 0.12, 0.23
        else:  # 'bh2006', from Breon Henriot 2006 JGR
            s_cr2 = 3e-3 + 1.85e-3 * ws
            s_up2 = 1e-3 + 3.16e-3 * ws
            c21 = -9e-4 * ws ** 2
            c03 = -0.45 / (1 + np.exp(7. - ws))
            c40, c22, c04 = 0.30, 0.12, 0.4

        if custom:
            z_up = np.cos(wazi) * zx + np.sin(wazi) * zy
            z_cr = -np.sin(wazi) * zx + np.cos(wazi) * zy
            Pdist_ = stats.pdf(z_up, z_cr, ws)
        elif stats == 'cm_iso':
            Pdist_ = 1. / (np.pi * sigma2) * np.exp(- tan2 / sigma2)
            z_up, z_cr = zx, zy
        elif stats == 'cm_iso_t':
            # 2-D Student t, scale s2 per axis, variance s2 nu / (nu - 2) = sigma2 / 2 per axis
            s2 = sigma2 * (nu - 2) / (2 * nu)
            Pdist_ = 1. / (2 * np.pi * s2) * (1 + tan2 / (nu * s2)) ** (-(nu + 2) / 2)
            z_up, z_cr = zx, zy
        elif stats == 'cm_iso_mix':
            # Gaussian core plus a fraction f_tail of wide slopes (steep facets)
            Pdist_ = ((1 - f_tail) / (np.pi * sigma2) * np.exp(-tan2 / sigma2) +
                      f_tail / (np.pi * sigma2_tail) * np.exp(-tan2 / sigma2_tail))
            z_up, z_cr = zx, zy
        else:
            # rotation of the slopes into the wind frame (upwind, crosswind)
            z_up = np.cos(wazi) * zx + np.sin(wazi) * zy
            z_cr = -np.sin(wazi) * zx + np.cos(wazi) * zy
            # Gram-Charlier expansion, convention of Munk (2009), his Eq. 2: xi = z_up / s_up, slope along the
            # downwind direction (Munk's x), eta crosswind; the coefficients
            # are in the convention of Cox and Munk and Breon and Henriot (first index: crosswind), hence
            # c12 = -c21, c30 = -c03 and the upwind peakedness c04 on xi, the crosswind c40 on eta (Munk 2009,
            # Eq. 9: c40 = 0.4, c04 = 0.3 for BH)
            s_cr, s_up = np.sqrt(s_cr2), np.sqrt(s_up2)
            eta = z_cr / s_cr
            xi = z_up / s_up
            c12 = -c21
            c30 = -c03
            Pdist_ = np.exp(-(xi ** 2 + eta ** 2) / 2) / (2. * np.pi * s_cr * s_up) * \
                     (1. +
                      c12 * xi * (1 - eta ** 2) / 2 +
                      c30 * xi * (3 - xi ** 2) / 6. +
                      c04 * (3 - 6 * xi ** 2 + xi ** 4) / 24. +
                      c22 * (1 - xi ** 2) * (1 - eta ** 2) / 4. +
                      c40 * (3 - 6. * eta ** 2 + eta ** 4) / 24.)
        return Pdist_, s_up2, s_cr2, z_up, z_cr

    def _shadowing(self, s_up2, s_cr2, wazi):
        '''Shadowing factor SH of :meth:`sunglint`.'''
        # azimuths of the Sun (0) and viewing (azi) directions relative to the upwind axis,
        # consistent with the rotation used for z_up and z_cr
        Ls = self.Lambda(s_up2, s_cr2, np.cos(wazi) ** 2, self.sza)
        Lr = self.Lambda(s_up2, s_cr2, np.cos(self.azi - wazi) ** 2, self.vza)
        return _where(self.vza != 0, 1 / (1 + Ls + Lr), 1.)

    def _mask(self, out, hidden, scalar):
        '''Outputs set to ``hidden`` where the Sun or the sensor is below the reference plane.'''
        visible = self.visible
        if scalar:
            return [np.float64(x) if visible else hidden for x in out]
        shape = np.broadcast_shapes(*(np.shape(x) for x in out + [visible]))
        return [np.where(visible, np.broadcast_to(x, shape), hidden) for x in out]

    def atmo_trans(self, tau, sza, Iglint):
        r'''
        Attenuate the glint by the direct transmittance along the solar path.

        .. math::

            I' = I \, \exp\left(-\frac{\tau}{\cos\theta_s}\right)

        Parameters
        ----------
        tau : float
            Atmospheric optical thickness :math:`\tau`.
        sza : float
            Solar zenith angle :math:`\theta_s` (rad).
        Iglint : float
            Glint reflectance :math:`I`.

        Returns
        -------
        float
            Attenuated glint reflectance :math:`I'`.
        '''
        # ---------------------------------------------------------------------*
        #                           Direct Transmittance
        # ---------------------------------------------------------------------*
        sza
        Td = np.exp(-1 * tau / np.cos(sza))
        # Tup = np.exp(-1 * (self.tau_atm) / np.cos(self.vza))

        return Iglint * Td

    def _fresnel_amplitudes(self, angle):
        '''Amplitude reflection coefficients (r_l, r_r) of :meth:`fresnel`, vectorized.'''
        m = self.m
        racine = np.sqrt(m ** 2 - (np.sin(angle)) ** 2)
        rl = (racine - m ** 2 * np.cos(angle)) / (racine + m ** 2 * np.cos(angle))
        rr = (np.cos(angle) - racine) / (np.cos(angle) + racine)
        return rl, rr

    def fresnel(self, angle):
        r'''
        Fresnel reflection matrix of the air-water interface for illumination
        from above.

        With the refractive index :math:`m` and the angle of incidence
        :math:`\omega`, the amplitude reflection coefficients parallel
        (:math:`r_l`) and perpendicular (:math:`r_r`) to the plane of incidence are

        .. math::

            r_l = \frac{\sqrt{m^2 - \sin^2\omega} - m^2\cos\omega}
                       {\sqrt{m^2 - \sin^2\omega} + m^2\cos\omega},
            \qquad
            r_r = \frac{\cos\omega - \sqrt{m^2 - \sin^2\omega}}
                       {\cos\omega + \sqrt{m^2 - \sin^2\omega}}

        and the Mueller reflection matrix is

        .. math::

            \mathbf{R}_F = \frac{1}{2}
            \begin{pmatrix}
            r_l^2 + r_r^2 & r_l^2 - r_r^2 & 0 & 0 \\
            r_l^2 - r_r^2 & r_l^2 + r_r^2 & 0 & 0 \\
            0 & 0 & 2 r_l r_r & 0 \\
            0 & 0 & 0 & 2 r_l r_r
            \end{pmatrix}

        Parameters
        ----------
        angle : float
            Angle of incidence :math:`\omega` on the wave facet (rad).

        Returns
        -------
        numpy.ndarray
            4x4 Fresnel reflection matrix :math:`\mathbf{R}_F`, of shape
            ``(4, 4) + numpy.shape(angle)`` for an array of angles.
        '''
        rl, rr = self._fresnel_amplitudes(angle)

        #  Rf_pol = reflexion matrix for illumination from above, shape (4, 4) + shape of angle
        Rf_pol = np.zeros((4, 4) + np.shape(rl))
        Rf_pol[0, 0] = rl ** 2 + rr ** 2
        Rf_pol[1, 1] = Rf_pol[0, 0]
        Rf_pol[0, 1] = rl ** 2 - rr ** 2
        Rf_pol[1, 0] = Rf_pol[0, 1]
        Rf_pol[2, 2] = 2 * rl * rr
        Rf_pol[3, 3] = 2 * rl * rr

        Rf_pol = 0.5 * Rf_pol

        return Rf_pol

    def scat_angle(self):
        r'''
        Scattering angle between the incident and the reflected directions.

        .. math::

            \cos\Theta = -\cos\theta_s\cos\theta_v - \sin\theta_s\sin\theta_v\cos\phi

        where :math:`\phi` is the relative azimuth (180° when Sun and sensor are
        in opposition).

        Returns
        -------
        float
            Scattering angle :math:`\Theta` (rad).
        '''
        sza = self.sza
        vza = self.vza
        azi = self.azi
        ang = -np.cos(sza) * np.cos(vza) - np.sin(sza) * np.sin(vza) * np.cos(azi)
        # ang = np.cos(np.pi - sza) * np.cos(vza) - np.sin(np.pi - sza) * np.sin(vza) * np.cos(azi)
        ang = np.arccos(ang)

        return ang

    def nu(self, sigx2, sigy2, cosphi2, theta):
        r'''
        Shadowing parameter :math:`\nu` ([RossDion2005]_; Eq. 15 of [RossDion2007]_).

        .. math::

            \nu = \frac{1}{\sqrt{2}\,\sigma\tan\theta}, \qquad
            \sigma^2 = \sigma_x^2\cos^2\phi + \sigma_y^2\,(1 - \cos^2\phi)

        Parameters
        ----------
        sigx2 : float
            Upwind slope variance :math:`\sigma_x^2`.
        sigy2 : float
            Crosswind slope variance :math:`\sigma_y^2`.
        cosphi2 : float
            :math:`\cos^2\phi`, the squared cosine of the azimuth of the
            direction relative to the upwind axis.
        theta : float
            Zenith angle :math:`\theta` (rad).

        Returns
        -------
        float
            :math:`\nu`
        '''

        sig = np.sqrt(sigx2 * cosphi2 + sigy2 * (1 - cosphi2))

        return 1 / (np.tan(theta) * np.sqrt(2) * sig)

    def Lambda(self, sigx2, sigy2, cosphi2, theta):
        r'''
        Smith shadowing function :math:`\Lambda` (Eq. 33b of [RossDion2005]_;
        Eq. 15 of [RossDion2007]_).

        .. math::

            \Lambda(\theta, \phi) = \frac{e^{-\nu^2} - \nu\sqrt{\pi}\,\mathrm{erfc}(\nu)}
                                         {2\,\nu\sqrt{\pi}}

        with :math:`\nu` given by :meth:`nu` and :math:`\phi` the azimuth of the
        direction relative to the upwind axis. With the Sun at azimuth 0, the
        viewing direction at relative azimuth :math:`\phi_v` and the wind at
        :math:`\phi_w`, :meth:`sunglint` uses :math:`\cos^2\phi = \cos^2\phi_w`
        for the Sun and :math:`\cos^2\phi = \cos^2(\phi_v - \phi_w)` for the
        viewing direction.

        Parameters
        ----------
        sigx2 : float
            Upwind slope variance :math:`\sigma_x^2`.
        sigy2 : float
            Crosswind slope variance :math:`\sigma_y^2`.
        cosphi2 : float
            :math:`\cos^2\phi`.
        theta : float
            Zenith angle :math:`\theta` (rad).

        Returns
        -------
        float
            :math:`\Lambda(\theta)`
        '''
        piroot = np.sqrt(np.pi)
        with np.errstate(divide='ignore', invalid='ignore'):
            nu = self.nu(sigx2, sigy2, cosphi2, theta)
            L = (np.exp(-nu ** 2) - nu * piroot * special.erfc(nu)) / (2 * nu * piroot)
        # no shadowing at nadir/zenith (nu -> infinity, Lambda -> 0)
        return _where(np.tan(theta) == 0, 0., L)
