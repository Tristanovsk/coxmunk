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


class sunglint:
    r'''
    Sunglint computation for a given Sun/sensor geometry.

    Parameters
    ----------
    sza : float
        Solar zenith angle :math:`\theta_s` (deg).
    vza : float
        Viewing zenith angle :math:`\theta_v` (deg).
    azi : float
        Relative azimuth :math:`\phi` (deg); 180° when Sun and sensor are in
        opposition, the Sun azimuth being 0 in the reference frame.
    m : float, optional
        Refractive index of water (default 1.334).
    tau_atm : float, optional
        Atmospheric optical thickness. Not used yet: transmittances are set to 1.
    tilt : float, optional
        Slope :math:`\beta` (deg) of the reference plane on which the wave
        facets are distributed (default 0: horizontal sea surface).
    tilt_azi : float, optional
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
        self.pol_ref = pol_ref

        # geometry given in the horizontal (global) frame
        self.sza_h = sza * degrad
        self.vza_h = vza * degrad
        self.azi_h = azi * degrad
        self.tilt = tilt * degrad
        self.tilt_azi = tilt_azi * degrad

        # angles relative to the mean (reference) plane of the sea surface
        sza_l, vza_l, azi_l, self.psi = self.local_geometry(
            self.sza_h, self.vza_h, self.azi_h, self.tilt, self.tilt_azi)
        self.sza = sza_l
        self.mu0 = np.cos(self.sza)
        self.sin0 = np.sin(self.sza)
        self.vza = vza_l
        self.azi = azi_l
        # Sun and sensor must both be above the reference plane
        self.visible = (sza_l < np.pi / 2) and (vza_l < np.pi / 2)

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
        if tilt == 0:
            return sza, vza, azi, 0.

        s = np.array([np.sin(sza), 0., np.cos(sza)])
        v = np.array([np.sin(vza) * np.cos(azi), np.sin(vza) * np.sin(azi), np.cos(vza)])

        def rot_z(a):
            return np.array([[np.cos(a), -np.sin(a), 0.], [np.sin(a), np.cos(a), 0.], [0., 0., 1.]])

        rot_y = np.array([[np.cos(tilt), 0., np.sin(tilt)], [0., 1., 0.], [-np.sin(tilt), 0., np.cos(tilt)]])
        M = rot_z(tilt_azi) @ rot_y @ rot_z(-tilt_azi)
        normal = M[:, 2]

        s_l = M.T @ s
        v_l = M.T @ v
        # arctan2 rather than arccos: accurate near the zenith of the plane
        sza_l = np.arctan2(np.hypot(s_l[0], s_l[1]), s_l[2])
        vza_l = np.arctan2(np.hypot(v_l[0], v_l[1]), v_l[2])
        azi_l = (np.arctan2(v_l[1], v_l[0]) - np.arctan2(s_l[1], s_l[0])) % (2 * np.pi)

        # rotation between the local and horizontal meridian planes of the viewing direction,
        # the plane to which the Stokes vector of sunglint() is referenced
        def meridian(z):
            t = z - np.dot(z, v) * v
            norm = np.linalg.norm(t)
            return t / norm if norm > 1e-12 else None

        t_h = meridian(np.array([0., 0., 1.]))
        t_l = meridian(normal)
        if t_h is None or t_l is None:
            psi = 0.
        else:
            psi = np.arctan2(np.dot(np.cross(t_l, t_h), -v), np.dot(t_l, t_h))

        return sza_l, vza_l, azi_l, psi

    def sunglint(self, ws, wazi=0, stats='cm_dir', shadow=True, slope=False, nu=7., f_tail=0.05,
                 sigma2_tail=0.12, sigma2_coef=(3e-3, 512e-5)):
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
            - \tfrac{c_{30}}{6}\,\xi\,(3 - \xi^2)
            + \tfrac{c_{40}}{24}\,(3 - 6\xi^2 + \xi^4)
            + \tfrac{c_{22}}{4}\,(1 - \xi^2)(1 - \eta^2)
            + \tfrac{c_{04}}{24}\,(3 - 6\eta^2 + \eta^4)
            \Big]

        where :math:`c_{12} = -c_{21}` and :math:`c_{30} = -c_{03}`, with the
        skewness coefficients :math:`c_{21}` and :math:`c_{03}` given in the
        convention of [CoxMunk1954]_ and [BreonHenriot2006]_:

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
        ws : float
            Wind speed :math:`U` (m/s).
        wazi : float, optional
            Downwind direction :math:`\phi_w` (deg) counted counterclockwise from
            the Sun direction (e.g., ``wazi=0`` means the wind blows toward the Sun).
            For a tilted plane, it is counted in the plane from the local Sun
            azimuth (see :meth:`local_geometry`).
        stats : {'cm_iso', 'cm_dir', 'bh2006', 'cm_iso_t', 'cm_iso_mix'}, optional
            Wave slope statistics:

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
        if not self.visible:
            # Sun or sensor below the reference plane: no glint
            if slope == "check":
                return [np.nan] * 7
            elif slope:
                return [np.nan] * 4
            return [0., 0., 0., 0.]

        sza = self.sza
        vza = self.vza
        azi = self.azi
        wazi = (wazi) * np.pi / 180.

        muv = np.cos(vza)
        sinv = np.sin(vza)
        mu0 = self.mu0
        sin0 = self.sin0
        muazi = np.cos(azi)
        sinazi = np.sin(azi)
        scat = self.scat_angle()
        omega = (np.pi - scat) / 2  # for x in self.scat_angle()]
        thetaN = np.arccos(np.clip((mu0 + muv) / (2. * np.cos(omega)), -1, 1))

        Rf = self.fresnel(omega)

        if stats in ('cm_iso', 'cm_iso_t', 'cm_iso_mix'):  # isotropic statistics
            sigma2 = sigma2_coef[0] + sigma2_coef[1] * ws
            # mean square slope of the distribution, for the shadowing
            sigma2_sh = (1 - f_tail) * sigma2 + f_tail * sigma2_tail if stats == 'cm_iso_mix' else sigma2
            s_cr2 = sigma2_sh / 2
            s_up2 = sigma2_sh / 2
        elif stats == 'cm_dir':  # historical values from directional COX MUNK
            s_cr2 = 0.003 + 1.92e-3 * ws
            s_up2 = 3.16e-3 * ws
            s_cr = np.sqrt(s_cr2)
            s_up = np.sqrt(s_up2)
            c21 = 0.01 - 8.6e-3 * ws
            c03 = 0.04 - 33.e-3 * ws
            c40 = 0.40
            c22 = 0.12
            c04 = 0.23
        elif stats == 'bh2006':  # from Breon Henriot 2006 JGR
            s_cr2 = 3e-3 + 1.85e-3 * ws
            s_up2 = 1e-3 + 3.16e-3 * ws
            s_cr = np.sqrt(s_cr2)
            s_up = np.sqrt(s_up2)
            c21 = -9e-4 * ws ** 2
            c03 = -0.45 / (1 + np.exp(7. - ws))
            c40 = 0.30
            c22 = 0.12
            c04 = 0.4

        zx = -1 * (sinv * muazi + sin0) / (mu0 + muv)
        zy = -1 * (sinv * sinazi) / (mu0 + muv)

        if stats == 'cm_iso':
            #TODO check consitency between sigma2 and formulation
            #Pdist_ = 1. / (np.pi *2.* sigma2) * np.exp(-1./2 * np.tan(thetaN) ** 2 / sigma2)
            Pdist_ = 1. / (np.pi * sigma2) * np.exp(- np.tan(thetaN) ** 2 / sigma2)

            z_up,z_cr=zx,zy
        elif stats == 'cm_iso_t':
            # 2-D Student t, scale s2 per axis, variance s2 nu / (nu - 2) = sigma2 / 2 per axis
            s2 = sigma2 * (nu - 2) / (2 * nu)
            Pdist_ = 1. / (2 * np.pi * s2) * (1 + np.tan(thetaN) ** 2 / (nu * s2)) ** (-(nu + 2) / 2)
            z_up, z_cr = zx, zy
        elif stats == 'cm_iso_mix':
            # Gaussian core plus a fraction f_tail of wide slopes (steep facets)
            t2 = np.tan(thetaN) ** 2
            Pdist_ = ((1 - f_tail) / (np.pi * sigma2) * np.exp(-t2 / sigma2) +
                      f_tail / (np.pi * sigma2_tail) * np.exp(-t2 / sigma2_tail))
            z_up, z_cr = zx, zy
        else:
            sigma2 = s_cr2 + s_up2

            # TODO check why it is clockwise rotation
            z_up = np.cos(wazi) * zx + np.sin(wazi) * zy
            z_cr = -np.sin(wazi) * zx + np.cos(wazi) * zy

            if False:
                # convention from Cox & Munk, 1956, and Breon & Henriot, 2006
                eta = z_up / s_up
                xi = z_cr / s_cr

                Pdist_ = np.exp(-5e-1 * (xi ** 2 + eta ** 2)) / (2. * np.pi * s_cr * s_up) * \
                         (1. -
                          c21 * (xi ** 2 - 1.) * eta / 2. -
                          c03 * (eta ** 3 - 3. * eta) / 6. +
                          c40 * (xi ** 4 - 6. * eta ** 2 + 3.) / 24. +
                          c04 * (eta ** 4 - 6. * eta ** 2 + 3.) / 24. +
                          c22 * (xi ** 2 - 1.) * (eta ** 2 - 1.) / 4.)

            else:
                # convention from Munk 2009
                eta = z_cr / s_cr
                xi = z_up / s_up
                c12 = -c21
                c30 = -c03
                Pdist_ = np.exp(-(xi ** 2 + eta ** 2) / 2) / (2. * np.pi* s_cr * s_up) * \
                         (1. +
                          c12 * xi * (1 - eta ** 2) / 2 -
                          c30 * xi * (3 - xi ** 2) / 6. +
                          c40 * (3 - 6 * xi ** 2 + xi ** 4) / 24. +
                          c22 * (1 - xi ** 2) * (1 - eta ** 2) / 4. +
                          c04 * (3 - 6. * eta ** 2 + eta ** 4) / 24.)

        # ---------------------------------------------------------------------*
        #                    Rotation in the reference plane
        # ---------------------------------------------------------------------*
        if sinv != 0 and sin0 != 0 and scat != 0:
            L1 = np.zeros((4, 4))
            L2 = np.zeros((4, 4))
            L1[0, 0] = 1.
            L1[3, 3] = 1.
            L2[0, 0] = 1.
            L2[3, 3] = 1.

            # sigma1: angle at the Sun direction (incident Stokes vector),
            # sigma2: angle at the viewing direction (reflected Stokes vector)
            cos_sigma1 = (-muv - mu0 * np.cos(scat)) / (sin0 * np.sin(scat))
            cos_sigma2 = (mu0 + muv * np.cos(scat)) / (sinv * np.sin(scat))

            # debug epsilon error in calcumation
            if cos_sigma1 > 1:
                cos_sigma1 = 1
            elif cos_sigma1 < -1:
                cos_sigma1 = -1
            if cos_sigma2 > 1:
                cos_sigma2 = 1
            elif cos_sigma2 < -1:
                cos_sigma2 = -1

            sigma1 = np.arccos(cos_sigma1)
            sigma2 = np.arccos(cos_sigma2)

            if (np.sin(azi) > 0):
                sigma2 = -1 * sigma2
                sigma1 = -1 * sigma1

            L1[1, 1] = np.cos(-2 * sigma1)
            L1[2, 2] = L1[1, 1]
            L2[1, 1] = np.cos(2 * (np.pi - sigma2))
            L2[2, 2] = L2[1, 1]

            L1[1, 2] = np.sin(-2 * sigma1)
            L1[2, 1] = -1. * L1[1, 2]
            L2[1, 2] = np.sin(2. * (np.pi - sigma2))
            L2[2, 1] = -1. * L2[1, 2]

            Rf = np.matmul(Rf, L1)
            Rf = np.matmul(L2, Rf)

        if shadow and vza != 0:
            # azimuths of the Sun (0) and viewing (azi) directions relative to the upwind axis,
            # consistent with the rotation used for z_up and z_cr
            Ls = self.Lambda(s_up2, s_cr2, np.cos(wazi) ** 2, sza)
            Lr = self.Lambda(s_up2, s_cr2, np.cos(azi - wazi) ** 2, vza)
            SH = 1 / (1 + Ls + Lr)
        else:
            SH = 1.

        # ---------------------------------------------------------------------*
        #        Sun glint Stokes component (in reflectance unit) at TOA
        # ---------------------------------------------------------------------*

        Pdist = SH * (np.pi * Pdist_) / (4. * mu0 * muv * np.cos(thetaN) ** 4)

        Td = 1.
        Tu = 1.
        Pdist = Td * Tu * Pdist
        Iglint = Rf[0, 0] * Pdist
        Qglint = Rf[1, 0] * Pdist
        Uglint = Rf[2, 0] * Pdist
        Vglint = Rf[3, 0] * Pdist

        if self.pol_ref == 'global' and self.psi != 0:
            # Stokes vector from the local to the horizontal meridian plane
            c2, s2 = np.cos(2 * self.psi), np.sin(2 * self.psi)
            Qglint, Uglint = c2 * Qglint + s2 * Uglint, -s2 * Qglint + c2 * Uglint
        # if Iglint < 0:
        #    print(vza*180/np.pi,azi*180/np.pi,Pdist_, np.exp(-5e-1 * (xi ** 2 + eta ** 2)) / (2. * np.pi * s_cr * s_up))


        if slope == "check":
            return [Rf[0, 0],Rf[1, 0],Rf[2, 0],Rf[3, 0], Pdist_,np.cos(thetaN),SH]
        elif slope:
            return [z_up, z_cr, Rf[0, 0],Pdist_]
        else:
            return [Iglint, Qglint, Uglint,Vglint]  # ,Rf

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
            4x4 Fresnel reflection matrix :math:`\mathbf{R}_F`.
        '''
        m = self.m

        racine = np.sqrt(m ** 2 - (np.sin(angle)) ** 2)
        rl = (racine - m ** 2 * np.cos(angle)) / (racine + m ** 2 * np.cos(angle))
        rr = (np.cos(angle) - racine) / (np.cos(angle) + racine)

        #  Rf_pol = reflexion matrix for illumination from above
        Rf_pol = np.zeros((4, 4))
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
        # no shadowing at nadir/zenith (nu -> infinity, Lambda -> 0)
        if np.tan(theta) == 0:
            return 0.
        piroot = np.sqrt(np.pi)
        nu = self.nu(sigx2, sigy2, cosphi2, theta)
        return (np.exp(-nu ** 2) - nu * piroot * special.erfc(nu)) / (2 * nu * piroot)
