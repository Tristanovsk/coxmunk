Algorithm Description
=====================

This page gives the mathematical formulation of the sunglint computation, as
implemented in :py:meth:`coxmunk.coxmunk.sunglint.sunglint`. Each section links
to the method that implements it. The references are listed in
:py:mod:`coxmunk.coxmunk`.

.. The flowchart is drawn with mermaid on the web pages and with graphviz in the
   PDF and ePub, where the mermaid JavaScript cannot run. Keep both in sync.

.. only:: format_html and not builder_epub

   .. mermaid::

      flowchart LR
          G["Geometry<br/>θs, θv, φ"] --> S["Scattering angle Θ<br/>facet tilt θn"]
          S --> Z["Facet slopes<br/>z_up, z_cr"]
          W["Wind<br/>U, φw"] --> Z
          Z --> P["Slope density P"]
          S --> F["Fresnel matrix R_F(ω)"]
          F --> R["Rotation to the<br/>scattering plane"]
          W --> SH["Shadowing SH"]
          G --> SH
          P --> O["Stokes vector<br/>I, Q, U, V"]
          R --> O
          SH --> O

.. only:: not format_html or builder_epub

   .. graphviz::
      :align: center

      digraph algorithm {
         rankdir=LR;
         node [shape=box, style="rounded,filled", fillcolor="#eef3fb", color="#4a6fa5", fontname="DejaVu Sans", fontsize=10];
         edge [color="#4a6fa5"];
         G  [label="Geometry\nθs, θv, φ"];
         S  [label="Scattering angle Θ\nfacet tilt θn"];
         Z  [label="Facet slopes\nz_up, z_cr"];
         W  [label="Wind\nU, φw"];
         P  [label="Slope density P"];
         F  [label="Fresnel matrix R_F(ω)"];
         R  [label="Rotation to the\nscattering plane"];
         SH [label="Shadowing SH"];
         O  [label="Stokes vector\nI, Q, U, V"];
         G -> S; S -> Z; W -> Z; Z -> P; S -> F; F -> R;
         W -> SH; G -> SH; P -> O; R -> O; SH -> O;
      }

Notation
--------

.. list-table::
   :header-rows: 1
   :widths: 25 55 20

   * - Symbol
     - Definition
     - Unit
   * - :math:`\theta_s`, :math:`\theta_v`
     - Solar and viewing zenith angles
     - deg
   * - :math:`\mu_s`, :math:`\mu_v`
     - :math:`\cos\theta_s`, :math:`\cos\theta_v`
     - --
   * - :math:`\phi`
     - Relative azimuth, 180° when Sun and sensor are in opposition (Sun azimuth set to 0)
     - deg
   * - :math:`U`
     - Wind speed
     - m s\ :sup:`-1`
   * - :math:`\phi_w`
     - Downwind direction, counted counterclockwise from the Sun direction
     - deg
   * - :math:`\Theta`
     - Scattering angle
     - rad
   * - :math:`\omega`
     - Angle of incidence on the reflecting facet
     - rad
   * - :math:`\theta_n`
     - Tilt of the reflecting facet
     - rad
   * - :math:`z_{up}`, :math:`z_{cr}`
     - Upwind and crosswind facet slopes
     - --
   * - :math:`\sigma_{up}^2`, :math:`\sigma_{cr}^2`
     - Upwind and crosswind slope variances
     - --
   * - :math:`m`
     - Refractive index of water (default 1.334)
     - --

Reflecting facet
----------------

The glint seen in a given direction comes from the facets oriented so that the
Sun is specularly reflected toward the sensor.

.. figure:: ../../illustration/geometry/sunglint_geometry.png
   :width: 70%
   :align: center
   :alt: Geometry of the specular reflection of the Sun on a sea surface facet

   Geometry of the reflection. The :math:`x` axis points to the Sun azimuth
   and :math:`\phi` is the relative azimuth of the sensor. The facet normal
   :math:`\mathbf{n}`, tilted by :math:`\theta_n`, bisects the Sun and sensor
   directions, both at the angle of incidence :math:`\omega` from
   :math:`\mathbf{n}`. Drawn with ``illustration/geometry/plot_geometry.py``.

The scattering angle
(:py:meth:`~coxmunk.coxmunk.sunglint.scat_angle`) is

.. math::
   :label: scat_angle

   \cos\Theta = -\mu_s\mu_v - \sin\theta_s\sin\theta_v\cos\phi

from which the angle of incidence on the facet and the facet tilt are

.. math::
   :label: facet

   \omega = \frac{\pi - \Theta}{2}, \qquad
   \cos\theta_n = \frac{\mu_s + \mu_v}{2\cos\omega}

The facet slopes in the Sun frame are

.. math::
   :label: slopes

   z_x = -\frac{\sin\theta_v \cos\phi + \sin\theta_s}{\mu_s + \mu_v}, \qquad
   z_y = -\frac{\sin\theta_v \sin\phi}{\mu_s + \mu_v}

and are rotated into the wind frame:

.. math::
   :label: slopes_wind

   z_{up} = \cos\phi_w \, z_x + \sin\phi_w \, z_y, \qquad
   z_{cr} = -\sin\phi_w \, z_x + \cos\phi_w \, z_y

:math:`z_{up}` is the component of the surface gradient along the downwind
direction :math:`\phi_w`: positive where the surface rises downwind, on the long
windward faces of the waves, as the :math:`x` slope of [Munk2009]_ (whose
:math:`x` axis points downwind).

Wave slope statistics
---------------------

The ``stats`` argument selects the slope probability density :math:`P`.

Isotropic Cox-Munk (``cm_iso``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Original isotropic statistics of [CoxMunk1954]_:

.. math::
   :label: pdf_iso

   \sigma^2 = 0.003 + 5.12\times10^{-3}\,U, \qquad
   P = \frac{1}{\pi\sigma^2} \exp\left(-\frac{\tan^2\theta_n}{\sigma^2}\right)

The upwind and crosswind variances used by the shadowing correction are both
set to :math:`\sigma^2/2`.

The coefficients of :math:`\sigma^2 = s_0 + s_1 U` are set by ``sigma2_coef``
(Cox-Munk by default).

Heavy-tailed isotropic statistics (``cm_iso_t``, ``cm_iso_mix``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Satellite glint far from the specular direction is often brighter than the
Gaussian predicts at the measured wind. On Sentinel-2 L1C matchups at
AERONET-OC platforms, the slope density inferred from the SWIR excess falls
by a factor of about 12 between facet tilts of 15-20° and 27.5-30°, against
about 4000 for the Gaussian at the platform wind [Harmel2026]_. Two isotropic
distributions with heavier tails are available. With :math:`t = \tan\theta_n`
and :math:`\sigma^2` of :eq:`pdf_iso`:

* ``cm_iso_t``: 2-D Student t with :math:`\nu` degrees of freedom (``nu``)
  and the same mean square slope as Cox-Munk:

  .. math::
     :label: pdf_t

     P = \frac{1}{2\pi s^2}\left(1 + \frac{t^2}{\nu s^2}\right)^{-(\nu+2)/2},
     \qquad s^2 = \sigma^2\,\frac{\nu - 2}{2\nu}

  The tail decays as a power law, :math:`P \propto t^{-(\nu+2)}`.

* ``cm_iso_mix``: the Cox-Munk Gaussian plus a fraction :math:`f` (``f_tail``)
  of wide slopes of mean square slope :math:`\sigma_t^2` (``sigma2_tail``):

  .. math::
     :label: pdf_mix

     P = \frac{1 - f}{\pi\sigma^2} e^{-t^2/\sigma^2}
       + \frac{f}{\pi\sigma_t^2} e^{-t^2/\sigma_t^2}

Both reduce to ``cm_iso`` for :math:`\nu \to \infty` and :math:`f = 0`. The
shadowing uses the mean square slope of the distribution,
:math:`(1 - f)\sigma^2 + f\sigma_t^2` for the mixture.

.. list-table:: Parameters fitted on the Sentinel-2 matchups [Harmel2026]_
   :header-rows: 1

   * - Set
     - ``stats``
     - Parameters
   * - Student t
     - ``cm_iso_t``
     - :math:`\nu = 7`
   * - Mixture (default)
     - ``cm_iso_mix``
     - :math:`f = 0.05`, :math:`\sigma_t^2 = 0.12`
   * - Mixture, retuned core
     - ``cm_iso_mix``
     - :math:`f = 0.10`, :math:`\sigma_t^2 = 0.08`,
       ``sigma2_coef=(0.003, 0.0035)``

The parameters were fitted with the wind measured on the platforms. The fixed
tail fits better than a tail that scales with the wind, which points to
roughness not represented by the local wind (swell, fetch, breaking, or the
error of the wind itself). See :doc:`tutorials/research/heavy_tailed_slopes`.

Anisotropic Gram-Charlier expansion (``cm_dir``, ``bh2006``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With the normalized slopes :math:`\xi = z_{up}/\sigma_{up}` and
:math:`\eta = z_{cr}/\sigma_{cr}`, the density is written with the convention of
[Munk2009]_:

.. math::
   :label: pdf_gc

   P(\xi, \eta) = \frac{e^{-(\xi^2 + \eta^2)/2}}{2\pi\,\sigma_{up}\,\sigma_{cr}}
   \Big[ 1
   + \tfrac{c_{12}}{2}\,\xi\,(1 - \eta^2)
   + \tfrac{c_{30}}{6}\,\xi\,(3 - \xi^2)
   + \tfrac{c_{04}}{24}\,(3 - 6\xi^2 + \xi^4)
   + \tfrac{c_{22}}{4}\,(1 - \xi^2)(1 - \eta^2)
   + \tfrac{c_{40}}{24}\,(3 - 6\eta^2 + \eta^4)
   \Big]

where :math:`c_{12} = -c_{21}` and :math:`c_{30} = -c_{03}`. The coefficients are those of
[CoxMunk1954]_ and [BreonHenriot2006]_, whose first index counts the powers of the crosswind slope
and the second those of the upwind slope; [Munk2009]_ counts the upwind slope first, so that the
crosswind peakedness :math:`c_{40}` multiplies the polynomial in :math:`\eta` and the upwind
peakedness :math:`c_{04}` the polynomial in :math:`\xi` (Munk 2009, Eq. 9, gives the
[BreonHenriot2006]_ values 0.4 and 0.3 as his :math:`c_{40}` and :math:`c_{04}`). The skewness
gives :math:`\langle\xi^3\rangle = -c_{30} = c_{03}`, negative with the wind: the mode of the
slopes is on the windward faces and the glitter pattern shifts downwind (Munk 2009, Eqs. 3 and 8). The variances and
the skewness (:math:`c_{21}`, :math:`c_{03}`) and peakedness (:math:`c_{40}`,
:math:`c_{22}`, :math:`c_{04}`) coefficients are:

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

Fresnel reflection
------------------

The amplitude reflection coefficients parallel and perpendicular to the plane
of incidence are (:py:meth:`~coxmunk.coxmunk.sunglint.fresnel`)

.. math::
   :label: fresnel_coef

   r_l = \frac{\sqrt{m^2 - \sin^2\omega} - m^2\cos\omega}
              {\sqrt{m^2 - \sin^2\omega} + m^2\cos\omega},
   \qquad
   r_r = \frac{\cos\omega - \sqrt{m^2 - \sin^2\omega}}
              {\cos\omega + \sqrt{m^2 - \sin^2\omega}}

giving the Mueller reflection matrix

.. math::
   :label: fresnel_matrix

   \mathbf{R}_F(\omega) = \frac{1}{2}
   \begin{pmatrix}
   r_l^2 + r_r^2 & r_l^2 - r_r^2 & 0 & 0 \\
   r_l^2 - r_r^2 & r_l^2 + r_r^2 & 0 & 0 \\
   0 & 0 & 2 r_l r_r & 0 \\
   0 & 0 & 0 & 2 r_l r_r
   \end{pmatrix}

Rotation to the scattering plane
--------------------------------

The Stokes vectors are defined in the meridian planes of the Sun and of the
sensor. The Fresnel matrix is rotated accordingly,
:math:`\mathbf{R} = \mathbf{L}(\pi - \sigma_2)\,\mathbf{R}_F\,\mathbf{L}(-\sigma_1)`, with

.. math::
   :label: rotation

   \mathbf{L}(\chi) =
   \begin{pmatrix}
   1 & 0 & 0 & 0 \\
   0 & \cos 2\chi & \sin 2\chi & 0 \\
   0 & -\sin 2\chi & \cos 2\chi & 0 \\
   0 & 0 & 0 & 1
   \end{pmatrix},
   \quad
   \cos\sigma_1 = \frac{-\mu_v - \mu_s\cos\Theta}{\sin\theta_s \sin\Theta},
   \quad
   \cos\sigma_2 = \frac{\mu_s + \mu_v\cos\Theta}{\sin\theta_v \sin\Theta}

:math:`\sigma_1` is the angle at the Sun direction (incident Stokes vector) and
:math:`\sigma_2` the angle at the viewing direction (reflected Stokes vector).

The signs of :math:`\sigma_1` and :math:`\sigma_2` are reversed when
:math:`\sin\phi > 0`. No rotation is applied when :math:`\theta_v`,
:math:`\theta_s` or :math:`\Theta` is zero.

Shadowing and hiding
--------------------

When ``shadow=True``, the facets hidden from the Sun or from the sensor by the
waves are removed with the Smith function of [RossDion2005]_ and [RossDion2007]_
(:py:meth:`~coxmunk.coxmunk.sunglint.nu`,
:py:meth:`~coxmunk.coxmunk.sunglint.Lambda`):

.. math::
   :label: lambda

   \Lambda(\theta, \varphi) = \frac{e^{-\nu^2} - \nu\sqrt{\pi}\,\mathrm{erfc}(\nu)}
                                   {2\,\nu\sqrt{\pi}},
   \qquad
   \nu = \frac{1}{\sqrt{2}\,\sigma(\varphi)\tan\theta},
   \qquad
   \sigma^2(\varphi) = \sigma_{up}^2\cos^2\varphi + \sigma_{cr}^2\sin^2\varphi

where :math:`\varphi` is the azimuth of the direction relative to the upwind
axis, and :math:`\Lambda = 0` for :math:`\theta = 0`. The shadowing factor is

.. math::
   :label: shadow

   SH = \frac{1}{1 + \Lambda(\theta_s, -\phi_w) + \Lambda(\theta_v, \phi - \phi_w)}

and :math:`SH = 1` when ``shadow=False`` or :math:`\theta_v = 0`.

Sunglint Stokes vector
----------------------

Combining :eq:`facet`, :eq:`pdf_iso` or :eq:`pdf_gc`, :eq:`rotation` and
:eq:`shadow`, the sunglint in reflectance units is

.. math::
   :label: glint

   \begin{pmatrix} I \\ Q \\ U \\ V \end{pmatrix}
   = \frac{\pi \, P \, SH}{4 \, \mu_s \, \mu_v \cos^4\theta_n}
     \begin{pmatrix} R_{11} \\ R_{21} \\ R_{31} \\ R_{41} \end{pmatrix}

i.e., the first column of :math:`\mathbf{R}`, the response to an unpolarized
incident beam. The atmospheric transmittances are not applied (they are set
to 1); :py:meth:`~coxmunk.coxmunk.sunglint.atmo_trans` gives the direct
transmittance along the solar path if needed.
