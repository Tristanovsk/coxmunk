r'''
Wave slope statistics of the sea surface.

The slopes of a wave facet are :math:`(z_{up}, z_{cr})` along the upwind and crosswind axes;
the facet tilt :math:`\theta_n` is given by :math:`t^2 = \tan^2\theta_n = z_{up}^2 + z_{cr}^2`.
The isotropic densities below are functions of ``t2`` and of the total mean square slope (MSS)
:math:`\langle s^2 \rangle = \langle z_{up}^2 + z_{cr}^2 \rangle`; they all integrate to 1 over the
slope plane.

Two kinds of objects are provided:

* functions returning densities and moments, for studies of the statistics themselves;
* statistics objects (:class:`GramCharlier`, :class:`Compound`, :class:`LognormalMosaic`,
  :class:`Custom`), that :meth:`coxmunk.coxmunk.sunglint.sunglint` accepts as ``stats`` to compute
  the glint with any slope distribution.

References: Cox & Munk (1954), Bréon & Henriot (2006), Munk (2009) for the Gram-Charlier
expansion; Chapron et al. (2000) for the compound (Gamma) distribution; Harmel (2026) for the
heavy-tailed statistics fitted on Sentinel-2 matchups.
'''

import numpy as np

COX_MUNK_ISO = (3e-3, 5.12e-3)
'''Coefficients ``(s0, s1)`` of the isotropic Cox-Munk MSS, :math:`s_0 + s_1 U`.'''

GRAM_CHARLIER = {
    'cm_dir': dict(s_up2=lambda U: 3.16e-3 * U, s_cr2=lambda U: 0.003 + 1.92e-3 * U,
                   c21=lambda U: 0.01 - 8.6e-3 * U, c03=lambda U: 0.04 - 0.033 * U,
                   c40=0.40, c22=0.12, c04=0.23),
    'bh2006': dict(s_up2=lambda U: 0.001 + 3.16e-3 * U, s_cr2=lambda U: 0.003 + 1.85e-3 * U,
                   c21=lambda U: -9e-4 * U ** 2, c03=lambda U: -0.45 / (1 + np.exp(7. - U)),
                   c40=0.30, c22=0.12, c04=0.40),
}
'''Gram-Charlier coefficients of Cox & Munk (1954, ``'cm_dir'``) and Bréon & Henriot (2006,
``'bh2006'``) as functions of the wind speed :math:`U` (m/s), in their convention: the first index counts
the powers of the crosswind slope, the second those of the upwind slope (``c40``: crosswind peakedness,
``c04``: upwind peakedness).'''


PRESETS = {
    's2_aeronet_2026': dict(stats='cm_iso_mix', sigma2_coef=(3e-3, 3.5e-3), f_tail=0.10, sigma2_tail=0.08),
}
r'''Named sets of slope statistics for :meth:`coxmunk.coxmunk.sunglint.sunglint` (``preset=...``):

* ``'s2_aeronet_2026'``: Gaussian core of MSS :math:`0.003 + 0.0035\,U` plus 10% of wide slopes of MSS
  0.08 (``cm_iso_mix``), fitted on Sentinel-2 L1C matchups at AERONET-OC platforms with the wind of the
  platform (Harmel, 2026).'''


# --------------------------------------------------------------------------------------------
# mean square slopes
# --------------------------------------------------------------------------------------------
def mss_isotropic(ws, coef=COX_MUNK_ISO):
    r'''Isotropic Cox-Munk mean square slope :math:`\langle s^2\rangle = s_0 + s_1 U`.'''
    return coef[0] + coef[1] * np.asarray(ws, dtype=float)


def mss_gram_charlier(ws, stats='bh2006'):
    r'''Total mean square slope :math:`\sigma_{up}^2 + \sigma_{cr}^2` of the Gram-Charlier statistics.'''
    p = GRAM_CHARLIER[stats]
    return p['s_up2'](ws) + p['s_cr2'](ws)


# --------------------------------------------------------------------------------------------
# isotropic densities, functions of t2 = tan^2(theta_n)
# --------------------------------------------------------------------------------------------
def pdf_gaussian(t2, mss):
    r'''Isotropic Gaussian, :math:`P = e^{-t^2/\langle s^2\rangle} / (\pi \langle s^2\rangle)`.'''
    return np.exp(-t2 / mss) / (np.pi * mss)


def pdf_student(t2, mss, nu=7.):
    r'''2-D Student t with the mean square slope ``mss`` and ``nu`` (> 2) degrees of freedom
    (``stats='cm_iso_t'`` of :meth:`~coxmunk.coxmunk.sunglint.sunglint`).'''
    s2 = mss * (nu - 2) / (2 * nu)
    return (1 + t2 / (nu * s2)) ** (-(nu + 2) / 2) / (2 * np.pi * s2)


def pdf_mixture(t2, mss, f_tail=0.05, mss_tail=0.12):
    r'''Gaussian core of MSS ``mss`` plus a fraction ``f_tail`` of wide slopes of MSS ``mss_tail``
    (``stats='cm_iso_mix'``).'''
    return (1 - f_tail) * pdf_gaussian(t2, mss) + f_tail * pdf_gaussian(t2, mss_tail)


def pdf_compound_isotropic(t2, mss, D):
    r'''Compound distribution of Chapron et al. (2000, eq. 9): Gaussian slopes whose inverse variance
    follows a Gamma law of relative variance :math:`\Delta` (``D``),

    .. math::

        P = \frac{\alpha_0}{\pi}\left(1 + \alpha_0 \Delta t^2\right)^{-(1+\Delta)/\Delta},
        \qquad \alpha_0 = \frac{1}{\langle s^2\rangle (1 - \Delta)},

    so that the MSS is ``mss`` exactly. ``D = 0`` gives the Gaussian.'''
    if np.all(np.asarray(D) == 0):
        return pdf_gaussian(t2, mss)
    alpha0 = 1 / (mss * (1 - D))
    return alpha0 / np.pi * (1 + alpha0 * D * t2) ** (-(1 + D) / D)


_X_GH, _W_GH = np.polynomial.hermite_e.hermegauss(120)
_W_GH = _W_GH / _W_GH.sum()


def pdf_lognormal_mosaic(t2, mss_mean, s):
    r'''Mosaic of Gaussian patches whose MSS is log-normal, of mean ``mss_mean`` and log standard
    deviation ``s``: the average of :func:`pdf_gaussian` over the patches (Gauss-Hermite quadrature,
    120 nodes). ``t2`` and ``mss_mean`` broadcast together.'''
    t2, mss_mean = np.broadcast_arrays(np.asarray(t2, float), np.asarray(mss_mean, float))
    mss = mss_mean[..., None] * np.exp(s * _X_GH - s ** 2 / 2)
    return np.sum(_W_GH * pdf_gaussian(t2[..., None], mss), axis=-1)[()]


# --------------------------------------------------------------------------------------------
# anisotropic densities, functions of the upwind and crosswind slopes
# --------------------------------------------------------------------------------------------
def pdf_gram_charlier(z_up, z_cr, ws, stats='bh2006', scale=1.):
    r'''Gram-Charlier slope density, convention of Munk (2009), with the coefficients of
    :data:`GRAM_CHARLIER`; ``scale`` multiplies both rms slopes (shape kept). Munk counts the upwind
    slope first: his :math:`c_{12}, c_{30}, c_{40}, c_{04}` are :math:`-c_{21}, -c_{03}, c_{04}, c_{40}`
    of :data:`GRAM_CHARLIER` (Munk 2009, Eq. 9). ``z_up`` is the slope along the downwind direction
    (Munk's :math:`x`), so that :math:`\langle\xi^3\rangle = -c_{30} = c_{03}` (Munk 2009, Eq. 3).'''
    p = GRAM_CHARLIER[stats]
    su, sc = scale * np.sqrt(p['s_up2'](ws)), scale * np.sqrt(p['s_cr2'](ws))
    xi, eta = z_up / su, z_cr / sc
    c12, c30 = -p['c21'](ws), -p['c03'](ws)
    c40, c22, c04 = p['c40'], p['c22'], p['c04']
    return np.exp(-(xi ** 2 + eta ** 2) / 2) / (2 * np.pi * su * sc) * (
        1 + c12 * xi * (1 - eta ** 2) / 2 + c30 * xi * (3 - xi ** 2) / 6
        + c04 * (3 - 6 * xi ** 2 + xi ** 4) / 24 + c22 * (1 - xi ** 2) * (1 - eta ** 2) / 4
        + c40 * (3 - 6 * eta ** 2 + eta ** 4) / 24)


def pdf_gram_charlier_azimuth_mean(t2, ws, stats='bh2006', n=72):
    r'''Gram-Charlier density averaged over the azimuth of the slope (or of the wind), as a function
    of ``t2``: what an isotropic statistics sees when the wind direction is unknown.
    ``t2`` and ``ws`` broadcast together.'''
    t = np.sqrt(np.asarray(t2, dtype=float))[..., None]
    phi = np.linspace(0, 2 * np.pi, n, endpoint=False)
    ws = np.asarray(ws, dtype=float)[..., None]
    return pdf_gram_charlier(t * np.cos(phi), t * np.sin(phi), ws, stats).mean(-1)[()]


def pdf_compound(z_up, z_cr, ws, D, stats='bh2006', scale=1.):
    r'''Compound density of Chapron et al. (2000) stretched along the upwind and crosswind axes with
    the rms slopes of the Gram-Charlier ``stats``: same MSS, Gaussian for ``D = 0``.'''
    p = GRAM_CHARLIER[stats]
    su, sc = scale * np.sqrt(p['s_up2'](ws)), scale * np.sqrt(p['s_cr2'](ws))
    r2 = (z_up / su) ** 2 + (z_cr / sc) ** 2
    if np.all(np.asarray(D) == 0):
        return np.exp(-r2 / 2) / (2 * np.pi * su * sc)
    alpha0 = 1 / (1 - D)
    return alpha0 / np.pi * (1 + alpha0 * D * r2 / 2) ** (-(1 + D) / D) / (2 * su * sc)


# --------------------------------------------------------------------------------------------
# moments: peakedness and kurtosis
# --------------------------------------------------------------------------------------------
def kurtosis_mixture(mss, f_tail=0.05, mss_tail=0.12):
    r'''Excess kurtosis of one slope component of :func:`pdf_mixture`,
    :math:`3 f (1 - f)(\sigma_t^2 - \sigma^2)^2 / \langle s^2\rangle^2`.'''
    m = (1 - f_tail) * mss + f_tail * mss_tail
    return 3 * f_tail * (1 - f_tail) * (mss_tail - mss) ** 2 / m ** 2


def kurtosis_student(nu=7.):
    r'''Excess kurtosis of one slope component of :func:`pdf_student`, :math:`6/(\nu - 4)`.'''
    return 6 / (nu - 4)


def kurtosis_compound(D):
    r'''Excess kurtosis of one slope component of the compound distribution,
    :math:`3\Delta/(1 - 2\Delta)`.'''
    return 3 * D / (1 - 2 * D)


def peakedness_gram_charlier(stats='bh2006'):
    r'''Peakedness of the Gram-Charlier statistics in the terms of Chapron et al. (2000):
    ``(Delta, kurtosis)``, with :math:`\Delta = (c_{40} + 2c_{22} + c_{04})/4` (curvature of the
    density at the origin) and the mean excess kurtosis :math:`(c_{40} + c_{04})/2`.'''
    p = GRAM_CHARLIER[stats]
    return (p['c40'] + 2 * p['c22'] + p['c04']) / 4, (p['c40'] + p['c04']) / 2


def mss_transfer_function(pdf_of_scale, h=0.02):
    r'''Brightness-to-MSS transfer function :math:`T = -\partial\ln P/\partial\ln\langle s^2\rangle`
    (Kudryavtsev et al., 2012), by a centred difference on the scale :math:`\lambda` of both rms
    slopes (shape of the density kept): ``pdf_of_scale(lam)`` returns the density at the slopes of
    interest for rms slopes multiplied by ``lam``.'''
    lp = np.log(np.abs(pdf_of_scale(np.sqrt(1 + h))))
    lm = np.log(np.abs(pdf_of_scale(np.sqrt(1 - h))))
    return -(lp - lm) / (np.log(1 + h) - np.log(1 - h))


# --------------------------------------------------------------------------------------------
# statistics objects for sunglint(stats=...)
# --------------------------------------------------------------------------------------------
class Statistics:
    r'''Slope statistics for :meth:`coxmunk.coxmunk.sunglint.sunglint`: a subclass defines
    ``pdf(z_up, z_cr, ws)``, the slope density, and ``variances(ws)``, the upwind and crosswind
    slope variances :math:`(\sigma_{up}^2, \sigma_{cr}^2)` used by the shadowing.'''

    def pdf(self, z_up, z_cr, ws):
        raise NotImplementedError

    def variances(self, ws):
        raise NotImplementedError

    def mss(self, ws):
        '''Total mean square slope used by the shadowing.'''
        s_up2, s_cr2 = self.variances(ws)
        return s_up2 + s_cr2


class GramCharlier(Statistics):
    '''Gram-Charlier statistics ``'cm_dir'`` or ``'bh2006'`` (same as the string ``stats``), with an
    optional ``scale`` of both rms slopes.'''

    def __init__(self, stats='bh2006', scale=1.):
        self.stats, self.scale = stats, scale

    def pdf(self, z_up, z_cr, ws):
        return pdf_gram_charlier(z_up, z_cr, ws, self.stats, self.scale)

    def variances(self, ws):
        p = GRAM_CHARLIER[self.stats]
        return self.scale ** 2 * p['s_up2'](ws), self.scale ** 2 * p['s_cr2'](ws)


class Compound(GramCharlier):
    '''Compound (Gamma) statistics of Chapron et al. (2000) with the rms slopes of the Gram-Charlier
    ``stats``: same MSS, peakedness set by ``D`` (0: Gaussian).'''

    def __init__(self, D, stats='bh2006', scale=1.):
        super().__init__(stats, scale)
        self.D = D

    def pdf(self, z_up, z_cr, ws):
        return pdf_compound(z_up, z_cr, ws, self.D, self.stats, self.scale)


class LognormalMosaic(Statistics):
    '''Mosaic of isotropic Gaussian patches with a log-normal MSS of mean :func:`mss_isotropic`
    (times ``mean_factor``) and log standard deviation ``s``.'''

    def __init__(self, s, mean_factor=1., coef=COX_MUNK_ISO):
        self.s, self.mean_factor, self.coef = s, mean_factor, coef

    def pdf(self, z_up, z_cr, ws):
        return pdf_lognormal_mosaic(z_up ** 2 + z_cr ** 2, self.mean_factor * mss_isotropic(ws, self.coef), self.s)

    def variances(self, ws):
        m = self.mean_factor * mss_isotropic(ws, self.coef)
        return m / 2, m / 2


class Custom(Statistics):
    '''Any slope density: ``pdf(z_up, z_cr, ws)`` and ``variances(ws)`` given as functions.'''

    def __init__(self, pdf, variances):
        self._pdf, self._variances = pdf, variances

    def pdf(self, z_up, z_cr, ws):
        return self._pdf(z_up, z_cr, ws)

    def variances(self, ws):
        return self._variances(ws)
