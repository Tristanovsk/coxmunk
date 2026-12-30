# coding=utf-8
r'''
Sea surface wind speed from multidirectional and polarized sunglint.

Implementation of the forward model and of the inverse method of
[HarmelChami2012]_, and of the sunglint direction test of [HarmelChami2013]_.

The sunglint and whitecap contribution to the signal is modelled as

.. math::

    \mathbf{S}_{g+wc} = (1 - f_f)\, T\, \mathbf{S}_g + f_f\, t_d\, \mathbf{S}_{wc}

where :math:`\mathbf{S}_g` is the Cox-Munk sunglint Stokes vector
(:class:`coxmunk.coxmunk.sunglint`), :math:`T` and :math:`t_d` are the direct
and diffuse atmospheric transmittances, :math:`f_f` is the whitecap coverage
(:func:`whitecap_coverage`) and :math:`\mathbf{S}_{wc} = [R_{wc}, 0, 0]` is the
unpolarized foam reflectance (:func:`coxmunk.foam.foam_reflectance`).

The wind speed :math:`x` is retrieved by minimizing

.. math::

    \chi^2(x) = \left\| \mathbf{S}^*_{g+wc} - \mathbf{S}_{g+wc}(x) \right\|^2

over all the viewing directions with the Levenberg-Marquardt method
(:func:`retrieve_wind_speed`).

References
----------
.. [HarmelChami2012] Harmel, T. and Chami, M. (2012). Determination of sea surface wind
   speed using the polarimetric and multidirectional properties of satellite
   measurements in visible bands. *Geophys. Res. Lett.*, 39, L19611,
   doi:10.1029/2012GL053508.
.. [HarmelChami2013] Harmel, T. and Chami, M. (2013). Estimation of the sunglint
   radiance field from optical satellite imagery over open ocean: multidirectional
   approach and polarization aspects. *J. Geophys. Res. Oceans*, 118,
   doi:10.1029/2012JC008221.
.. [Monahan1980] Monahan, E. C. and O'Muircheartaigh, I. (1980). Optimal power-law
   description of oceanic whitecap coverage dependence on wind speed.
   *J. Phys. Oceanogr.*, 10, 2094-2099.
.. [Callaghan2008] Callaghan, A., de Leeuw, G., Cohen, L. and O'Dowd, C. D. (2008). Relationship of oceanic
   whitecap coverage to wind speed and wind history. *Geophys. Res. Lett.*, 35, L23609,
   doi:10.1029/2008GL036165.
.. [Salisbury2013] Salisbury, D. J., Anguelova, M. D. and Brooks, I. M. (2013). On the variability of whitecap
   fraction using satellite-based observations. *J. Geophys. Res. Oceans*, 118, 6201-6222,
   doi:10.1002/2013JC008797.
'''
from collections import namedtuple

import numpy as np
from scipy import optimize

from .coxmunk import sunglint
from .foam import foam_reflectance as _foam_reflectance

#: Stokes components that can be used in the retrieval
COMPONENTS = ('I', 'Q', 'U')

WindRetrieval = namedtuple('WindRetrieval', ['ws', 'sigma', 'flag', 'cost'])
WindRetrieval.__doc__ = 'Result of :func:`retrieve_wind_speed`.'
WindRetrieval.ws.__doc__ = 'Retrieved wind speed (m/s), NaN if the pixel is flagged.'
WindRetrieval.sigma.__doc__ = 'Uncertainty on the wind speed (m/s), see :func:`retrieve_wind_speed`.'
WindRetrieval.flag.__doc__ = 'True when the measurements are not informative on wind speed.'
WindRetrieval.cost.__doc__ = 'Value of the cost function at the solution.'


#: whitecap coverage models of :func:`whitecap_coverage`
COVERAGE_MODELS = ('monahan1980', 'monahan1980_rbf', 'callaghan2008', 'salisbury2013_10ghz', 'salisbury2013_37ghz')
#: wind speed (m/s) where the two pieces of [Callaghan2008]_ are equal, in their overlap (9.25--11.25 m/s)
CALLAGHAN2008_SWITCH = (3.70 * (3.18e-5 / 4.82e-6) ** (1 / 3) + 1.98) / ((3.18e-5 / 4.82e-6) ** (1 / 3) - 1)


def whitecap_coverage(ws, model='monahan1980'):
    r'''
    Fraction of the sea surface covered by whitecaps, as a function of the 10 m wind speed :math:`U`.

    * ``'monahan1980'`` (default): ordinary least-squares fit of [Monahan1980]_ to the photographic data of Monahan
      (1971) and Toba and Chaen (1973), the coverage of the ocean color atmospheric corrections (with the effective
      foam reflectance 0.22, :mod:`coxmunk.foam`):

      .. math::

          f_f = 2.95\times10^{-6}\, U^{3.52}

    * ``'monahan1980_rbf'``: robust biweight fit of the same paper, :math:`3.84\times10^{-6}\, U^{3.41}` (from 6 %
      below to 15 % above the default between 3 and 20 m/s, equal at 11 m/s; highest wind of the data 16.6 m/s);
    * ``'callaghan2008'``: total whitecap coverage (active and residual foam) of [Callaghan2008]_ from video images in
      the North East Atlantic, :math:`3.18\times10^{-5} (U - 3.70)^3` for :math:`3.70 < U \le 11.25` and
      :math:`4.82\times10^{-6} (U + 1.98)^3` for :math:`9.25 < U \le 23.09` m/s; the pieces overlap and are switched
      where they are equal, 10.19 m/s (:data:`CALLAGHAN2008_SWITCH`); 0 below 3.70 m/s. It gives less foam than
      [Monahan1980]_ at all winds: 8 % of it at 5 m/s, 81 % at 10 m/s, 58 % at 15 m/s;
    * ``'salisbury2013_10ghz'`` and ``'salisbury2013_37ghz'``: whitecap fraction from the brightness temperature of
      the WindSat radiometer at 10 and 37 GHz [Salisbury2013]_ (global, 2006, QuikSCAT wind),
      :math:`4.6\times10^{-5}\, U^{2.26}` and :math:`3.97\times10^{-4}\, U^{1.59}` for :math:`2 < U \le 20` m/s.
      The 10 GHz channel senses mostly the thick foam of the active breaking (stage A), the 37 GHz channel also the
      thin residual foam (stage B). Both grow more slowly with the wind than the photographic fits: more foam than
      ``'monahan1980'`` below 8.8 m/s (10 GHz) and 12.7 m/s (37 GHz), less above.

    The coefficients are those printed in [Salisbury2013]_ (Eqs. 1, 2 and 10, in percent there), divided by 100.
    The models differ most at low wind (at 5 m/s, from :math:`7\times10^{-5}` for ``'callaghan2008'`` to
    :math:`5\times10^{-3}` for ``'salisbury2013_37ghz'``); the scatter of the measurements at a given wind is of the
    order of the coverage itself [GordonWang1994]_, from the wave age, the fetch, the water temperature and the
    surfactants [Salisbury2013]_. The effective reflectance 0.22 of [Koepke1984]_ goes with the photographic coverage
    (``'monahan1980'``); the microwave fractions count foam of a different thickness and are not directly the optical
    coverage.

    Parameters
    ----------
    ws : float or array_like
        Wind speed :math:`U` at 10 m (m/s).
    model : str, optional
        Coverage model, one of :data:`COVERAGE_MODELS`.

    Returns
    -------
    float or numpy.ndarray
        Whitecap coverage :math:`f_f` (between 0 and 1).
    '''
    u = np.abs(np.asarray(ws, dtype=float))
    if model == 'monahan1980':
        f = 2.95e-6 * u ** 3.52
    elif model == 'monahan1980_rbf':
        f = 3.84e-6 * u ** 3.41
    elif model == 'callaghan2008':
        f = np.where(u <= CALLAGHAN2008_SWITCH, 3.18e-5 * np.clip(u - 3.70, 0, None) ** 3,
                     4.82e-6 * (u + 1.98) ** 3)
    elif model == 'salisbury2013_10ghz':
        f = 4.6e-5 * u ** 2.26
    elif model == 'salisbury2013_37ghz':
        f = 3.97e-4 * u ** 1.59
    else:
        raise ValueError(f'unknown whitecap coverage model {model!r}, available: {COVERAGE_MODELS}')
    return np.clip(f, 0, 1)[()]


def _as_geometries(geometries):
    geometries = np.atleast_2d(np.asarray(geometries, dtype=float))
    if geometries.shape[-1] != 3:
        raise ValueError('geometries must be of shape (N, 3): (sza, vza, azi) in degrees')
    return geometries


def glint_whitecap(geometries, ws, wazi=0, stats='bh2006', shadow=True,
                   T=1., td=1., foam_reflectance=None, m=1.334, wl=None, coverage='monahan1980', **stats_kwargs):
    r'''
    Sunglint plus whitecap Stokes vector for a set of viewing geometries.

    .. math::

        \mathbf{S}_{g+wc} = (1 - f_f)\, T\, \mathbf{S}_g + f_f\, t_d\, \mathbf{S}_{wc}

    Parameters
    ----------
    geometries : array_like
        Viewing geometries, shape ``(N, 3)``: solar zenith, viewing zenith and
        relative azimuth angles in degrees (see :class:`coxmunk.coxmunk.sunglint`).
    ws : float
        Wind speed (m/s).
    wazi : float, optional
        Wind azimuth (deg), see :meth:`coxmunk.coxmunk.sunglint.sunglint`.
    stats : str or object, optional
        Wave slope statistics, as in :meth:`coxmunk.coxmunk.sunglint.sunglint` (including the
        heavy-tailed ``'cm_iso_t'``, ``'cm_iso_mix'`` and the objects of :mod:`coxmunk.slopes`).
    shadow : bool, optional
        Apply the shadowing correction.
    T, td : float or array_like, optional
        Direct and diffuse atmospheric transmittances (scalar or one value per
        geometry). Default 1 (no atmosphere).
    foam_reflectance : float or array_like, optional
        Effective reflectance of the foam :math:`R_{wc}`, assumed unpolarized (scalar or one value per
        geometry). Default: :func:`coxmunk.foam.foam_reflectance` at ``wl`` when ``wl`` is given, else 0.13
        (typical of 865 nm).
    m : float, optional
        Refractive index of water.
    wl : float or array_like, optional
        Wavelength (nm, scalar or one value per geometry), used only for the default foam reflectance; the
        refractive index ``m`` is not changed (see :func:`coxmunk.water.refractive_index`).
    coverage : str, optional
        Whitecap coverage model of :func:`whitecap_coverage` (default ``'monahan1980'``).
    **stats_kwargs
        Parameters of the statistics passed to :meth:`coxmunk.coxmunk.sunglint.sunglint` (``nu``,
        ``f_tail``, ``sigma2_tail``, ``sigma2_coef``, ``preset``).

    Returns
    -------
    numpy.ndarray
        Stokes parameters :math:`[I, Q, U]` in reflectance units, shape ``(N, 3)``.
    '''
    return _forward_model(geometries, wazi=wazi, stats=stats, shadow=shadow, T=T, td=td,
                          foam_reflectance=foam_reflectance, m=m, wl=wl, coverage=coverage, **stats_kwargs)(ws)


def _forward_model(geometries, kept=False, intensity=False, wazi=0, stats='bh2006', shadow=True, T=1., td=1.,
                   foam_reflectance=None, m=1.334, wl=None, coverage='monahan1980', **stats_kwargs):
    ''':func:`glint_whitecap` as a function of the wind speed alone, with the geometry (the
    :class:`~coxmunk.coxmunk.sunglint` object), the foam reflectance and the transmittances set up once. With
    ``kept``, for the repeated calls of :func:`retrieve_wind_speed`, the terms of the geometry are also kept from
    one wind to the next (:meth:`~coxmunk.coxmunk.sunglint.intensity`; equal to :meth:`sunglint` to rounding),
    and with ``intensity`` only the column :math:`I` is computed (shape ``(N, 1)``).'''
    geometries = _as_geometries(geometries)
    g = sunglint(*geometries.T, m=m)   # all geometries in one call
    if foam_reflectance is None:
        foam_reflectance = 0.13 if wl is None else _foam_reflectance(wl)
    Rwc = np.reshape(foam_reflectance, (-1, 1)) if np.ndim(foam_reflectance) else foam_reflectance
    intensity = kept and intensity
    Swc = Rwc * (np.array([1.]) if intensity else np.array([1., 0., 0.]))
    T = np.reshape(T, (-1, 1)) if np.ndim(T) else T
    td = np.reshape(td, (-1, 1)) if np.ndim(td) else td

    def model(ws):
        # floor avoids null slope variances for some statistics at ws = 0
        ws = max(abs(ws), 1e-2)
        if kept:
            Sg = np.stack(g._kept_glint(ws, wazi, stats=stats, shadow=shadow, polarized=not intensity,
                                        **stats_kwargs), axis=-1)
        else:
            Sg = np.stack(g.sunglint(ws, wazi, stats=stats, shadow=shadow, **stats_kwargs)[:3], axis=-1)
        ff = whitecap_coverage(ws, coverage)
        return (1 - ff) * T * Sg + ff * td * Swc
    return model


def retrieve_wind_speed(observed, geometries, components=COMPONENTS, first_guesses=(1., 6., 12.),
                        epsilon=0.05, ws_max=30., **kwargs):
    r'''
    Retrieve the wind speed from multidirectional (polarized) sunglint
    measurements [HarmelChami2012]_.

    The cost function

    .. math::

        \chi^2(x) = \left\| \mathbf{S}^*_{g+wc} - \mathbf{S}_{g+wc}(x) \right\|^2

    is minimized with the Levenberg-Marquardt method, using the Stokes
    parameters listed in ``components`` for all the viewing directions.

    **Initialization.** The inversion is first run from each of the
    ``first_guesses`` (1, 6 and 12 m/s by default). If none of the solutions
    departs from its first guess, the measurements are not informative on wind
    speed and the pixel is flagged. Otherwise, the final inversion starts from
    the mean of the solutions.

    **Uncertainty.** The uncertainty :math:`\sigma` is the largest departure from
    the solution :math:`x` for which the cost function stays within a fraction
    :math:`\varepsilon` of its minimum:

    .. math::

        |x - x'| \le \sigma \quad \text{for} \quad \chi^2(x') \le (1 + \varepsilon)\,\chi^2(x)

    Parameters
    ----------
    observed : array_like
        Measured sunglint plus whitecap Stokes parameters, shape ``(N, 3)``
        (:math:`I, Q, U` in reflectance units), one row per geometry.
    geometries : array_like
        Viewing geometries, shape ``(N, 3)``, see :func:`glint_whitecap`.
    components : sequence of {'I', 'Q', 'U'}, optional
        Stokes parameters used in the cost function. Use ``('I',)`` for a
        radiance-only retrieval.
    first_guesses : sequence of float, optional
        Starting wind speeds (m/s).
    epsilon : float, optional
        Tolerance :math:`\varepsilon` on the cost function for the uncertainty
        (default 5 %).
    ws_max : float, optional
        Upper limit (m/s) of the search for the uncertainty bounds.
    **kwargs
        Passed to :func:`glint_whitecap` (``wazi``, ``stats``, ``shadow``,
        ``T``, ``td``, ``foam_reflectance``, ``m``, ``wl``, ``coverage``, and the parameters of the statistics such as
        ``preset``).

    Returns
    -------
    WindRetrieval
        Named tuple ``(ws, sigma, flag, cost)``.

    Notes
    -----
    The wind direction is not retrieved: it is an input of the forward model
    (``wazi``), as the sunglint pattern is ambiguous with respect to the wind
    azimuth [HarmelChami2012]_.

    For noise-free synthetic measurements, the cost function is null at the
    solution and the uncertainty is zero.
    '''
    geometries = _as_geometries(geometries)
    observed = np.atleast_2d(np.asarray(observed, dtype=float))
    idx = [COMPONENTS.index(c) for c in components]
    obs = observed[:, idx].ravel()
    # geometry set up once for all the evaluations of the cost function; intensity alone when only I is used
    intensity = idx == [0] * len(idx)
    model = _forward_model(geometries, kept=True, intensity=intensity, **kwargs)
    cols = [0] * len(idx) if intensity else idx

    def residuals(x):
        return model(x[0])[:, cols].ravel() - obs

    def cost(x):
        return np.sum(residuals([x]) ** 2)

    def solve(x0):
        res = optimize.least_squares(residuals, [x0], method='lm')
        return abs(res.x[0])

    solutions = np.array([solve(x0) for x0 in first_guesses])
    if np.all(np.abs(solutions - np.asarray(first_guesses)) < 1e-3):
        return WindRetrieval(np.nan, np.nan, True, np.nan)

    ws = solve(solutions.mean())
    chi2 = cost(ws)

    # uncertainty: distance to the points where chi2 = (1 + epsilon) * chi2_min
    level = (1 + epsilon) * chi2

    def excess(x):
        return cost(x) - level

    # excess(ws) = -epsilon * chi2 <= 0: search the crossing on each side of the solution
    sigma = 0.
    for bound in (1e-2, ws + ws_max):
        if bound == ws:
            continue
        if excess(bound) <= 0:
            # the cost function never exceeds the tolerance on this side
            sigma = np.inf
            break
        x_eps = optimize.brentq(excess, min(ws, bound), max(ws, bound), xtol=1e-4)
        sigma = max(sigma, abs(x_eps - ws))
    return WindRetrieval(ws, sigma, False, chi2)


def glint_directions(geometries, ws, dws=1., noise=4e-4, **kwargs):
    r'''
    Viewing directions that can be contaminated by sunglint [HarmelChami2013]_.

    A direction is considered free of sunglint when the Cox-Munk sunglint
    normalized radiance computed for the wind speed :math:`U - \Delta U` and
    :math:`U + \Delta U` is below the radiometric noise of the sensor. The
    margin :math:`\Delta U` (1 m/s) accounts for the typical uncertainty of
    ancillary wind speed data.

    The normalized radiance is :math:`\pi L / F_0 = \mu_s\, I`, with :math:`I`
    the glint reflectance computed by :class:`coxmunk.coxmunk.sunglint`.

    Parameters
    ----------
    geometries : array_like
        Viewing geometries, shape ``(N, 3)``, see :func:`glint_whitecap`.
    ws : float
        Ancillary wind speed (m/s).
    dws : float, optional
        Wind speed uncertainty :math:`\Delta U` (m/s).
    noise : float, optional
        Noise equivalent normalized radiance of the sensor (default 4e-4,
        PARASOL).
    **kwargs
        Passed to :meth:`coxmunk.coxmunk.sunglint.sunglint` (``wazi``,
        ``stats``, ``shadow``).

    Returns
    -------
    numpy.ndarray of bool
        True for the directions potentially contaminated by sunglint, shape ``(N,)``.
    '''
    geometries = _as_geometries(geometries)
    mu_s = np.cos(np.radians(geometries[:, 0]))
    glint = np.zeros(len(geometries), dtype=bool)
    for u in (max(ws - dws, 1e-2), ws + dws):
        I = sunglint(*geometries.T).sunglint(u, **kwargs)[0]
        glint |= mu_s * I > noise
    return glint


def equivalent_wind(glint, sza, vza, azi, stats='cm_iso', near=None, ws_grid=np.linspace(0.05, 40, 800),
                    **kwargs):
    r'''
    Wind speed for which the glint reflectance :math:`I` of ``stats`` equals ``glint``, geometry by
    geometry.

    The glint of a fixed geometry is not monotonic in the wind (it decreases near the specular
    direction and increases far from it), so the equation can have several roots. They are bracketed
    on ``ws_grid`` (one vectorized call of :meth:`~coxmunk.coxmunk.sunglint.intensity` for all the
    geometries) and refined together, all the brackets of all the geometries at once, with the Illinois
    method (regula falsi with halving, which keeps the root bracketed) to the tolerance of
    :func:`scipy.optimize.brentq`; the root closest to ``near`` (default: the smallest) is returned, NaN
    when there is none (or when ``glint`` is NaN).

    The bracketing takes most of the time and memory, in proportion to the length of ``ws_grid``: about
    0.2-0.6 ms and 45 kB per geometry with the default grid of 800 winds (compute large maps in pieces with
    :func:`coxmunk.chunks.chunked`). A coarser grid is faster but can miss two roots closer than its step.

    Applied to a glint computed with another statistics, it gives the wind that a retrieval with
    ``stats`` would find, e.g. a Gaussian retrieval over a sea with a heavy tail.

    Parameters
    ----------
    glint : float or array_like
        Glint reflectance :math:`I`.
    sza, vza, azi : float or array_like
        Geometry (deg), as in :class:`~coxmunk.coxmunk.sunglint`; broadcast with ``glint``.
    stats : str or object, optional
        Slope statistics of the retrieval.
    near : float or array_like, optional
        Root selection: the root closest to ``near``.
    ws_grid : array_like, optional
        Wind speeds (m/s) used to bracket the roots.
    **kwargs
        Other arguments of :meth:`~coxmunk.coxmunk.sunglint.intensity` (``wazi``, ``shadow``...), the same
        for all the geometries.

    Returns
    -------
    float or numpy.ndarray
        Equivalent wind speed (m/s).
    '''
    glint, sza, vza, azi = np.broadcast_arrays(*(np.asarray(a, dtype=float) for a in (glint, sza, vza, azi)))
    shape = glint.shape
    near = np.broadcast_to(np.nan if near is None else np.asarray(near, dtype=float), shape).ravel()
    ws_grid = np.asarray(ws_grid, dtype=float)
    glint, sza, vza, azi = (a.ravel() for a in (glint, sza, vza, azi))
    d = sunglint(sza[:, None], vza[:, None], azi[:, None]).intensity(ws_grid, stats=stats, **kwargs) - glint[:, None]
    # brackets: sign changes between two winds of the grid (a glint equal to the grid value counts on both sides)
    sd = np.sign(d)
    pix, k = np.nonzero((sd[:, :-1] != sd[:, 1:]) & ~np.isnan(d[:, :-1]) & ~np.isnan(d[:, 1:]))
    out = np.full(glint.shape, np.nan)
    if len(pix):
        g = sunglint(sza[pix], vza[pix], azi[pix])   # one geometry per bracket, its terms kept between iterations
        g0 = glint[pix]
        roots = _illinois(lambda u: g.intensity(u, stats=stats, **kwargs) - g0,
                          ws_grid[k], ws_grid[k + 1], d[pix, k], d[pix, k + 1])
        # per geometry, the root closest to near (the smallest without near; ties: the smallest)
        key = np.where(np.isnan(near[pix]), roots, np.abs(roots - near[pix]))
        order = np.lexsort((roots, key, pix))
        p = pix[order]
        first = np.r_[True, p[1:] != p[:-1]]
        out[p[first]] = roots[order][first]
    return out.reshape(shape)[()]


def _illinois(f, a, b, fa, fb, xtol=2e-12, rtol=4 * np.finfo(float).eps, maxiter=100):
    '''Roots of the vectorized ``f`` in the brackets [a, b] (fa, fb of opposite signs or null), all together:
    regula falsi with the Illinois modification (the value at the end point kept twice is halved). The
    tolerance is that of :func:`scipy.optimize.brentq`: ``|b - a| <= xtol + rtol |b|``.'''
    a, b, fa, fb = (np.array(x, dtype=float) for x in (a, b, fa, fb))
    b = np.where(fa == 0, a, b)   # a root on the grid
    done = (fa == 0) | (fb == 0)
    with np.errstate(all='ignore'):   # brackets already done give 0/0 below, then are left unchanged
        for _ in range(maxiter):
            act = ~done
            if not act.any():
                break
            c = b - fb * (b - a) / (fb - fa)
            fc = f(c)
            same = np.sign(fc) == np.sign(fb)
            a, fa = np.where(act & ~same, b, a), np.where(act, np.where(same, fa / 2, fb), fa)
            b, fb = np.where(act, c, b), np.where(act, fc, fb)
            done |= act & ((fc == 0) | (np.abs(b - a) <= xtol + rtol * np.abs(b)))
    return b
