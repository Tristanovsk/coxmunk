# Changelog

## Unreleased

### Added
- `wind.retrieve_wind_speed_map(observed, geometries, ...)` (also `coxmunk.retrieve_wind_speed_map`): the
  retrieval of `retrieve_wind_speed` for all the pixels of an image together (`observed` of shape `(..., N, 3)`,
  `geometries` broadcast with it; `wazi`, `T`, `td`, `foam_reflectance`, `m` per direction or per pixel), 30 to
  40 times faster than a loop (1.3-1.8 instead of 47-68 ms per pixel with 14 directions). Gauss-Newton steps
  for all the pixels at once, limited to halve or double the wind, to the tolerances of `least_squares`;
  uncertainty bounds by the Illinois method. Same flags and winds within 1e-6 m/s where the cost function has
  one minimum; on 4200 simulated pixels, 21 ended in another minimum, 17 of them with a lower cost, and the
  errors on the true winds were the same. Pixels with a NaN measurement are flagged. Computed in blocks of
  `size` geometries (130 MB with the default).

### Changed
- `sun.glint_disk` with an array of solar zenith angles computes the directions of the disk points for all the
  geometries at once (`sun.sun_angles` takes an array of elevations) instead of one geometry at a time: 2.5-3
  times faster (35 instead of 90-100 us per geometry with `n_rings=2`), as fast as with one solar zenith angle.
  Results bit-identical. The docstring gives the memory (6 kB per geometry with `n_rings=2`) and points to
  `chunked` for large maps.
- `transmission.underwater_glint_disk` takes an array of solar zenith angles (it had to be a number), as
  `glint_disk`.
- `wind.equivalent_wind` refines the roots of all the geometries together (Illinois method, the tolerance of
  `brentq`) instead of one geometry at a time with `brentq`, and brackets them with `sunglint.intensity`:
  4-8 times faster (0.2-0.6 instead of 2.3-4.6 ms per geometry), 45 instead of 71 kB per geometry at peak;
  roots within 2e-12 m/s of the previous ones. A NaN glint gives NaN (an error before). The docstring gives the
  cost of the bracketing grid, which now takes 90 % of the time.

### Fixed
- Documentation build: `linkify-it-py` pinned below 3 in `docs/requirements.txt` (3.0 removed
  `LinkifyIt.pretest`, which `markdown-it-py` 4.4 calls, and the notebooks failed to parse).

## 1.13.0

### Added
- `coxmunk.chunks.chunked(func, *maps, size=CHUNK_SIZE, **kwargs)` (also `coxmunk.chunked`): runs a vectorized
  function (`sunglint`, `glint_uncertainty`, `glint_whitecap`...) on pieces of large maps and puts the outputs
  back together (arrays, tuples, lists, named tuples, trailing dimensions), with the same results as one call.
  On a million pixels the peak memory goes from about 300 to 110-120 bytes per pixel (mostly the outputs) with
  the default pieces of 2**18 pixels (about 80 MB), at the same speed or faster.
- `sunglint.intensity(ws, ...)`: the intensity of the glint, `sunglint(...)[0]` to rounding (below 1e-15), with the
  same arguments but `slope`. It keeps the terms of the geometry (Fresnel reflectance, facet tilt, slopes;
  32 bytes per geometry) for the next calls and skips the polarization: each call costs a quarter of `sunglint`.
- `coxmunk.sentinel2.TIME_OFFSETS`: acquisition time after B02 of the 13 MSI bands, ESA table of the inter-band
  delays (Binet et al., 2022, Table 2): B08 0.264 s, B03 0.527, B10 0.851, B04 1.005, B05 1.269, B11 1.468,
  B06 1.525, B07 1.790, B8A 2.055, B12 2.085, B01 2.314, B09 2.586.
- `coxmunk.sentinel2.BANDS`: B01, B05, B06, B07 and B8A (central wavelength and E0 of the S2A L1C metadata, Lref
  and SNR of Drusch et al. 2012, clear-water reflectance 0.015 in B01 and 0.0003 in B05), with their ozone
  optical thickness in `Atmosphere` (300 DU, gasabs averaged over the band); `tau` of all bands from
  `TIME_OFFSETS`. B09 and B10 (water vapour, cirrus) are not in `BANDS`: the atmosphere does not model them.
- Research notebook `glint_adjacency`: the sunglint reflected by the sea outside a pixel and scattered into the
  view, with a single-scattering kernel (Rayleigh and Henyey-Greenstein aerosol). It comes from the Sun side of the
  pixel, half of it from beyond 0.4 to 4 km; the slope statistics change it by 5 % at most; it exceeds the direct glint
  beyond a glint angle of 40-60°; read as a slope density it is flat with the facet tilt, so it is not the heavy tail
  of `heavy_tailed_slopes`. Also: a coast half-plane, the glint as a source of the radiative transfer (downwelling
  light 0.3-7 % of the skylight), and a SMART-G check (`data/glint_adjacency_smartg.py`, output
  `glint_adjacency_smartg.csv`): the kernel agrees within 1.6 % in single scattering; all orders multiply it by
  1.7-2.6 at 490 nm and 1.05-1.18 at 2190 nm; polarization adds 13-22 % at 490 nm and less than 3 % in the SWIR.
- Research notebook `glint_spectral_uncertainty`: the refractive index of water from 400 to 2500 nm
  (`water.refractive_index`, `'harmel2018'`) against Hale and Querry (1973), Segelstein (1981), Kedenburg et al.
  (2012) and Max and Chapados (2009): the models spread by 5e-4 at 665 nm to 6e-3 at 2200 nm, temperature (±5 °C)
  and salinity (±2 PSU) change it by less than 5e-4. In the glint this makes 0.4 % (B04) to 3.6 % (B12); a lake has
  3 % less glint than the sea, and the constant index 1.334 is off by -6 % (B01) to +21 % (B12). The ratio to the
  glint at 2200 nm is uncertain by 3.6-4.1 %, temperature and salinity cancel. `sunglint` against the direct glint of
  OSOAA at seven wavelengths from 443 to 2200 nm: within 1.2e-3 (95th percentile) in I, Q and U. Uncertainty budget
  per band: slope statistics and wind 12-100 % with the glint angle, index 1-4 %, transmittance 1-7 %, model 0.1 %.
  Data: `data/glint_spectral_osoaa.csv` and its extract script, index tables of refractiveindex.info (CC0).

### Changed
- Research notebook `sentinel2_swell_glint`: keeps its six bands (B02, B03, B04, B08, B11, B12).
- `sunglint` with arrays of angles on a flat sea (`tilt` 0, the default) skips the change of frame of the tilted
  plane, which ran for every pixel because `tilt` was broadcast to an array of zeros: the geometry is set up 15-20
  times faster (0.2 s instead of 2-4 s for a million pixels), and setting it up plus one glint 2-3 times faster.
  Results bit-identical.
- `uncertainty.glint_uncertainty` uses `sunglint.intensity`: 3.5-4 times faster (4 instead of 15-17 us per pixel)
  and a third less memory at peak; the results change by rounding (below 3e-15).
- `wind.retrieve_wind_speed` sets the geometry up once for all the evaluations of the cost function, and keeps
  its terms from one wind to the next (as `sunglint.intensity`, and for Q and U the ratios Q/I and U/I); with
  `components=('I',)` it computes the intensity alone. 1.7-2 times faster (e.g. 30 instead of 55 ms for 4
  directions, 60 instead of 110 ms for 200); the solution changes within the tolerance of the solver (below
  2e-7 m/s). `glint_whitecap` is unchanged (bit-identical).

## 1.12.0

### Added
- `wind.whitecap_coverage(ws, model=...)`: five coverage models, `COVERAGE_MODELS`, with the coefficients printed
  by Salisbury et al. (2013, Eqs. 1, 2 and 10): `'monahan1980'` (default, unchanged: ordinary least-squares fit
  2.95e-6 U^3.52), `'monahan1980_rbf'` (robust biweight fit 3.84e-6 U^3.41), `'callaghan2008'` (two cubic pieces,
  switched at 10.19 m/s where they are equal, `CALLAGHAN2008_SWITCH`; nil below 3.70 m/s) and the WindSat
  fractions `'salisbury2013_10ghz'` (4.6e-5 U^2.26) and `'salisbury2013_37ghz'` (3.97e-4 U^1.59).
  `glint_whitecap(..., coverage=...)` and `retrieve_wind_speed(..., coverage=...)` select one.
- Research notebook `whitecap_foam`: section "Coverage models" (the models agree within a factor of 2 from 10 to
  15 m/s, and differ by a factor of 70 at 5 m/s).

## 1.11.0

### Added
- `coxmunk.foam`: effective reflectance of the whitecap foam from 300 to 2500 nm, `foam_reflectance(wl)` =
  0.22 (Koepke 1984, visible) times the spectral factor `spectral_factor(wl, model)`, 1 at 550 nm:
  - `'dierssen2019'` (default): polynomial of Dierssen (2019, Figs. 3B and 4A; Eq. 7 of the paper has a sign typo,
    +8.66 x for -8.66 x) in log10 of the water absorption, with `water_absorption(wl)` from the imaginary index of
    Segelstein (1981) (new data file `water_k_segelstein1981.txt`, from the public-domain refractiveindex.info
    database): 0.90 at 665 nm, 0.64 at 865 nm, 0.13 at 1610 nm, 0.064 at 2190 nm;
  - `'frouin1996'`: the measurements of Frouin et al. (1996), constant from 440 to 650 nm and decreased by 40 %, 50 %
    and 85 % at 850, 1020 and 1650 nm (NaN above 1650 nm).
- `wind.glint_whitecap(..., wl=)`: foam reflectance of `coxmunk.foam` at the wavelength (scalar or one per
  geometry); `foam_reflectance` also accepts one value per geometry. Without `wl` or `foam_reflectance`, the foam
  reflectance is 0.13, as before.
- Research notebook `whitecap_foam`: foam spectrum of the two models at the Sentinel-2 bands, sign typo of Eq. 7
  of Dierssen (2019), whitecaps against glint with the wind and the azimuth, whitecaps left in the near infrared
  and the visible by a glint correction based on B12.

## 1.10.0

### Fixed
- Gram-Charlier slope density of the directional statistics `cm_dir` and `bh2006` (`sunglint`,
  `slopes.pdf_gram_charlier` and the classes and functions built on it, `transmission`), checked against Munk
  (2009, Eqs. 2, 3 and 9) and Cox and Munk (1956, Eq. 6.2-8):
  - the peakedness coefficients were on the wrong axes: the coefficients are given in the convention of Cox and
    Munk and Bréon and Henriot (first index: crosswind), but `c40` multiplied the polynomial of the slope along
    the wind and `c04` the crosswind one. Upwind and crosswind excess kurtosis are now 0.40 and 0.30 for `bh2006`
    (Munk 2009, Eq. 9), 0.23 and 0.40 for `cm_dir` (Cox and Munk 1956), instead of the reverse;
  - the `c30` skewness term had the wrong sign: `z_up` is the slope along the downwind direction (Munk's `x`), so
    that <xi^3> = -c30 = c03, negative with the wind; the mode of the slopes is now on the windward faces and the
    glitter pattern shifts downwind, as observed by Cox and Munk (it shifted upwind).
  The isotropic statistics (`cm_iso`, `cm_iso_t`, `cm_iso_mix`, the `s2_aeronet_2026` preset), the slope variances,
  the shadowing and the peakedness of Chapron et al. (`peakedness_gram_charlier`) are unchanged; the density
  averaged over the azimuth (`pdf_gram_charlier_azimuth_mean`) changes by less than 1.5 % (the skewness averages
  out, the peakedness moves between axes of different variances). The `cm_dir` and `bh2006` glint changes
  mostly through the skewness: where the glint exceeds half its maximum (SZA 20-65 deg, VZA 0-60 deg), by
  -10 to +12 % at 7 m/s and -26 to +23 % at 12 m/s depending on the wind direction, by less than 4 % (`bh2006`)
  or 7 % (`cm_dir`) at 3 m/s; more in the wings. The brightest point of the principal plane at SZA 30 deg and
  7 m/s moves by 3.5 deg of VZA, downwind.

### Added
- Tests of the convention: `pdf_gram_charlier` against Munk (2009) Eq. 2 with his Eq. 9 values and against Cox and
  Munk (1956) Eq. 6.2-8, the moments (Munk 2009, Eq. 3), the density of `sunglint` against `pdf_gram_charlier`, and
  the downwind shift of the glitter. The regression test against 1.3.1 rescales the 1.3.1 values of `cm_dir` and
  `bh2006` by the ratio of the two densities.

## 1.9.1

### Changed
- Docstrings of `coxmunk.uncertainty`, `coxmunk.water` and `coxmunk.sentinel2`: cross-references with the full
  names (`~coxmunk.uncertainty.GLINT_FLAGS`...), so that they resolve by intersphinx in the documentation of the
  packages that re-export these functions (radcalnet_oc).

## 1.9.0

### Added
- Water attenuation in the wave focusing: `transmission.refracted_irradiance_2d` takes `absorption`,
  `scattering`, `bb_ratio` and `theta0` (absorption and backscattering along each ray, small-angle forward
  scattering as a modulation transfer function); `transmission.water_mtf` (MTF of the water with the phase
  function of Wells 1973); research notebook `wave_focusing_water` (flicker against depth in clear, coastal and
  turbid waters).
- `coxmunk.uncertainty`, moved from radcalnet_oc: `glint_uncertainty` (half range of the glint of a set of plausible
  slope statistics, `GLINT_ENSEMBLE`, at the wind and at the wind ± `WIND_UNC`; vectorized over the geometries and
  the wind), `glint_flags` (bitmask `GLINT_FLAGS`: cumulative glint levels relative to the total reflectance, near-
  specular geometry), `glint_uncertain` (bands whose glint uncertainty exceeds 5 % of the total reflectance), and the
  CF attributes of the flags (`flag_attrs`, `uncertain_attrs`); `ensemble_names`. radcalnet_oc uses them.
- `coxmunk.water.refractive_index`: refractive index of sea water from 300 to 2500 nm, with the temperature and the
  salinity (composite of Harmel et al. 2018: Quan and Fry 1995, Kedenburg et al. 2012, Max and Chapados 2009, as
  in mie_perso), to pass as `m` to `sunglint` in the SWIR (1.300 at 2190 nm: Fresnel reflectance 17 % lower than
  with the default 1.334). The Max and Chapados table is shipped in `coxmunk/data`.

### Changed
- `coxmunk.sentinel2`: the glint (`Scene.glint`, `Scene.simulate_band`) and the Fresnel-reflected paths of
  `Atmosphere` use the refractive index of the water in each band (`sentinel2.band_index`, from
  `water.refractive_index`: 1.343 in B02 to 1.299 in B12) instead of 1.334: the B12 glint is about 17 % lower,
  B02 about 5 % higher. Give `m` in the band constants to set the index of a band (`m=1.334` for the former
  results).
- `refracted_irradiance_2d(..., ray_noise=True)` returns the noise variance for each depth (an array).

## 1.8.0

### Added
- Wave focusing on a 2-D sea: `transmission.refracted_irradiance_2d` (ray tracing under a surface
  $\eta(x, y)$, any Sun azimuth, with an estimate of the ray-counting noise) and `transmission.ShortWaveSea`
  (random short-crested sea with the Cox-Munk slope variances along and across the wind, evolving in time,
  Fourier interpolation onto finer ray grids); research notebook `wave_focusing_2d` (point caustics, flicker
  against depth and detector size compared with the 1-D sea, bright flashes, size of the caustic cells,
  flicker spectrum).

## 1.7.0

### Added
- `coxmunk.transmission`: the sunglint in transmission, seen by an observer under water looking up
  (`underwater_sunglint`, rough-dielectric microfacet model of Walter et al. 2007 with the slope statistics,
  presets, wind direction and shadowing of `sunglint`; Fresnel transmission matrix and polarization; solar
  disk; mean slope of a swell), with the transmitted fraction of the direct sunlight computed over the
  directions and, as a check, over the slopes.
- Tutorial `transmission_basics` and research notebook `underwater_sun_glitter` (slope tail, solar disk and
  the edge of Snell's window, swell, wave focusing).
- Looking down: `transmission.transmitted_upwelling`, the radiance above the rough surface of an upwelling
  radiance just below it (any angular distribution, with the polarization added by the interface), by the
  reciprocity of the transmission function; tutorial `transmission_looking_down` (rough against flat-surface
  factor $(1-\rho)/m^2$, light from beyond the critical angle, anisotropic upwelling radiance, polarization).
- Wave focusing: `transmission.refracted_irradiance_1d`, the irradiance under a 1-D wavy surface by ray
  tracing (caustics); research notebook `wave_focusing` (focal depth of a wave, flicker against depth, detector
  size and solar disk, flicker spectrum).

## 1.6.0

### Added
- Named slope-statistics presets, `sunglint(...).sunglint(preset=...)` and `coxmunk.slopes.PRESETS`:
  `'s2_aeronet_2026'` is the heavy-tailed mixture fitted on Sentinel-2 matchups (core MSS
  0.003 + 0.0035 U, 10% of wide slopes of MSS 0.08). The defaults are unchanged.
- `wind.glint_whitecap` and `wind.retrieve_wind_speed` accept every statistics of `sunglint`, with
  their parameters (`nu`, `f_tail`, `sigma2_tail`, `sigma2_coef`, `preset`) and the statistics
  objects of `coxmunk.slopes`.

### Changed
- The wind forward model (`glint_whitecap`) and `glint_directions` compute all the viewing
  directions in one vectorized call: a retrieval over 14 directions is about 3 times faster, with
  the same result.
- GitHub workflows: actions updated to their Node.js 24 versions (`checkout@v7`,
  `setup-python@v7`, `upload-artifact@v7`, `download-artifact@v8`).
- `heavy_tailed_slopes` tutorial: the retuned mixture is the `'s2_aeronet_2026'` preset.

## 1.5.0

The functions written in the tutorials are now in the package, and the tutorials call them.

### Added
- `coxmunk.slopes`: slope densities (Gaussian, Student t, mixture, log-normal mosaic, compound
  Gamma of Chapron et al. 2000, Gram-Charlier and its azimuthal mean), mean square slopes,
  kurtosis and peakedness, brightness-to-MSS transfer function.
- Statistics objects (`slopes.GramCharlier`, `Compound`, `LognormalMosaic`, `Custom`) accepted by
  `sunglint(...).sunglint(stats=...)`: the glint with any slope distribution, with the Fresnel term,
  facet tilt and shadowing of the package. The names (`'cm_iso'`, `'bh2006'`...) are unchanged.
- `coxmunk.geometry`: glint angle, facet tilt, specular slopes, principal-plane scans.
- `coxmunk.wind.equivalent_wind`: wind for which a statistics reproduces a glint, geometry by geometry.
- `coxmunk.sun`: limb-darkened solar disk and the glint of the disk (`glint_disk`).
- `coxmunk.kumatage`: observer above a flat or curved sea (`sea_point`, `horizon_dip`), Stokes image
  of the glitter path in one call (`deck_view`, with a wind that can depend on the distance and the
  solar disk), width of the path.
- `coxmunk.surface`: swell spectra (Gaussian, JONSWAP), `SwellField`, glint over a surface tilted by
  resolved slopes in satellite conventions (`glint_reflectance`, `glint_tilt_gradient`,
  `glint_tilt_table`), small-tilt approximation (`glint_slope_shift`), swell rays and energy across a
  current jet.
- `coxmunk.sentinel2` (experimental): MSI viewing geometry with detectors and band time lags,
  single-scattering atmosphere, scene simulation with MTF, noise and L1C digital numbers,
  cross-spectrum analysis of the swell.
- `sunglint.local_wind_azimuth`: the wind direction projected into a tilted plane.
- Tests of all the new modules (`tests/test_slopes.py`, `tests/test_modules.py`).

### Changed
- All the tutorials call the package instead of their own copies of the equations; their printed
  results are unchanged. The research tutorials open with their key results and end with
  perspectives.
- API reference: the new modules.

## 1.4.0

### Added
- `sunglint` is vectorized: the angles (`sza`, `vza`, `azi`), the tilt of the reference
  plane (`tilt`, `tilt_azi`), the wind speed `ws` and direction `wazi` can all be numpy
  arrays that broadcast together, and the outputs are then arrays. A 1000 x 1000 image
  takes about 1-2 s in one call, instead of 2-8 min with one call per pixel. With
  numbers only, the outputs are numbers, as before.
- `wind_ref='global'` in `sunglint.sunglint`: for a tilted plane, `wazi` is the horizontal
  wind direction, projected into the plane by the package. The default, `'local'`,
  keeps the previous meaning (`wazi` counted in the plane).
- Unknown `stats`, `wind_ref` or `pol_ref` raise a `ValueError`.
- Regression test against the outputs of the scalar implementation of 1.3.1
  (`tests/data/reference_1.3.1.npz`: 29 statistics and wind cases x 252 geometries x
  3 tilts, with and without shadowing): equal to round-off (below 1e-12 of the glint).

### Changed
- The package depends on numpy and scipy only. The plots (`coxmunk.plot`) and the
  `coxmunk` command need `pip install "coxmunk[plot]"`; pandas, xarray and netCDF4 are no
  longer installed.
- `fresnel` and `Lambda` accept arrays; `fresnel` returns an array of shape
  `(4, 4) + numpy.shape(angle)`.
- A single call with numbers takes about 1.5 times longer than in 1.3 (about 0.2 ms
  without tilt): for many geometries, pass arrays instead of looping.
- Research notebooks: the Sentinel-2 swell notebook and the tilted-plane notebook call
  the package on arrays instead of their own copies of the equations.

## 1.3.1

### Changed
- `import coxmunk` no longer imports matplotlib, cmocean and docopt: `coxmunk.plot`
  is loaded on first use. The computations (`sunglint`, the wind functions) only
  need numpy and scipy.
- New optional dependency group `plot` (`pip install "coxmunk[plot]"`). The plotting
  libraries stay in the main dependencies in 1.3.x; from 1.4.0 the core will
  depend on numpy and scipy only.

### Removed
- Scripts moved out of the package to `examples/`: `coxmunk/test.py` is now
  `examples/sunglint_grid.py`, `coxmunk/cox_munk_validate.py` is now
  `examples/validate_polar_plots.py`.
- `coxmunk/cox_munk_sunglint.f90`, unused (still in the git history).

### Added
- Tests of the Fresnel matrix against the textbook reflectances, and of the
  import without the plotting libraries (`tests/test_core.py`).

## 1.3.0

### Added
- Heavy-tailed isotropic slope statistics in `sunglint`, fitted on Sentinel-2 L1C
  matchups at AERONET-OC platforms (Harmel, 2026):
  - `stats='cm_iso_t'`: 2-D Student t with the Cox-Munk mean square slope and
    `nu` degrees of freedom (default 7);
  - `stats='cm_iso_mix'`: Cox-Munk Gaussian plus a fraction `f_tail` of wide
    slopes of mean square slope `sigma2_tail` (defaults 0.05 and 0.12).
- `sigma2_coef=(s0, s1)` to change the coefficients of the isotropic
  mean square slope, `s0 + s1 * U`.
- The `coxmunk` command accepts `--stats cm_iso_t` and `--stats cm_iso_mix`.
- Research notebooks in the documentation: glitter models of roughness, slicks,
  eddies and swell; a simulated Sentinel-2 L1C image of swell in sun glint;
  heavy-tailed slope statistics of the Sentinel-2 matchups, checked against the
  sunglint retrieved by GRSprocessor on 593 scenes at 7 AERONET-OC sites.
- Tests of the heavy-tailed statistics (`tests/test_heavy_tail.py`).

### Unchanged
- The default statistics and all results of `cm_iso`, `cm_dir` and `bh2006`.

## 1.2.2

- README badges, conda and pip installation, Installation page in the docs.
