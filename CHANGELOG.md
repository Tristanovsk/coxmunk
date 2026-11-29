# Changelog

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
