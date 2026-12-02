"""Reference outputs of the scalar implementation of ``sunglint`` (coxmunk 1.3.1).

Run once with coxmunk 1.3.1 to produce ``reference_1.3.1.npz``; ``tests/test_vectorized.py`` checks that the
vectorized implementation (1.4.0) reproduces these values. Do not regenerate it with a later version.
"""
import itertools
import os

import numpy as np

from coxmunk import sunglint, __version__

SZA = [0., 10., 30., 50., 70., 85.]
VZA = [0., 5., 20., 40., 60., 80.]
AZI = [0., 45., 90., 135., 180., 225., 300.]
TILTS = [(0., 0.), (15., 30.), (25., 200.)]
CASES = [  # (stats, ws, wazi, extra keyword arguments)
    *[('cm_iso', ws, 0., {}) for ws in (0.5, 5., 14.)],
    *[('cm_iso_t', ws, 0., {}) for ws in (0.5, 5., 14.)],
    *[('cm_iso_mix', ws, 0., {}) for ws in (0.5, 5., 14.)],
    ('cm_iso_mix', 3., 0., dict(sigma2_coef=(3e-3, 3.5e-3), f_tail=0.10, sigma2_tail=0.08)),
    ('cm_iso_t', 3., 0., dict(nu=4.)),
    *[('cm_dir', ws, wazi, {}) for ws in (0.5, 5., 14.) for wazi in (0., 60., 250.)],
    *[('bh2006', ws, wazi, {}) for ws in (0.5, 5., 14.) for wazi in (0., 60., 250.)],
]


def main():
    geoms = np.array(list(itertools.product(SZA, VZA, AZI)))
    out = {'geometry': geoms, 'tilts': np.array(TILTS), 'version': np.array(__version__)}
    for ic, (stats, ws, wazi, kw) in enumerate(CASES):
        for it, (tilt, tilt_azi) in enumerate(TILTS):
            for shadow in (False, True):
                res = np.array([sunglint(s, v, a, tilt=tilt, tilt_azi=tilt_azi).sunglint(
                    ws, wazi, stats=stats, shadow=shadow, **kw) for s, v, a in geoms], dtype=float)
                out[f'iquv_{ic}_{it}_{int(shadow)}'] = res
            res = np.array([sunglint(s, v, a, tilt=tilt, tilt_azi=tilt_azi).sunglint(
                ws, wazi, stats=stats, slope='check', **kw) for s, v, a in geoms], dtype=float)
            out[f'check_{ic}_{it}'] = res
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), f'reference_{__version__}.npz')
    np.savez_compressed(path, **out)
    print(path, len(CASES), 'cases', len(geoms), 'geometries')


if __name__ == '__main__':
    main()
