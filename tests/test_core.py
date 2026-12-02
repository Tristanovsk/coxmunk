import subprocess
import sys

import numpy as np
import pytest

from coxmunk import sunglint


def fresnel_textbook(m, omega):
    '''Intensity reflectances (s, p) of the air-water interface from Snell's law (Born & Wolf).'''
    ct = np.sqrt(1 - (np.sin(omega) / m) ** 2)
    ci = np.cos(omega)
    rs = ((ci - m * ct) / (ci + m * ct)) ** 2
    rp = ((m * ci - ct) / (m * ci + ct)) ** 2
    return rs, rp


@pytest.mark.parametrize('m', [1.334, 1.286])
@pytest.mark.parametrize('deg', [0., 20., 45., 60., 75., 85.])
def test_fresnel_matches_textbook(m, deg):
    R = sunglint(30, 30, 180, m=m).fresnel(np.radians(deg))
    rs, rp = fresnel_textbook(m, np.radians(deg))
    assert R[0, 0] == pytest.approx((rs + rp) / 2, rel=1e-12)
    assert R[0, 1] == pytest.approx((rp - rs) / 2, rel=1e-12, abs=1e-15)
    assert R[2, 2] ** 2 + R[0, 1] ** 2 == pytest.approx(R[0, 0] ** 2, rel=1e-12)  # pure reflection, no depolarization


def test_fresnel_known_values():
    g = sunglint(30, 30, 180, m=1.334)
    assert g.fresnel(0.)[0, 0] == pytest.approx(((1.334 - 1) / (1.334 + 1)) ** 2, rel=1e-12)  # 0.0204
    R = g.fresnel(np.arctan(1.334))                     # Brewster angle: r_l = 0
    assert R[0, 0] == pytest.approx(-R[0, 1], rel=1e-12)
    assert R[2, 2] == pytest.approx(0., abs=1e-15)
    assert g.fresnel(np.radians(89.999))[0, 0] > 0.999  # grazing incidence


def test_import_without_plotting_dependencies():
    code = (
        'import sys\n'
        'for mod in ("matplotlib", "cmocean", "docopt"):\n'
        '    sys.modules[mod] = None\n'
        'import coxmunk\n'
        'I = coxmunk.sunglint(30, 30, 180).sunglint(5)[0]\n'
        'assert I > 0\n'
        'try:\n'
        '    coxmunk.plot\n'
        'except ImportError as e:\n'
        '    assert "coxmunk[plot]" in str(e)\n'
        'else:\n'
        '    raise AssertionError("coxmunk.plot should need matplotlib")\n'
    )
    subprocess.run([sys.executable, '-c', code], check=True)


def test_plot_still_available():
    pytest.importorskip('matplotlib')
    pytest.importorskip('cmocean')
    import coxmunk
    from coxmunk.visu import plot
    assert coxmunk.plot is plot
