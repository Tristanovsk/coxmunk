import numpy as np
import pytest

from coxmunk import sunglint
from coxmunk.uncertainty import (glint_uncertainty, glint_flags, glint_uncertain, flag_attrs, uncertain_attrs,
                                 GLINT_FLAGS, GLINT_ENSEMBLE)

SZA = np.array([20, 30, 45, 60.])
VZA = np.array([5, 20, 35, 10.])
AZI = np.array([170, 150, 100, 30.])
WS = np.array([0.5, 5, 9, 14.])
# radcalnet_oc 1.3.0, radcalnet_oc.coxmunk.glint_uncertainty, one geometry at a time
REF = [0.05408128924797266, 0.009727160213895157, 0.0010629596739085362, 0.0008727536779228343]


def test_matches_radcalnet_oc():
    np.testing.assert_allclose(glint_uncertainty(SZA, VZA, AZI, WS).unc, REF, rtol=1e-10)


def test_scalar_and_bounds():
    unc, low, high = glint_uncertainty(30, 20, 170, 5)
    assert np.ndim(unc) == 0
    assert low <= sunglint(30, 20, 170).sunglint(5, stats='cm_iso')[0] <= high
    assert unc == pytest.approx((high - low) / 2)


def test_pair_members_and_single_member():
    pairs = [(m['stats'], {k: v for k, v in m.items() if k != 'stats'}) for m in GLINT_ENSEMBLE[:3]]
    np.testing.assert_allclose(glint_uncertainty(SZA, VZA, AZI, WS, ensemble=pairs).unc,
                               glint_uncertainty(SZA, VZA, AZI, WS, ensemble=GLINT_ENSEMBLE[:3]).unc)
    # one statistics and no wind uncertainty: no spread
    assert glint_uncertainty(30, 20, 170, 5, ensemble=[{'stats': 'cm_iso'}], wind_unc=0).unc == 0


def test_flags():
    f = glint_flags([0.005, 0.02, 0.2, 0.6, 0.6], [40, 40, 40, 40, 25])
    np.testing.assert_array_equal(f, [0, 1, 3, 7, 15])
    assert f.dtype == np.uint8
    assert glint_uncertain(0.01, 0.1) == 1 and glint_uncertain(0.001, 0.1) == 0
    a = flag_attrs()
    assert a['flag_meanings'].split() == list(GLINT_FLAGS)
    assert 's2_aeronet_2026' in uncertain_attrs()['description']
