import doctest
import tracemalloc

import numpy as np
import pytest

import coxmunk.chunks
from coxmunk import sunglint, chunked, glint_whitecap
from coxmunk.uncertainty import glint_uncertainty, GlintUncertainty

RNG = np.random.default_rng(5)
SZA = RNG.uniform(0, 75, (37, 53))
VZA = RNG.uniform(0, 70, (37, 53))
AZI = RNG.uniform(0, 360, 53)   # one row, broadcast over the map
WS = RNG.uniform(0.5, 14, (37, 53))


def glint(s, v, a, w, **kw):
    return sunglint(s, v, a).sunglint(w, **kw)


@pytest.mark.parametrize('size', [1, 7, 500, 1961, 10 ** 6])
def test_chunked_equals_one_call(size):
    # sizes: one pixel, not a divisor of the 1961 pixels, the whole map in one or more than one piece
    ref = glint(SZA, VZA, AZI, WS, wazi=40., stats='cm_iso_mix')
    out = chunked(glint, SZA, VZA, AZI, WS, size=size, wazi=40., stats='cm_iso_mix')
    assert type(out) is list and len(out) == 4
    for a, b in zip(out, ref):
        assert a.shape == (37, 53)
        np.testing.assert_array_equal(a, b)


def test_named_tuple_array_and_number_outputs():
    unc = chunked(glint_uncertainty, SZA, VZA, AZI, WS, size=300)
    assert isinstance(unc, GlintUncertainty)
    for a, b in zip(unc, glint_uncertainty(SZA, VZA, AZI, WS)):
        np.testing.assert_array_equal(a, b)
    I = chunked(lambda s, v, a: sunglint(s, v, a).intensity(7.), SZA, VZA, AZI, size=100)
    np.testing.assert_array_equal(I, sunglint(SZA, VZA, AZI).intensity(7.))
    out = chunked(lambda s: (s * 2, 3.), SZA, size=100)   # a number is broadcast to the map
    assert type(out) is tuple
    np.testing.assert_array_equal(out[0], SZA * 2)
    np.testing.assert_array_equal(out[1], np.full(SZA.shape, 3.))


def test_trailing_dimensions_and_dtypes():
    geo = np.stack(np.broadcast_arrays(SZA, VZA, AZI), axis=-1).reshape(-1, 3)
    S = chunked(lambda s, v, a: glint_whitecap(np.column_stack([s, v, a]), 7.), SZA, VZA, AZI, size=256)
    assert S.shape == (37, 53, 3)
    np.testing.assert_array_equal(S.reshape(-1, 3), glint_whitecap(geo, 7.))
    flags = chunked(lambda s: s > 30, SZA, size=99)
    assert flags.dtype == bool
    np.testing.assert_array_equal(flags, SZA > 30)


def test_numbers_and_errors():
    assert chunked(lambda s, v, a: sunglint(s, v, a).sunglint(5.)[0], 30., 20., 160.) == \
        sunglint(30., 20., 160.).sunglint(5.)[0]
    with pytest.raises(ValueError):
        chunked(lambda s: s, SZA, size=0)
    with pytest.raises(ValueError):
        chunked(lambda s: s[:1], SZA, size=10)   # not one value per pixel
    with pytest.raises(ValueError):
        chunked(lambda s: (s,) if len(s) == 10 else (s, s), SZA, size=10)


def test_memory_is_bounded():
    n = 400_000
    sza, vza, azi = (RNG.uniform(10, 60, n) for _ in range(3))
    tracemalloc.start()
    chunked(glint_uncertainty, sza, vza, azi, 7., size=20_000)
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    # the outputs (3 x 8 bytes per pixel) and one piece (~300 bytes per pixel of the piece), instead of ~300
    # bytes per pixel of the whole map for one call (120 MB here)
    assert peak < 24 * n + 500 * 20_000


def test_doctests():
    assert doctest.testmod(coxmunk.chunks, raise_on_error=False).failed == 0
