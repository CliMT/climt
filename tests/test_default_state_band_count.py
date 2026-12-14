"""get_default_state sizes band dimensions from the components passed (Task 9b)."""
import pytest

import climt
from climt._core import initialization as init
from climt import (
    CorkLongwaveRadiation, CorkShortwaveRadiation, RRTMGLongwave, RRTMGShortwave,
)


@pytest.fixture(autouse=True)
def _restore_globals():
    lw, sw = init._num_longwave_bands, init._num_shortwave_bands
    yield
    init._num_longwave_bands, init._num_shortwave_bands = lw, sw


def test_rrtmg_lw_after_cork_lw():
    cork = CorkLongwaveRadiation()
    assert cork.num_longwave_bands != 16
    rad = RRTMGLongwave()
    state = climt.get_default_state([rad])
    assert state["surface_longwave_emissivity"].shape[0] == 16
    rad(state)


def test_rrtmg_sw_after_cork_sw():
    cork = CorkShortwaveRadiation()
    assert cork.num_shortwave_bands != 14
    rad = RRTMGShortwave()
    state = climt.get_default_state([rad])
    for name, arr in state.items():
        if hasattr(arr, "dims") and "num_shortwave_bands" in arr.dims:
            assert arr.shape[list(arr.dims).index("num_shortwave_bands")] == 14, name
    rad(state)


def test_cork_lw_band_count():
    RRTMGLongwave()
    cork = CorkLongwaveRadiation()
    init.set_num_longwave_bands(16)
    state = climt.get_default_state([cork])
    assert state["surface_longwave_emissivity"].shape[0] == cork.num_longwave_bands


def test_mixed_lw_raises_and_restores_global():
    cork = CorkLongwaveRadiation()
    before = init._num_longwave_bands
    with pytest.raises(ValueError, match="num_longwave_bands"):
        climt.get_default_state([RRTMGLongwave(), cork])
    assert init._num_longwave_bands == before


def test_global_unchanged_after_normal_call():
    CorkLongwaveRadiation()
    CorkShortwaveRadiation()
    before = (init._num_longwave_bands, init._num_shortwave_bands)
    climt.get_default_state([RRTMGLongwave(), RRTMGShortwave()])
    assert (init._num_longwave_bands, init._num_shortwave_bands) == before



def test_same_class_different_band_counts_raises():
    a = CorkLongwaveRadiation(optics="correlated_k", table="earth_low_res_lw")
    b = CorkLongwaveRadiation(optics="correlated_k", table="trappist1e_hab1_lw")
    assert a.num_longwave_bands != b.num_longwave_bands
    with pytest.raises(ValueError, match="num_longwave_bands"):
        climt.get_default_state([a, b])
