"""Tests of the evaluation helpers; the end-to-end check needs the C++ build and data/vallado."""
from pathlib import Path

import numpy as np
import pytest

from orbit_eval import aging, nasa, vallado

ISS_L1 = "1 25544U 98067A   26314.17503267  .00009346  00000+0  17575-3 0  9996"


def test_epoch_jd():
    # Day 314.17503267 of 2026 = 10 November 04:12:02 UTC.
    assert aging.epoch_jd(ISS_L1) == pytest.approx(2461354.5 + 0.17503267, abs=1e-8)
    assert aging.epoch_jd("1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753") == pytest.approx(2451723.28495062, abs=1e-8)


def test_ric_components():
    r = np.array([[7000.0, 0, 0]])
    v = np.array([[0, 7.5, 0]])
    d = np.array([[1.0, 2.0, 3.0]])
    for f in (aging.ric, nasa.ric):
        np.testing.assert_allclose(f(r, v, d), [[1.0, 2.0, 3.0]])
    # The split preserves length for any orientation.
    rng = np.random.default_rng(1)
    r, v, d = rng.normal(size=(3, 50, 3))
    np.testing.assert_allclose(np.linalg.norm(aging.ric(r, v, d), axis=1), np.linalg.norm(d, axis=1))


def test_read_reference(tmp_path: Path):
    p = tmp_path / "5.e"
    p.write_text("stk.v.4.3\nBEGIN Ephemeris\nEphemerisTimePosVel\n\n0.0 7022.465 -1400.082 0.039 1.893 6.405 4.534\n360.0 -7154.031 -3783.177 -3536.194 4.741 -4.151 -2.093\nEND Ephemeris\n")
    a = vallado.read_reference(p)
    assert a.shape == (2, 7) and a[1, 0] == 360.0


@pytest.mark.skipif(vallado.ORBIT is None or not (vallado.VAL / "SGP4-VER.TLE").exists(), reason="needs the build and data/vallado")
def test_reference_vectors_to_a_millimetre():
    r = vallado.compare("a")
    assert r["missing"] == 0 and r["points"] >= 600
    assert r["position_mm"]["max"] < 1.0
