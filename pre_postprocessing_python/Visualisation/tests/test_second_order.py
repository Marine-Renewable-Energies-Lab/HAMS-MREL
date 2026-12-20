"""Tests of second_order.py: reading the elevation rows of QTF_Field.txt, and the time synthesis of the second-order
elevation of a wave group from them."""

import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import hams_run as hr  # noqa: E402
import second_order as so  # noqa: E402
import synthetic  # noqa: E402
import wave_group as wg  # noqa: E402


def stokes_coefficient(k, h):
    """Second harmonic of a regular wave: eta2 = c a^2 cos 2 theta (Dean and Dalrymple 1991)."""
    if h is None or h < 0:
        return 0.5 * k
    return k * np.cosh(k * h) * (2.0 + np.cosh(2 * k * h)) / (4.0 * np.sinh(k * h) ** 3)


def test_regular_wave_second_harmonic():
    """One wave of amplitude a: the file's T+ (time factor e^{+i w t}) of the Stokes wave is c e^{-2 i k x}; with the
    amplitude of convert (e^{-i w t}) the synthesis gives c |a|^2 cos 2 theta, theta the phase of the first-order wave."""
    w, h = np.array([1.2]), 14.5
    k = hr.wave_number(w, h)[0]
    c = stokes_coefficient(k, h)
    x = np.array([0.0, 7.0, 31.0])
    a = np.array([0.8 * np.exp(0.6j)])
    tp = (c * np.exp(-2j * k * x))[None, None, :]
    tm = np.zeros_like(tp)
    for t in (0.0, 1.3, 4.0):
        eta1 = wg.synthesise(a, np.exp(1j * k * x)[None, :], w, t)
        theta = k * x - w[0] * t + np.angle(a[0])
        assert np.allclose(eta1, abs(a[0]) * np.cos(theta))
        eta2 = so.second_order_at(so.coefficients(tm, tp, w, a), t)
        assert np.allclose(eta2, c * abs(a[0]) ** 2 * np.cos(2 * theta))


def test_mean_term_of_difference_diagonal():
    w = np.array([1.0])
    tm = np.array([[[-0.3, 0.2]]], dtype=complex)
    a = np.array([0.5 * np.exp(1.1j)])
    eta2 = so.second_order_at(so.coefficients(tm, np.zeros_like(tm), w, a), 2.7)
    assert np.allclose(eta2, [-0.3 * 0.25, 0.2 * 0.25])


def random_pair(n, npt, seed=3):
    rng = np.random.RandomState(seed)
    tm = rng.randn(n, n, npt) + 1j * rng.randn(n, n, npt)
    tm = 0.5 * (tm + np.conj(np.transpose(tm, (1, 0, 2))))       # T-_ji = conj(T-_ij)
    tp = rng.randn(n, n, npt) + 1j * rng.randn(n, n, npt)
    tp = 0.5 * (tp + np.transpose(tp, (1, 0, 2)))                # T+_ji = T+_ij
    a = rng.randn(n) + 1j * rng.randn(n)
    return tm, tp, a


def test_collapsed_equals_double_sum():
    w = np.array([1.0, 1.05, 1.1, 1.2])       # 1.2 - 1.1 = 1.1 - 1.0: shared differences
    tm, tp, a = random_pair(len(w), 5)
    coef = so.coefficients(tm, tp, w, a)
    assert len(coef["omega"]) < 2 * len(w) ** 2
    for t in (0.0, 0.7, 3.1):
        diff = np.zeros(5, dtype=complex)
        summ = np.zeros(5, dtype=complex)
        for i in range(len(w)):
            for j in range(len(w)):
                diff += tm[i, j] * np.conj(a[i]) * a[j] * np.exp(1j * (w[i] - w[j]) * t)
                summ += tp[i, j] * np.conj(a[i]) * np.conj(a[j]) * np.exp(1j * (w[i] + w[j]) * t)
        assert np.allclose(diff.imag, 0.0, atol=1e-10)          # T-_ji = conj(T-_ij) makes the difference part real
        assert np.allclose(so.second_order_at(coef, t), diff.real + summ.real)


def field_row(w1, w2, kk, ipt, typ, val, quad, inc, direct, has):
    per = 2 * np.pi / np.array([w1, w2])
    v = val
    return ("%14.6E%14.6E%10.3f%10.3f%4d%8d%4d" % (per[0], per[1], 0.0, 0.0, kk, ipt, typ)
            + "".join("%14.6E" % x for x in (abs(v), np.degrees(np.angle(v)), v.real, v.imag, quad.real, quad.imag,
                                             inc.real, inc.imag, direct.real, direct.imag)) + "%4d" % has)


def test_read_field(tmp_path):
    """Elevation rows only, the direct part added, divided by REFL; pressure rows and other headings are skipped, a
    pair without a row stays 0 and is marked missing."""
    run_dir = str(tmp_path / "run")
    w = (1.0, 1.1)
    pts = ((0.0, 0.0, 0.0), (5.0, 0.0, -2.0), (9.0, 1.0, 0.0))
    synthetic.write_run(run_dir, nbody=2, omega=w, headings=(0.0,), points=pts, refl=2.0, ftype=4)
    run = hr.read_run(run_dir)
    rows = ["# header", "# POINT 1 0 0 0 2"]
    v = {}
    rng = np.random.RandomState(0)
    for kk in (1, 2):
        for i in range(2):
            for j in range(2):
                if kk == 1 and (i, j) == (1, 0):
                    continue                       # no row: missing
                for ipt, typ in ((1, 2), (2, 1), (3, 2)):
                    val, d = complex(*rng.randn(2)), complex(*rng.randn(2))
                    v[kk, i, j, ipt] = val + d
                    rows.append(field_row(w[i], w[j], kk, ipt, typ, val, 0.3 * val, 0.7 * val, d, 1))
    path = str(tmp_path / "QTF_Field.txt")
    with open(path, "w") as f:
        f.write("\n".join(rows) + "\n")
    d = so.read_field(path, run, heading=0.0)
    assert list(d["ipt"]) == [1, 3]
    assert np.allclose(d["omega"], w)
    assert np.allclose(d["tp"][0, 1, 1], v[2, 0, 1, 3] / 2.0)
    assert np.allclose(d["tm"][1, 1, 0], v[1, 1, 1, 1] / 2.0)
    assert d["tm"][1, 0, 0] == 0 and not d["have_m"][1, 0] and d["have_m"][0, 1] and d["have_p"].all()


def test_save_and_load(tmp_path):
    tm, tp, _ = random_pair(3, 4)
    d = {"omega": np.array([1.0, 1.1, 1.2]), "ipt": np.arange(1, 5), "points": np.zeros((4, 3)), "tm": tm, "tp": tp,
         "have_m": np.ones((3, 3), bool), "have_p": np.ones((3, 3), bool), "heading": 0.0}
    so.save(str(tmp_path / "t.npz"), d)
    e = so.load(str(tmp_path / "t.npz"))
    assert np.allclose(e["tm"], tm, atol=1e-6) and np.allclose(e["tp"], tp, atol=1e-6)
    assert e["heading"] == 0.0


def test_subset_of_frequencies():
    """A group on a few of the run's frequencies: the others carry no amplitude and may be dropped."""
    w = np.array([1.0, 1.1, 1.2, 1.3])
    tm, tp, a = random_pair(4, 3)
    a[[0, 3]] = 0.0
    full = so.coefficients(tm, tp, w, a)
    part = so.coefficients(tm, tp, w, a, tol=1e-12)
    for t in (0.0, 2.0):
        assert np.allclose(so.second_order_at(full, t), so.second_order_at(part, t))
    assert len(part["omega"]) < len(full["omega"])


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-q"]))
