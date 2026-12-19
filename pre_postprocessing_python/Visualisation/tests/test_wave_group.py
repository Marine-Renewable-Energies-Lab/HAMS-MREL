"""Tests of wave_group.py: dispersion in deep and finite depth, a Gaussian group whose envelope starts at x0 and travels
at the group velocity, one frequency giving a regular wave, the linear rigid-body move, and the repeat-time guard."""

import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import wave_group as wg  # noqa: E402

W = np.linspace(0.70, 1.30, 41)
H = 14.5


def test_deep_limit():
    w = np.array([0.5, 1.0, 2.0])
    assert np.allclose(wg.wave_number(w, 5000.0), w ** 2 / wg.G, rtol=1e-10)
    assert np.allclose(wg.wave_number(w, -1.0), w ** 2 / wg.G, rtol=1e-12)
    k = wg.wave_number(w, H)
    assert np.allclose(wg.G * k * np.tanh(k * H), w ** 2, rtol=1e-12)
    assert np.allclose(wg.group_velocity(w, -1.0), 0.5 * wg.G / w)


def envelope_peak(amps, x, t, heading=0.0, depth=H):
    pts = np.column_stack([x, np.zeros_like(x), np.zeros_like(x)])
    inc = wg.incident(pts, W, heading, depth)
    z = np.einsum("n,np->p", amps * np.exp(-1j * W * t), inc)      # complex analytic signal
    return x[int(np.argmax(np.abs(z)))], np.max(np.abs(z))


def test_group_centre_moves_at_cg():
    x = np.arange(-600.0, 600.0, 1.0)
    amps = wg.group_amplitudes(W, 1.0, 0.1, 1.0, -300.0, 0.0, H)
    x_peak, a_peak = envelope_peak(amps, x, 0.0)
    assert abs(x_peak + 300.0) <= 1.0 and abs(a_peak - 1.0) < 1e-6
    x40, _ = envelope_peak(amps, x, 40.0)
    expected = -300.0 + wg.group_velocity(np.array([1.0]), H)[0] * 40.0
    assert abs(x40 - expected) <= 0.02 * abs(expected - (-300.0))


def test_group_along_heading():
    amps = wg.group_amplitudes(W, 1.0, 0.1, 1.0, -200.0, 90.0, H)
    pts = np.array([[0.0, -200.0, 0.0], [-200.0, 0.0, 0.0]])
    inc = wg.incident(pts, W, 90.0, H)
    z = amps @ inc
    assert abs(abs(z[0]) - 1.0) < 1e-9 and abs(z[1]) < 0.5


def test_single_frequency_is_regular_wave():
    amps = wg.group_amplitudes(np.array([1.0]), 1.0, 0.1, 0.7, 0.0, 0.0, H)
    k = wg.wave_number(np.array([1.0]), H)[0]
    x = np.linspace(0, 100, 11)
    pts = np.column_stack([x, 0 * x, 0 * x])
    inc = wg.incident(pts, np.array([1.0]), 0.0, H)
    for t in (0.0, 1.3):
        eta = wg.synthesise(amps, inc, np.array([1.0]), t)
        assert np.allclose(eta, 0.7 * np.cos(k * x - t), atol=1e-12)


def test_synthesise_shapes():
    amps = np.ones(3, dtype=complex)
    vals = np.ones((3, 4, 5), dtype=complex)
    assert wg.synthesise(amps, vals, np.array([1.0, 2.0, 3.0]), 0.0).shape == (4, 5)


def test_rigid_move_translation_and_small_rotation():
    nodes = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, -1.0]])
    centre = np.array([0.0, 0.0, 0.0])
    moved = wg.rigid_move(nodes, centre, np.array([0.1, 0.2, 0.3, 0.0, 0.0, 0.0]))
    assert np.allclose(moved, nodes + [0.1, 0.2, 0.3])
    yaw = wg.rigid_move(nodes, centre, np.array([0, 0, 0, 0, 0, 0.01]))
    assert np.allclose(yaw[0], [1.0, 0.01, 0.0], atol=1e-4) and np.allclose(yaw[1], [-0.02, 2.0, -1.0], atol=1e-4)


def test_repeat_guard():
    assert np.isclose(wg.repeat_time(W), 2 * np.pi / 0.015, rtol=1e-6)
    wg.assert_no_repeat(W, 60.0)
    with pytest.raises(ValueError):
        wg.assert_no_repeat(W, 500.0)


def test_rigid_move_finite_rotation_keeps_shape():
    # a 90 degree yaw turns x into y, and a large pitch keeps every distance to the centre
    nodes = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, -1.0], [3.0, -1.0, 2.0]])
    centre = np.array([0.5, 0.0, -1.0])
    yaw = wg.rigid_move(np.array([[1.0, 0.0, 0.0]]), np.zeros(3), np.array([0, 0, 0, 0, 0, np.pi / 2]))
    assert np.allclose(yaw[0], [0.0, 1.0, 0.0])
    moved = wg.rigid_move(nodes, centre, np.array([0.3, -0.2, 0.1, 0.2, np.radians(72.0), -0.4]))
    d0 = np.linalg.norm(nodes[:, None] - nodes[None], axis=2)
    d1 = np.linalg.norm(moved[:, None] - moved[None], axis=2)
    assert np.allclose(d0, d1)


def test_rigid_move_empty():
    assert wg.rigid_move(np.zeros((0, 3)), np.zeros(3), np.ones(6)).shape == (0, 3)
