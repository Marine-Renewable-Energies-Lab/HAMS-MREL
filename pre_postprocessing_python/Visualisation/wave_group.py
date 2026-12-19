"""
A Gaussian wave group, its time synthesis, and the linear rigid-body move of a hull, for animations of HAMS-MREL runs.
All amplitudes in the time factor e^{-i omega t}; the incident wave of unit amplitude is e^{i k (x cos b + y sin b)}
(confirmed against the solver's own incident field by the `check` command of array_animation.py).
"""

import numpy as np

from hams_run import G, wave_number


def group_velocity(omega, depth, g=G):
    omega = np.atleast_1d(np.asarray(omega, dtype=float))
    k = wave_number(omega, depth, g)
    if depth is None or depth < 0:
        return 0.5 * omega / k
    kh = np.minimum(k * depth, 300.0)
    return 0.5 * omega / k * (1.0 + 2.0 * kh / np.sinh(2.0 * kh))


def incident(points, omega, heading_deg, depth, g=G):
    """Incident elevation of unit amplitude at the points (n, 3; z is not used), (nw, n) complex."""
    pts = np.asarray(points, dtype=float)
    b = np.radians(heading_deg)
    s = pts[:, 0] * np.cos(b) + pts[:, 1] * np.sin(b)
    k = wave_number(omega, depth, g)
    return np.exp(1j * np.outer(k, s))


def group_amplitudes(omega, omega0, sigma, a0, x0, heading_deg, depth, g=G):
    """Amplitudes a_n of a Gaussian group, exp(-(w_n - w0)^2 / (2 sigma^2)) e^{-i k_n x0}, scaled so that at t = 0 all
    components are in phase at the distance x0 along the heading, where the elevation is then a0 (the peak)."""
    omega = np.atleast_1d(np.asarray(omega, dtype=float))
    w = np.exp(-0.5 * ((omega - omega0) / sigma) ** 2)
    w = a0 * w / np.sum(w)
    return w * np.exp(-1j * wave_number(omega, depth, g) * x0)


def synthesise(amps, values, omega, t):
    """Re sum_n a_n values[n, ...] e^{-i w_n t}."""
    ph = np.asarray(amps) * np.exp(-1j * np.asarray(omega) * t)
    return np.real(np.tensordot(ph, values, axes=(0, 0)))


def repeat_time(omega):
    """A sum over equally spaced frequencies repeats after 2 pi / (the smallest step)."""
    omega = np.sort(np.atleast_1d(np.asarray(omega, dtype=float)))
    if len(omega) < 2:
        return np.inf
    return 2.0 * np.pi / np.min(np.diff(omega))


def assert_no_repeat(omega, duration):
    if duration >= repeat_time(omega):
        raise ValueError("the movie (%.1f s) is longer than the repeat time %.1f s of the frequency list: the group "
                         "would come back; use a finer frequency step" % (duration, repeat_time(omega)))


def rotation_matrix(theta):
    """Rotation by the angle |theta| (rad) about the axis theta / |theta| (Rodrigues). To first order it is
    x + theta x x, the linear rotation of the motions; unlike that, it keeps the hull's shape at large angles."""
    theta = np.asarray(theta, dtype=float)
    a = np.linalg.norm(theta)
    if a < 1e-12:
        return np.eye(3)
    k = theta / a
    kx = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    return np.eye(3) + np.sin(a) * kx + (1.0 - np.cos(a)) * kx.dot(kx)


def rigid_move(nodes, centre, xi6):
    """Nodes moved by translation xi6[:3] and rotation vector xi6[3:] (rad) about the centre: c + t + R (x - c). The
    rotation is applied as a finite rotation (rotation_matrix), so large linear motions do not stretch the hull."""
    nodes = np.asarray(nodes, dtype=float).reshape(-1, 3)
    xi6 = np.asarray(xi6, dtype=float)
    c = np.asarray(centre, dtype=float)
    return c + xi6[:3] + (nodes - c).dot(rotation_matrix(xi6[3:]).T)
