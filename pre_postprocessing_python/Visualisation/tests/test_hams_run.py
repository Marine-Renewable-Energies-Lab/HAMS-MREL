"""Tests of hams_run.py: the committed example 2 reads with the right shapes, the file conventions round-trip on
synthetic runs (one body, several bodies, the separate-files switch), symmetric meshes are mirrored, and the frequency
types convert. Run: python -m pytest pre_postprocessing_python/Visualisation"""

import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import hams_run as hr  # noqa: E402
import synthetic  # noqa: E402


def close(a, b, tol=2e-6):
    scale = max(np.max(np.abs(b)), 1e-30)
    return np.max(np.abs(a - b)) <= tol * scale


def test_example2_shapes():
    run = hr.read_run(synthetic.EXAMPLE2)
    assert run.nbody == 10 and len(run.omega) == 2 and len(run.headings) == 12
    assert run.field_points.shape == (100, 3)
    assert hr.read_motions(run).shape == (2, 12, 10, 6)
    f = hr.read_field(run)
    assert f["eta_d"].shape == (2, 12, 100) and f["eta_r"].shape == (2, 10, 6, 100)
    assert f["eta_i"].shape == (2, 12, 100)
    assert len(run.hulls) == 10 and np.isclose(run.hulls[1][0][:, 0].mean() - run.hulls[0][0][:, 0].mean(), 54.0,
                                                atol=1e-6)


@pytest.mark.parametrize("nbody,separate", [(1, None), (3, 0), (3, 1), (3, None)])
def test_convention_round_trip(tmp_path, nbody, separate):
    true = synthetic.write_run(str(tmp_path / "run"), nbody=nbody, separate=separate)
    run = hr.read_run(str(tmp_path / "run"))
    assert close(hr.read_motions(run), true["xi"])
    f = hr.read_field(run)
    assert close(f["eta_d"], true["eta_d"])
    assert close(f["eta_r"], true["eta_r"])
    if nbody > 1:
        assert close(f["eta_i"], true["eta_i"])
        assert not f["radiation_missing"]
    else:
        assert f["eta_i"] is None
        assert f["radiation_missing"]       # elevation points only: the single-body solver writes no radiation rows


def test_frequency_types_in_file(tmp_path):
    for ftype in (1, 2, 3, 4, 5):
        d = tmp_path / ("t%d" % ftype)
        synthetic.write_run(str(d), nbody=2, ftype=ftype, omega=(0.6, 1.1))
        run = hr.read_run(str(d))
        assert np.allclose(run.omega, [0.6, 1.1], rtol=1e-8)


@pytest.mark.parametrize("depth", [14.5, -1.0])
def test_frequency_types(depth):
    w = np.array([0.4, 1.0, 1.7])
    for ftype in (1, 2, 3, 4, 5):
        back = hr.to_omega(hr.from_omega(w, ftype, depth), ftype, depth)
        if ftype == 1 and depth > 0:
            continue        # deep-water wave number of a finite-depth run is its own quantity
        assert np.allclose(back, w, rtol=1e-10)
    if depth < 0:
        assert np.allclose(hr.wave_number(w, depth), w ** 2 / hr.G)


def test_symmetry_mirrored(tmp_path):
    # a quarter of a box: x, y >= 0, wall and bottom, flags ISX = ISY = 1
    nodes = [(0, 1, 0), (1, 1, 0), (1, 1, -1), (0, 1, -1), (1, 0, 0), (1, 0, -1), (0, 0, -1)]
    panels = [(1, 2, 3, 4), (2, 5, 6, 3), (4, 3, 6, 7)]
    lines = ["    --------------Hull Mesh File---------------", "",
             "    # Number of Panels, Nodes, X-Symmetry and Y-Symmetry",
             "         %d         %d           1           1" % (len(panels), len(nodes)), "",
             "    # Start Definition of Node Coordinates"]
    lines += ["%5d %14.6f %14.6f %14.6f" % ((i + 1,) + n) for i, n in enumerate(nodes)]
    lines += ["   # End Definition of Node Coordinates", "", "   # Start Definition of Node Relations"]
    lines += ["%5d %5d " % (i + 1, len(p)) + " ".join("%5d" % j for j in p) for i, p in enumerate(panels)]
    lines += ["   # End Definition of Node Relations", "", "    --------------End Hull Mesh File---------------"]
    mesh = tmp_path / "quarter.pnl"
    mesh.write_text("\n".join(lines) + "\n")
    synthetic.write_run(str(tmp_path / "run"), nbody=1, mesh=str(mesh))
    run = hr.read_run(str(tmp_path / "run"))
    nodes_full, panels_full = run.hulls[0]
    assert len(panels_full) == 12
    pts = {tuple(np.round(p, 6)) for p in nodes_full}
    for x, y, z in list(pts):
        assert (-x, y, z) in pts and (x, -y, z) in pts

    # the outward normal of each image panel is the mirror of the original's
    def normal(p):
        q = nodes_full[p]
        return np.cross(q[2] - q[0], q[1] - q[0] if len(q) == 3 else q[3] - q[1])
    n0 = normal(panels_full[0])
    nx = normal(panels_full[3])
    assert np.allclose(nx, n0 * np.array([-1, 1, 1]))


def test_gen_mod_stops(tmp_path):
    synthetic.write_run(str(tmp_path / "run"), nbody=1)
    (tmp_path / "run" / "Input" / "gen_mod_1_3.txt").write_text("1\n")
    with pytest.raises(SystemExit):
        hr.read_run(str(tmp_path / "run"))


def test_lcs_angle_in_radians():
    # ReadBodyMeshMulti (src/ReadPanelMeshMulti.f90) rotates by LCS(4) in radians
    out = hr.place(np.array([[1.0, 0.0, -1.0]]), [10.0, 5.0, 0.0, np.pi / 2])
    assert np.allclose(out, [[10.0, 6.0, -1.0]])


def test_example2_incidence_file_is_the_incident_wave():
    # The committed incidence elevations of example 2 decode to e^{i k (x cos b + y sin b)} (e^{-i omega t}) at every
    # point, frequency and heading: the diffraction-file convention, measured, not read off the source.
    import wave_group as wg
    run = hr.read_run(synthetic.EXAMPLE2)
    f = hr.read_field(run)
    inc = np.stack([wg.incident(f["points"], run.omega, h, run.depth) for h in run.headings], axis=1)
    ratio = f["eta_i"] / inc
    assert np.max(np.abs(np.abs(ratio) - 1.0)) < 1e-4
    # the phase error grows with k x only (the solver's wave number differs by 2e-5 to 3e-5 relative at kh = 58 to 233; the
    # example's points are 750 m out, where k x is about 12 000 rad); a wrong decode is off by pi / 2 or more
    k = hr.wave_number(run.omega, run.depth)
    kx = np.abs(k[:, None, None] * np.linalg.norm(f["points"][:, :2], axis=1)[None, None, :])
    assert np.all(np.abs(np.angle(ratio)) <= 5e-5 * kx + 1e-3)
