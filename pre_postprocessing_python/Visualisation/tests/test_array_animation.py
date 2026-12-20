"""Tests of the command line array_animation.py on synthetic runs: convert (one body and several), a heading not in the
run, a run without field points, the freely floating hydrostatics, and the synthetic check."""

import os
import sys
import xml.etree.ElementTree as ET

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import array_animation as aa  # noqa: E402
import hams_run as hr  # noqa: E402
import synthetic  # noqa: E402
import wave_group as wg  # noqa: E402

W = (0.9, 0.95, 1.0, 1.05, 1.1)


def convert(tmp_path, nbody, points=None):
    run_dir = str(tmp_path / "run")
    kw = {} if points is None else {"points": points}
    true = synthetic.write_run(run_dir, nbody=nbody, omega=W, headings=(0.0, 30.0), **kw)
    out = str(tmp_path / "out")
    rc = aa.main(["convert", run_dir, "--out", out, "--heading", "30", "--duration", "2", "--fps", "5",
                  "--omega0", "1.0", "--sigma", "0.05", "--x0", "-100"])
    return rc, run_dir, out, true


def test_single_body_elevation_points_stop(tmp_path):
    pts = [(-100.0 + 10 * i, -60.0, 0.0) for i in range(30)]
    with pytest.raises(SystemExit) as e:
        convert(tmp_path, 1, points=pts)
    assert "radiation" in str(e.value)


@pytest.mark.parametrize("nbody", [3])
def test_convert_synthetic(tmp_path, nbody):
    pts = [(-100.0 + 10 * i, -60.0 + 7 * j, 0.0) for i in range(30) for j in range(20)]
    rc, run_dir, out, true = convert(tmp_path, nbody, points=pts)
    assert rc == 0
    files = os.listdir(out)
    assert sum(f.startswith("surface_") for f in files) == 10
    assert sum(f.startswith("hulls_") for f in files) == 10 and sum(f.startswith("topsides_") for f in files) == 10
    root = ET.parse(os.path.join(out, "surface.pvd")).getroot()
    assert len(root.find("Collection").findall("DataSet")) == 10
    d = np.load(os.path.join(out, "amplitudes.npz"))
    # the surface at one point and one time is the synthesis of the inputs: total = diffraction + sum xi * radiation
    ih = 1
    hat = true["eta_d"][:, ih, :] + np.einsum("nbj,nbjp->np", true["xi"][:, ih], true["eta_r"])
    npt = hat.shape[1]          # the field points come first; the waterline points follow
    assert np.allclose(d["eta_hat"][:, :npt], hat, rtol=2e-5, atol=2e-5 * np.abs(hat).max())
    t = 0.4
    eta = wg.synthesise(d["amps"], d["eta_hat"], d["omega"], t)
    assert np.allclose(eta, aa.surface_at(d, t))


def test_surface_reaches_waterline(tmp_path):
    import field_grid as fg
    run_dir = str(tmp_path / "run")
    geo_r, h = 4.51, 1.0
    pts = fg.make_grid((-60, 60), (-40, 40), 5.0, [((0.0, 0.0), geo_r, h), ((300.0, 0.0), geo_r, h)])
    synthetic.write_run(run_dir, nbody=2, omega=W, headings=(0.0,), points=[tuple(p) for p in pts],
                        positions=[(0.0, 0.0, 0.0), (300.0, 0.0, 0.0)])
    out = str(tmp_path / "out")
    assert aa.main(["convert", run_dir, "--out", out, "--heading", "0", "--duration", "1", "--fps", "2"]) == 0
    d = np.load(os.path.join(out, "amplitudes.npz"))
    r = np.hypot(d["points"][:, 0], d["points"][:, 1])
    run = hr.read_run(run_dir)
    assert run.nbody == 2
    wl = run.hulls[0][0]
    wl = wl[np.abs(wl[:, 2]) < 1e-6]
    assert np.sum(r < geo_r + 0.01) >= len(np.unique(np.round(wl[:, :2], 6), axis=0))
    # every triangle of the surface lies outside the waterline
    tri = d["triangles"]
    cen = d["points"][tri][:, :, :2].mean(axis=1)
    assert np.all(np.hypot(cen[:, 0], cen[:, 1]) > 4.4)
    # waterline points carry the value of the nearest field point
    i = int(np.argmin(r))
    j = int(np.argmin(np.where(r > geo_r + 0.1, np.hypot(*(d["points"][:, :2] - d["points"][i, :2]).T), np.inf)))
    assert np.allclose(d["eta_hat"][:, i], d["eta_hat"][:, j])


def test_surface_has_bodies_waves(tmp_path):
    pts = [(-100.0 + 10 * i, -60.0 + 7 * j, 0.0) for i in range(30) for j in range(20)]
    rc, run_dir, out, true = convert(tmp_path, 3, points=pts)
    vtk = pytest.importorskip("vtk")
    r = vtk.vtkXMLPolyDataReader()
    r.SetFileName(os.path.join(out, "surface_0002.vtp"))
    r.Update()
    pd = r.GetOutput().GetPointData()
    eta = np.array([pd.GetArray("eta").GetValue(i) for i in range(10)])
    bodies = np.array([pd.GetArray("eta_bodies").GetValue(i) for i in range(10)])
    d = np.load(os.path.join(out, "amplitudes.npz"))
    run = hr.read_run(run_dir)
    inc = wg.incident(d["points"][:10], d["omega"], 30.0, run.depth)
    assert np.allclose(eta - bodies, wg.synthesise(d["amps"], inc, d["omega"], 0.4), atol=1e-6)


def test_heading_not_in_run(tmp_path):
    run_dir = str(tmp_path / "run")
    synthetic.write_run(run_dir, nbody=2, omega=W)
    with pytest.raises(SystemExit) as e:
        aa.main(["convert", run_dir, "--out", str(tmp_path / "o"), "--heading", "45", "--duration", "1", "--fps", "2"])
    assert "0" in str(e.value) and "30" in str(e.value)


def test_no_field_points_incident_only(tmp_path):
    rc, run_dir, out, true = convert(tmp_path, 2, points=[])
    assert rc == 0
    txt = open(os.path.join(out, "surface_0000.vtp")).read()
    codes = [ord(c) for c in "incident wave only"]
    assert " ".join(str(c) for c in codes) in txt
    assert "incident wave only" in open(os.path.join(out, "README.txt")).read()


def test_hydrostatics_cylinder(tmp_path):
    import shutil
    run_dir = str(tmp_path / "ex2")
    shutil.copytree(synthetic.EXAMPLE2, run_dir)
    assert aa.main(["hydrostatics", run_dir]) == 0
    import hams_mesh
    cog, blocks = hams_mesh.read_hydrostatic(os.path.join(run_dir, "Input", "Hydrostatic_3.in"))
    run = hr.read_run(run_dir)
    nodes = run.hulls[2][0]
    # the example-2 bodies are bowl-shaped buoys (surfaces of revolution): the volume of revolution of the profile
    rr = np.hypot(nodes[:, 0] - 108.0, nodes[:, 1])
    zs = np.unique(np.round(nodes[:, 2], 3))
    prof = np.array([rr[np.round(nodes[:, 2], 3) == z].max() for z in zs])
    vol = np.trapz(np.pi * prof ** 2, zs)
    zb = np.trapz(np.pi * prof ** 2 * zs, zs) / vol
    mass, c33 = blocks[0][0, 0], blocks[3][2, 2]
    assert abs(mass - 1000.0 * vol) < 0.03 * mass
    assert abs(c33 - 1000.0 * 9.80665 * np.pi * prof[-1] ** 2) < 0.02 * c33
    assert np.isclose(cog[0], 108.0, atol=1e-3) and abs(cog[2] - zb) < 0.05 * abs(zb)
    assert blocks[3][3, 3] > 0 and blocks[3][4, 4] > 0       # freely floating and stable in roll and pitch


def test_check_synthetic(tmp_path):
    assert aa.main(["check", "--synthetic", "--out", str(tmp_path / "c")]) == 0


def test_grid_refuses_single_body_write(tmp_path):
    run_dir = str(tmp_path / "run")
    synthetic.write_run(run_dir, nbody=1, omega=W, headings=(0.0,))
    with pytest.raises(SystemExit) as e:
        aa.main(["grid", run_dir, "--x", "-50", "50", "--y", "-50", "50", "--spacing", "10", "--write"])
    assert "single-body" in str(e.value)


def read_points(path):
    vtk = pytest.importorskip("vtk")
    r = vtk.vtkXMLPolyDataReader()
    r.SetFileName(path)
    r.Update()
    out = r.GetOutput()
    return np.array([out.GetPoint(i) for i in range(out.GetNumberOfPoints())])


def test_surface_follows_moving_hull(tmp_path):
    import field_grid as fg
    run_dir = str(tmp_path / "run")
    R, h = 4.51, 1.0
    pts = fg.make_grid((-60, 60), (-40, 40), 5.0, [((0.0, 0.0), R, h), ((300.0, 0.0), R, h)])
    synthetic.write_run(run_dir, nbody=2, omega=W, headings=(0.0,), points=[tuple(p) for p in pts],
                        positions=[(0.0, 0.0, 0.0), (300.0, 0.0, 0.0)])
    out = str(tmp_path / "out")
    assert aa.main(["convert", run_dir, "--out", out, "--heading", "0", "--duration", "4", "--fps", "1",
                    "--x0", "-20", "--a0", "0.4"]) == 0
    d = np.load(os.path.join(out, "amplitudes.npz"))
    rest = d["points"]
    tri = d["triangles"]
    run = hr.read_run(run_dir)
    wl_hull = run.hulls[0][0][np.abs(run.hulls[0][0][:, 2]) < 1e-6]
    n0 = len(run.hulls[0][0])
    moved_any = False
    for k in range(4):
        surf = read_points(os.path.join(out, "surface_%04d.vtp" % k))
        hull = read_points(os.path.join(out, "hulls_%04d.vtp" % k))[:n0]
        moved_wl = hull[np.abs(run.hulls[0][0][:, 2]) < 1e-6]
        # every waterline node of the surface sits (in x, y) on a moved waterline node of the hull
        r = np.hypot(rest[:, 0], rest[:, 1])
        on_wl = np.where(r < R + 1e-3)[0]
        assert len(on_wl) >= len(np.unique(np.round(wl_hull[:, :2], 6), axis=0))
        dist = np.min(np.linalg.norm(surf[on_wl, None, :2] - moved_wl[None, :, :2], axis=2), axis=1)
        assert np.all(dist < 1e-6)
        moved_any = moved_any or np.max(np.linalg.norm(surf[on_wl, :2] - rest[on_wl, :2], axis=1)) > 1e-3
        # far from the bodies the points do not move, and no triangle folds over
        far = (r > 40.0) & (np.hypot(rest[:, 0] - 300.0, rest[:, 1]) > 40.0)
        assert np.allclose(surf[far, :2], rest[far, :2])
        def area(p):
            a, b, c = p[tri[:, 0], :2], p[tri[:, 1], :2], p[tri[:, 2], :2]
            return (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
        assert np.all(np.sign(area(surf)) == np.sign(area(rest)))
    assert moved_any


def second_order_file(tmp_path, run_dir, heading, seed=5):
    """A made-up reduced second-order file on the field points of the run, with the symmetries of the solver's."""
    import second_order as so
    run = hr.read_run(run_dir)
    n, npt = len(run.omega), len(run.field_points)
    rng = np.random.RandomState(seed)
    tm = 0.01 * (rng.randn(n, n, npt) + 1j * rng.randn(n, n, npt))
    tm = 0.5 * (tm + np.conj(np.transpose(tm, (1, 0, 2))))
    tp = 0.01 * (rng.randn(n, n, npt) + 1j * rng.randn(n, n, npt))
    tp = 0.5 * (tp + np.transpose(tp, (1, 0, 2)))
    path = str(tmp_path / "so.npz")
    so.save(path, {"omega": run.omega, "ipt": np.arange(1, npt + 1), "points": run.field_points, "tm": tm, "tp": tp,
                   "have_m": np.ones((n, n), bool), "have_p": np.ones((n, n), bool), "heading": heading})
    return path, so.load(path)


def test_convert_second_order(tmp_path):
    """--second-order adds eta2 to the surface and writes it as its own field; eta_bodies stays first order."""
    import second_order as so
    vtk = pytest.importorskip("vtk")
    pts = [(-100.0 + 10 * i, -60.0 + 7 * j, 0.0) for i in range(30) for j in range(20)]
    run_dir = str(tmp_path / "run")
    synthetic.write_run(run_dir, nbody=2, omega=W, headings=(0.0, 30.0), points=pts)
    path, d2 = second_order_file(tmp_path, run_dir, 30.0)
    out = str(tmp_path / "out")
    args = ["convert", run_dir, "--heading", "30", "--duration", "2", "--fps", "5", "--omega0", "1.0", "--sigma",
            "0.05", "--x0", "-100"]
    assert aa.main(args + ["--out", out, "--second-order", path]) == 0
    r = vtk.vtkXMLPolyDataReader()
    r.SetFileName(os.path.join(out, "surface_0002.vtp"))
    r.Update()
    pd = r.GetOutput().GetPointData()
    n = len(pts)
    eta = np.array([pd.GetArray("eta").GetValue(i) for i in range(n)])
    eta2 = np.array([pd.GetArray("eta2").GetValue(i) for i in range(n)])
    z = np.array([r.GetOutput().GetPoint(i)[2] for i in range(n)])
    d = np.load(os.path.join(out, "amplitudes.npz"))
    eta1 = wg.synthesise(d["amps"], d["eta_hat"], d["omega"], 0.4)[:n]
    want = so.second_order_at(so.coefficients(d2["tm"], d2["tp"], d2["omega"], d["amps"]), 0.4)
    assert np.abs(want).max() > 1e-4
    assert np.allclose(eta2, want, atol=1e-6)
    assert np.allclose(eta, eta1 + want, atol=1e-6) and np.allclose(z, eta, atol=1e-5)
    readme = open(os.path.join(out, "README.txt")).read()
    assert "second order" in readme and "partial" in readme


def test_convert_second_order_wrong_heading(tmp_path):
    pts = [(-100.0 + 10 * i, -60.0, 0.0) for i in range(30)]
    run_dir = str(tmp_path / "run")
    synthetic.write_run(run_dir, nbody=2, omega=W, headings=(0.0, 30.0), points=pts)
    path, _ = second_order_file(tmp_path, run_dir, 0.0)
    with pytest.raises(SystemExit) as e:
        aa.main(["convert", run_dir, "--out", str(tmp_path / "out"), "--heading", "30", "--duration", "1", "--fps",
                 "2", "--second-order", path])
    assert "heading" in str(e.value)
