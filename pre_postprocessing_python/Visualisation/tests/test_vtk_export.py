"""Tests of vtk_export.py: .vtp files read back by VTK (when installed), the .pvd collection, no surface triangle inside
a body, and a topside that closes the hull at the waterline."""

import os
import sys
import xml.etree.ElementTree as ET

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import field_grid as fg  # noqa: E402
import hams_run as hr  # noqa: E402
import synthetic  # noqa: E402
import vtk_export as ve  # noqa: E402


@pytest.mark.parametrize("binary", [True, False])
def test_vtp_reads_back_with_vtk(tmp_path, binary):
    vtk = pytest.importorskip("vtk")
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0.5]], dtype=float)
    polys = [[0, 1, 2], [0, 2, 3]]
    path = str(tmp_path / "a.vtp")
    ve.write_vtp(path, pts, polys, {"eta": np.array([0.0, 1.0, 2.0, 3.0])}, field_data={"label": "incident wave only"}, binary=binary)
    r = vtk.vtkXMLPolyDataReader()
    r.SetFileName(path)
    r.Update()
    out = r.GetOutput()
    assert out.GetNumberOfPoints() == 4 and out.GetNumberOfCells() == 2
    arr = out.GetPointData().GetArray("eta")
    assert arr.GetValue(3) == 3.0
    assert np.isclose(out.GetPoint(3)[2], 0.5)
    lab = out.GetFieldData().GetAbstractArray("label")
    assert "".join(chr(int(lab.GetTuple1(i))) for i in range(lab.GetNumberOfTuples())) == "incident wave only"


def test_pvd_xml(tmp_path):
    path = str(tmp_path / "s.pvd")
    ve.write_pvd(path, [(0.0, "f_0000.vtp"), (0.5, "f_0001.vtp")])
    root = ET.parse(path).getroot()
    ds = root.find("Collection").findall("DataSet")
    assert [d.get("timestep") for d in ds] == ["0", "0.5"] and ds[1].get("file") == "f_0001.vtp"


def test_no_triangle_inside_body():
    bodies = [((0.0, 0.0), 4.5, 1.0), ((30.0, 0.0), 4.5, 1.0)]
    pts = fg.make_grid((-30, 60), (-30, 30), 3.0, bodies)
    holes = [np.column_stack([c[0] + r * np.cos(t), c[1] + r * np.sin(t)])
             for (c, r, h) in bodies for t in [np.linspace(0, 2 * np.pi, 64, endpoint=False)]]
    tri = ve.triangulate_surface(pts[:, :2], holes, max_edge=9.0)
    cen = pts[tri][:, :, :2].mean(axis=1)
    for (c, r, h) in bodies:
        assert np.all(np.hypot(cen[:, 0] - c[0], cen[:, 1] - c[1]) > r)
    # the surface around each hole is complete: the area covered is the rectangle minus the holes (to 3 %)
    a = pts[tri][:, :, :2]
    area = 0.5 * np.abs(np.cross(a[:, 1] - a[:, 0], a[:, 2] - a[:, 0])).sum()
    exact = 90 * 60 - sum(np.pi * (r + h) ** 2 for (c, r, h) in bodies)
    assert abs(area - exact) < 0.03 * exact


def edge_counts(nodes, panels):
    key = {}
    nodes = np.round(np.asarray(nodes), 6)
    for p in panels:
        for i in range(len(p)):
            a, b = tuple(nodes[p[i]]), tuple(nodes[p[(i + 1) % len(p)]])
            e = (min(a, b), max(a, b))
            key[e] = key.get(e, 0) + 1
    return key


def test_topside_closed():
    run = hr.read_run(synthetic.EXAMPLE2)
    nodes, panels = run.hulls[0]
    tn, tp = ve.topside(nodes, panels, freeboard=3.0)
    assert np.isclose(tn[:, 2].max(), 3.0)
    allnodes = np.vstack([nodes, tn])
    allp = [list(p) for p in panels] + [[j + len(nodes) for j in p] for p in tp]
    counts = edge_counts(allnodes, allp)
    top = edge_counts(tn, tp)
    # every edge of the topside, its bottom edges included (they are the hull waterline), is used twice
    assert all(counts[e] == 2 for e in top)
    assert sum(1 for e in counts if e[0][2] == 0.0 and e[1][2] == 0.0 and counts[e] == 1) == 0


def half_cylinder_run(tmp_path, radius=2.0, draft=3.0, nt=8, nz=3):
    """A half cylinder (y >= 0, ISY = 1) as a one-body run: its mirrored hull must have one closed waterline."""
    nodes, panels = [], []
    th = np.linspace(0.0, np.pi, nt + 1)
    zs = np.linspace(0.0, -draft, nz + 1)
    idx = {}
    for i, z in enumerate(zs):
        for j, t in enumerate(th):
            idx[i, j] = len(nodes) + 1
            nodes.append((radius * np.cos(t), radius * np.sin(t), z))
    for i in range(nz):
        for j in range(nt):
            panels.append((idx[i, j], idx[i + 1, j], idx[i + 1, j + 1], idx[i, j + 1]))
    ib = len(nodes) + 1
    nodes.append((0.0, 0.0, -draft))
    for j in range(nt):
        panels.append((idx[nz, j], ib, idx[nz, j + 1]))
    lines = ["    --------------Hull Mesh File---------------", "",
             "    # Number of Panels, Nodes, X-Symmetry and Y-Symmetry",
             "         %d         %d           0           1" % (len(panels), len(nodes)), "",
             "    # Start Definition of Node Coordinates"]
    lines += ["%5d %14.6f %14.6f %14.6f" % ((i + 1,) + tuple(n)) for i, n in enumerate(nodes)]
    lines += ["   # End Definition of Node Coordinates", "", "   # Start Definition of Node Relations"]
    lines += ["%5d %5d " % (i + 1, len(p)) + " ".join("%5d" % j for j in p) for i, p in enumerate(panels)]
    lines += ["   # End Definition of Node Relations", "", "    --------------End Hull Mesh File---------------"]
    mesh = tmp_path / "half.pnl"
    mesh.write_text("\n".join(lines) + "\n")
    synthetic.write_run(str(tmp_path / "run"), nbody=1, mesh=str(mesh))
    return hr.read_run(str(tmp_path / "run"))


def test_mirrored_mesh_one_closed_waterline_and_topside(tmp_path):
    run = half_cylinder_run(tmp_path)
    nodes, panels = run.hulls[0]
    loops = ve.waterline_loops(nodes, panels)
    assert len(loops) == 1 and len(loops[0]) == 16
    tn, tp = ve.topside(nodes, panels, freeboard=1.0)
    allnodes = np.vstack([nodes, tn])
    allp = [list(p) for p in panels] + [[j + len(nodes) for j in p] for p in tp]
    counts = edge_counts(allnodes, allp)
    assert all(counts[e] == 2 for e in edge_counts(tn, tp))


def test_topside_of_submerged_body_is_empty():
    nodes = np.array([[0, 0, -1], [1, 0, -1], [0, 1, -1], [0, 0, -2]], dtype=float)
    panels = [[0, 1, 2], [0, 3, 1], [0, 2, 3], [1, 3, 2]]
    tn, tp = ve.topside(nodes, panels, freeboard=1.0)
    assert tn.shape == (0, 3) and tp == []
