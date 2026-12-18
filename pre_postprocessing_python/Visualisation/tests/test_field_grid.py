"""Tests of field_grid.py: no point inside the holes around the bodies, rings present, the blocks of ControlFile.in in
the run's frequency type, and the blocks read back by hams_run.read_control."""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import field_grid as fg  # noqa: E402
import hams_run as hr  # noqa: E402
import synthetic  # noqa: E402

BODIES = [((0.0, 0.0), 4.5, 1.0), ((54.0, 0.0), 4.5, 1.0)]


def test_no_point_inside_holes():
    pts = fg.make_grid((-50, 100), (-40, 40), 5.0, BODIES)
    assert np.all(pts[:, 2] == 0.0)
    for (c, r, h) in BODIES:
        d = np.hypot(pts[:, 0] - c[0], pts[:, 1] - c[1])
        assert d.min() >= r + 0.5 * h - 1e-9


def test_rings_present():
    pts = fg.make_grid((-50, 100), (-40, 40), 5.0, BODIES)
    for (c, r, h) in BODIES:
        d = np.hypot(pts[:, 0] - c[0], pts[:, 1] - c[1])
        rings = [np.sum(np.abs(d - (r + f * h)) < 1e-9) for f in (0.5, 1.5, 3.0)]
        # about one panel size apart along each ring
        assert all(n >= int(2 * np.pi * (r + f * h) / h) for n, f in zip(rings, (0.5, 1.5, 3.0)))


def test_waterline_radius_and_panel_size():
    run = hr.read_run(synthetic.EXAMPLE2)
    nodes, panels = run.hulls[0]
    r = fg.waterline_radius(nodes, run.centres[0][:2])
    assert 4.4 < r < 4.6
    assert 0.3 < fg.median_panel_size(nodes, panels) < 3.0


def test_periods_written_for_type_4():
    pts = fg.make_grid((-20, 20), (-20, 20), 10.0, [])
    txt = fg.control_blocks(pts, np.array([1.0, 2.0]), 4, 14.5)
    assert "Number_of_frequencies" in txt and "%.10g" % (2 * np.pi) in txt and "%.10g" % np.pi in txt


def test_blocks_parse_back(tmp_path):
    synthetic.write_run(str(tmp_path / "run"), nbody=2, ftype=4)
    path = tmp_path / "run" / "Input" / "ControlFile.in"
    pts = fg.make_grid((-60, 120), (-50, 50), 10.0, BODIES)
    w = np.linspace(0.7, 1.3, 41)
    new = fg.replace_blocks(path.read_text(), pts, w, 4, 14.5)
    path.write_text(new)
    run = hr.read_control(str(path))
    assert np.allclose(run.omega, w, rtol=1e-9)
    assert np.allclose(run.field_points, pts, atol=1e-6)
