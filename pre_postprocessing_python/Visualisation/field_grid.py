"""
Field points on the free surface z = 0 for an animation: a rectangle around the bodies with a hole at each body, and two
rings of points per body so that the surface meets the hull cleanly. The ControlFile.in blocks for these points and for a
frequency list are written in the fixed columns that ReadControlFile reads (src/InputFiles.f90; docs/input_files.md).
"""

import numpy as np

from hams_run import from_omega


def waterline_radius(nodes, centre_xy):
    """Largest horizontal distance of the waterline nodes (|z| < 1e-6) from the body centre."""
    nodes = np.asarray(nodes, dtype=float)
    wl = nodes[np.abs(nodes[:, 2]) < 1e-6]
    if len(wl) == 0:
        return 0.0            # a fully submerged body: no hole needed
    return float(np.max(np.hypot(wl[:, 0] - centre_xy[0], wl[:, 1] - centre_xy[1])))


def median_panel_size(nodes, panels):
    """Median of the longest edge of each panel."""
    nodes = np.asarray(nodes, dtype=float)
    sizes = []
    for p in panels:
        q = nodes[list(p)]
        sizes.append(max(np.linalg.norm(q[i] - q[(i + 1) % len(q)]) for i in range(len(q))))
    return float(np.median(sizes))


def make_grid(x_range, y_range, spacing, bodies):
    """Points (n, 3) at z = 0: the rectangle at the spacing, without the points near a body, plus three rings per body at
    0.5, 1.5 and 3 panel sizes outside its waterline radius, with points about one panel size apart (at least 12), so
    that the surface follows the waves scattered and radiated close to the hull. The inner ring stays half a panel size
    off the hull, as field points much closer to a panel than its size are not accurate.
    bodies: list of (centre_xy, radius, panel_size); a body of radius 0 (submerged) gets no hole and no ring."""
    xs = np.arange(x_range[0], x_range[1] + 0.5 * spacing, spacing)
    ys = np.arange(y_range[0], y_range[1] + 0.5 * spacing, spacing)
    gx, gy = np.meshgrid(xs, ys, indexing="ij")
    pts = np.column_stack([gx.ravel(), gy.ravel()])
    keep = np.ones(len(pts), dtype=bool)
    rings = []
    for (c, r, h) in bodies:
        if r <= 0:
            continue
        keep &= np.hypot(pts[:, 0] - c[0], pts[:, 1] - c[1]) >= r + 3.0 * h + 0.5 * spacing
        for rr in (r + 0.5 * h, r + 1.5 * h, r + 3.0 * h):
            n = max(12, int(np.ceil(2 * np.pi * rr / min(spacing, h))))
            th = 2 * np.pi * np.arange(n) / n
            rings.append(np.column_stack([c[0] + rr * np.cos(th), c[1] + rr * np.sin(th)]))
    pts = pts[keep]
    if rings:
        pts = np.vstack([pts] + rings)
    # a ring point that falls inside another body's hole is dropped
    ok = np.ones(len(pts), dtype=bool)
    for (c, r, h) in bodies:
        if r > 0:
            ok &= np.hypot(pts[:, 0] - c[0], pts[:, 1] - c[1]) >= r + 0.5 * h - 1e-9
    pts = pts[ok]
    return np.column_stack([pts, np.zeros(len(pts))])


def on_hull(points, hulls):
    """Points the second-order field (qtf_field = 1) rejects as on a hull: closer to a panel centroid than the
    panel's longest side (QTFField.f90; the size PNSZ of NormalProcess.f90). hulls: list of (nodes, panels), placed."""
    pts = np.asarray(points, dtype=float).reshape(-1, 3)
    bad = np.zeros(len(pts), dtype=bool)
    for nodes, panels in hulls:
        nodes = np.asarray(nodes, dtype=float)
        for q in panels:
            v = nodes[q]
            size = np.max(np.linalg.norm(v - np.roll(v, -1, axis=0), axis=1))
            bad |= np.linalg.norm(pts - v.mean(axis=0), axis=1) < size
    return bad


def frequency_lines(omega, ftype, depth):
    vals = from_omega(omega, ftype, depth)
    return ["    Number_of_frequencies %16d" % len(vals), "    " + " ".join("%.10g" % v for v in vals)]


def field_lines(points):
    out = ["    Number_of_field_points %16d" % len(points)]
    out += ["    %.6f    %.6f    %.6f    Global_coords_point_%d" % (p[0], p[1], p[2], i + 1)
            for i, p in enumerate(points)]
    return out


def control_blocks(points, omega, ftype, depth):
    """The frequency block and the field-point block, as text to paste into ControlFile.in."""
    return "\n".join(frequency_lines(omega, ftype, depth) + [""] + field_lines(points)) + "\n"


def replace_blocks(text, points, omega, ftype, depth):
    """ControlFile.in text with its frequency list and its field points replaced (everything else unchanged)."""
    lines = text.splitlines()
    out = []
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if s.startswith("Number_of_frequencies"):
            n = int(s.split()[1])
            if n > 0:
                cnt, j = 0, i + 1
                while cnt < n:
                    cnt += len(lines[j].split())
                    j += 1
            else:
                j = i + 3
            out += frequency_lines(omega, ftype, depth)
            i = j
            continue
        if s.startswith("Number_of_field_points"):
            n = int(s.split()[1])
            out += field_lines(points)
            i += 1 + n
            continue
        out.append(lines[i])
        i += 1
    return "\n".join(out) + "\n"
