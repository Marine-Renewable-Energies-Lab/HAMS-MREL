"""
ParaView files for animations: ASCII XML PolyData (.vtp) and time collections (.pvd), the free-surface triangulation
with holes at the bodies, and a drawn topside above the waterline (graphics only: the meshes are the wetted surface).
"""

import numpy as np
from scipy.spatial import Delaunay


def _arr(values, fmt):
    return " ".join(fmt % v for v in np.ravel(values))


def write_vtp(path, points, polys, point_data=None, field_data=None):
    """PolyData with the points (n, 3), the polygons (lists of point indices), point arrays (name -> (n,) floats) and
    field strings (name -> text, stored as a character array, e.g. a label)."""
    points = np.asarray(points, dtype=float)
    conn = [j for p in polys for j in p]
    offs = np.cumsum([len(p) for p in polys])
    out = ['<?xml version="1.0"?>', '<VTKFile type="PolyData" version="0.1" byte_order="LittleEndian">', "<PolyData>"]
    if field_data:
        out.append("<FieldData>")
        for k, v in field_data.items():
            codes = [ord(c) for c in v]
            out.append('<DataArray type="UInt8" Name="%s" NumberOfTuples="%d" format="ascii">%s</DataArray>'
                       % (k, len(codes), " ".join(str(c) for c in codes)))
        out.append("</FieldData>")
    out.append('<Piece NumberOfPoints="%d" NumberOfVerts="0" NumberOfLines="0" NumberOfStrips="0" NumberOfPolys="%d">'
               % (len(points), len(polys)))
    if point_data:
        out.append('<PointData Scalars="%s">' % list(point_data)[0])
        for k, v in point_data.items():
            out.append('<DataArray type="Float64" Name="%s" format="ascii">%s</DataArray>' % (k, _arr(v, "%.7g")))
        out.append("</PointData>")
    out.append('<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">%s</DataArray></Points>'
               % _arr(points, "%.7g"))
    out.append('<Polys><DataArray type="Int64" Name="connectivity" format="ascii">%s</DataArray>'
               '<DataArray type="Int64" Name="offsets" format="ascii">%s</DataArray></Polys>'
               % (" ".join(str(j) for j in conn), " ".join(str(o) for o in offs)))
    out += ["</Piece>", "</PolyData>", "</VTKFile>"]
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def write_pvd(path, entries):
    """A time collection: entries are (time, file relative to the .pvd)."""
    out = ['<?xml version="1.0"?>', '<VTKFile type="Collection" version="0.1" byte_order="LittleEndian">',
           "<Collection>"]
    out += ['<DataSet timestep="%.6g" group="" part="0" file="%s"/>' % (t, f) for t, f in entries]
    out += ["</Collection>", "</VTKFile>"]
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def _inside(poly, pts):
    """Even-odd test of the points (m, 2) against a closed polygon (n, 2)."""
    x, y = pts[:, 0], pts[:, 1]
    inside = np.zeros(len(pts), dtype=bool)
    px, py = poly[:, 0], poly[:, 1]
    qx, qy = np.roll(px, -1), np.roll(py, -1)
    for a, b, c, d in zip(px, py, qx, qy):
        cross = ((b > y) != (d > y))
        with np.errstate(divide="ignore", invalid="ignore"):
            xint = a + (y - b) * (c - a) / (d - b)
        inside ^= cross & (x < xint)
    return inside


def triangulate_surface(points_xy, holes, max_edge):
    """Triangles (m, 3) of the free-surface points: Delaunay, without the triangles whose centroid is inside a hole
    (a body's waterline polygon) or whose longest edge exceeds max_edge (the outer concave parts and the spans across a
    hole)."""
    pts = np.asarray(points_xy, dtype=float)
    tri = Delaunay(pts).simplices
    p = pts[tri]
    longest = np.max(np.stack([np.linalg.norm(p[:, i] - p[:, (i + 1) % 3], axis=1) for i in range(3)]), axis=0)
    keep = longest <= max_edge
    cen = p.mean(axis=1)
    for h in holes:
        keep &= ~_inside(np.asarray(h, dtype=float), cen)
    return tri[keep]


def waterline_loops(nodes, panels, tol=1e-6):
    """Closed loops of node indices along the boundary edges of the hull at z = 0 (edges used by one panel only)."""
    nodes = np.asarray(nodes, dtype=float)
    count = {}
    for p in panels:
        for i in range(len(p)):
            a, b = p[i], p[(i + 1) % len(p)]
            e = (min(a, b), max(a, b))
            count[e] = count.get(e, 0) + 1
    nxt = {}
    for (a, b), n in count.items():
        if n == 1 and abs(nodes[a, 2]) < tol and abs(nodes[b, 2]) < tol:
            nxt.setdefault(a, []).append(b)
            nxt.setdefault(b, []).append(a)
    loops, seen = [], set()
    for start in nxt:
        if start in seen:
            continue
        loop, prev, cur = [start], None, start
        seen.add(start)
        while True:
            cand = [j for j in nxt[cur] if j != prev]
            if not cand or cand[0] == start:
                break
            prev, cur = cur, cand[0]
            if cur in seen:
                break
            loop.append(cur)
            seen.add(cur)
        loops.append(loop)
    return loops


def topside(nodes, panels, freeboard):
    """Drawn hull above the waterline: each waterline loop extruded to z = freeboard, and a deck (a fan from the loop
    centroid) closing the outer loop. Graphics only. Returns (nodes (n, 3), panels) of the topside alone, its first
    nodes being copies of the waterline nodes."""
    nodes = np.asarray(nodes, dtype=float)
    loops = waterline_loops(nodes, panels)
    out_nodes, out_panels = [], []
    for li, loop in enumerate(loops):
        base = len(out_nodes)
        n = len(loop)
        for j in loop:
            out_nodes.append(nodes[j])
        for j in loop:
            out_nodes.append(nodes[j] + [0.0, 0.0, freeboard])
        for i in range(n):
            a, b = i, (i + 1) % n
            out_panels.append([base + a, base + b, base + n + b, base + n + a])
        if li == 0 or len(loops) == 1:
            c = np.mean([nodes[j] for j in loop], axis=0) + [0.0, 0.0, freeboard]
            ic = len(out_nodes)
            out_nodes.append(c)
            for i in range(n):
                out_panels.append([base + n + (i + 1) % n, base + n + i, ic])
    return np.array(out_nodes), out_panels
