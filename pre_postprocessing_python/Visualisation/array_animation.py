"""
Animations of HAMS-MREL first-order runs (one body or several) in ParaView: a wave group passes the bodies, which move as
computed, with the scattered and radiated waves on the free surface.

Usage:
    python -I array_animation.py grid <run_dir> --x X0 X1 --y Y0 Y1 --spacing S [--omega W0 W1 DW] [--write]
                                      [--second-order]
    python -I array_animation.py hydrostatics <run_dir>
    python -I array_animation.py convert <run_dir> --out DIR --heading DEG [--omega0 W --sigma S --a0 A --x0 X
                                         --duration T --fps F --freeboard Z --second-order FILE.npz]
    python -I array_animation.py check <run_dir> --out DIR [--isol2 RUN_DIR] [--ring CX CY R [--ring-dr DR]]
    python -I array_animation.py check --synthetic --out DIR

grid: field points on z = 0 around the bodies (holes and two rings per body, field_grid.py); prints the frequency and
    field-point blocks of ControlFile.in, or writes them into it with --write.
hydrostatics: Hydrostatic[_b].in of every body as a freely floating uniform solid filling the submerged volume
    (hams_mesh.hydrostatics: mass rho V, centre of gravity at the centre of buoyancy, restoring from the panels, no
    external damping or restoring).
convert: time series for ParaView in DIR: surface_####.vtp (z and point array eta = the free-surface elevation,
    and eta_bodies = eta minus the incident wave: the waves scattered and radiated by the bodies),
    hulls_####.vtp and topsides_####.vtp (all bodies, moved as rigid bodies; point array body), the collections
    surface.pvd, hulls.pvd, topsides.pvd, amplitudes.npz and README.txt. The surface is the linear superposition over the
    run's frequencies of a Gaussian group (centre omega0, width sigma, peak a0 at the distance x0 along the heading at
    t = 0): eta = Re sum_n a_n [eta_D + sum_b sum_j xi_bj eta_R,bj] e^{-i w_n t}; with Wave_diffrac_solution = 2 the
    incident wave is added. One frequency gives a regular wave. A run without field points shows the incident wave only,
    labelled so. Topsides above z = 0 are drawn for the look only; the meshes are the wetted surface.
    With --second-order (a file of second_order.py, the same run and heading) the second-order elevation eta2 is added
    to eta and written as the point array eta2; eta_bodies stays first order (eta1 minus the incident wave).
check: the file conventions against exact answers (PNGs in DIR, exit 1 on any failure):
    A  incident wave: PressureElevationIncidence.6p (multi-body runs), and with --isol2 the difference of the
       diffraction files of the same run with Wave_diffrac_solution 1 and 2, against e^{i k (x cos b + y sin b)};
    B  radiated energy on the ring (CX, CY, R): 1/2 w^2 B_jj = 1/2 rho g c_g int |eta_R,j|^2 R dtheta for every body and
       mode at the frequencies with k R > 10, and with --ring-dr the radiated wave travels outward (phase grows by k DR);
    C  at the lowest frequency, if k R_body < 0.05, the heave of each body equals the incident elevation at its centre;
    D  (--synthetic) the file conventions round-trip on a synthetic run.
"""

import argparse
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import field_grid as fg  # noqa: E402
import hams_run as hr  # noqa: E402
import second_order as so  # noqa: E402
import vtk_export as ve  # noqa: E402
import wave_group as wg  # noqa: E402

LABEL_INCIDENT = "incident wave only"


# ---------------------------------------------------------------------------------------------------------------------
# Bodies

def body_geometry(run):
    """Per body: waterline centre (x, y), waterline radius, median panel size, draft, waterline loops (polygons)."""
    out = []
    for nodes, panels in run.hulls:
        wl = nodes[np.abs(nodes[:, 2]) < 1e-6]
        c = wl[:, :2].mean(axis=0) if len(wl) else nodes[:, :2].mean(axis=0)
        loops = [nodes[l][:, :2] for l in ve.waterline_loops(nodes, panels)]
        out.append({"centre": c, "radius": fg.waterline_radius(nodes, c), "panel": fg.median_panel_size(nodes, panels),
                    "draft": -nodes[:, 2].min(), "loops": loops})
    return out


# ---------------------------------------------------------------------------------------------------------------------
# grid

def cmd_grid(args):
    run = hr.read_run(args.run_dir)
    if args.write and run.nbody == 1:
        raise SystemExit("%s: a single-body run writes no radiated elevation for field points on z = 0 "
                         "(OutputPressureElevation_Radiation, src/PressureElevation.f90), so convert could not use "
                         "them; nothing written. Leave the field points out: convert then draws the moving body in "
                         "the incident wave." % args.run_dir)
    geo = body_geometry(run)
    pts = fg.make_grid(args.x, args.y, args.spacing, [(g["centre"], g["radius"], g["panel"]) for g in geo])
    if args.second_order:
        bad = fg.on_hull(pts, run.hulls)
        pts = pts[~bad]
        print("%d points within one panel size of a hull left out for the second-order field" % bad.sum())
    omega = run.omega if args.omega is None else np.arange(args.omega[0], args.omega[1] + 0.5 * args.omega[2],
                                                           args.omega[2])
    if args.write:
        path = os.path.join(args.run_dir, "Input", "ControlFile.in")
        with open(path) as f:
            text = f.read()
        with open(path, "w") as f:
            f.write(fg.replace_blocks(text, pts, omega, run.input_ftype, run.depth))
        print("%s: %d field points, %d frequencies written" % (path, len(pts), len(omega)))
    else:
        sys.stdout.write(fg.control_blocks(pts, omega, run.input_ftype, run.depth))
    return 0


# ---------------------------------------------------------------------------------------------------------------------
# hydrostatics

def cmd_hydrostatics(args):
    import hams_mesh
    run = hr.read_run(args.run_dir)
    for b, (nodes, panels) in enumerate(run.hulls):
        mesh = hams_mesh.Mesh()
        for p in panels:
            mesh.add([tuple(nodes[j]) for j in p])
        hydro = hams_mesh.hydrostatics(mesh, tuple(run.centres[b]))
        name = "Hydrostatic.in" if run.nbody == 1 else "Hydrostatic_%d.in" % (b + 1)
        hams_mesh.write_hydrostatic(os.path.join(args.run_dir, "Input", name), hydro)
        print("%s: mass %.6g kg, centre of gravity %s, C33 %.6g N/m" % (name, hydro["mass_matrix"][0, 0],
                                                                       np.round(hydro["cog"], 4), hydro["restoring"][2, 2]))
    return 0


# ---------------------------------------------------------------------------------------------------------------------
# convert

def heading_index(run, heading):
    d = np.abs(run.headings - heading)
    if d.min() > 1e-6:
        raise SystemExit("heading %g is not in the run; the run has %s" % (heading, ", ".join("%g" % h for h in
                                                                                             run.headings)))
    return int(np.argmin(d))


def surface_amplitudes(run, ih, geo):
    """Points (n, 3) and the complex surface per unit amplitude (nw, n), and whether it is the incident wave only."""
    xi = hr.read_motions(run)[:, ih]
    field = hr.read_field(run)
    pts = field["points"]
    if field["radiation_missing"]:
        raise SystemExit("%s: the run has no radiation rows for its field points on z = 0. A single-body run writes the "
                         "radiated elevation only for pressure points (OutputPressureElevation_Radiation, "
                         "src/PressureElevation.f90), so the waves radiated by the body would be missing from the "
                         "surface." % run.run_dir)
    if len(pts) == 0:
        k0 = hr.wave_number(np.array([np.median(run.omega)]), run.depth)[0]
        lam = 2 * np.pi / k0
        cs = np.array([g["centre"] for g in geo])
        pad = max(3 * lam, 50.0)
        pts = fg.make_grid((cs[:, 0].min() - pad, cs[:, 0].max() + pad), (cs[:, 1].min() - pad, cs[:, 1].max() + pad),
                           lam / 10.0, [(g["centre"], g["radius"], g["panel"]) for g in geo])
        return pts, wg.incident(pts, run.omega, run.headings[ih], run.depth), xi, True, None
    hat = field["eta_d"][:, ih, :] + np.einsum("nbj,nbjp->np", xi, field["eta_r"])
    if run.isol == 2:
        hat = hat + wg.incident(pts, run.omega, run.headings[ih], run.depth)
    # Close the gap between the innermost field points and the hull: the waterline nodes join the surface with the
    # value of the nearest field point (graphics only; field points on the hull itself are not computed).
    wl = np.vstack([np.column_stack([loop, np.zeros(len(loop))]) for g in geo for loop in g["loops"]] or
                   [np.zeros((0, 3))])
    src = np.arange(len(pts))
    if len(wl):
        near = np.argmin(np.linalg.norm(wl[:, None, :2] - pts[None, :, :2], axis=2), axis=1)
        pts = np.vstack([pts, wl])
        hat = np.hstack([hat, hat[:, near]])
        src = np.concatenate([src, near])
    return pts, hat, xi, False, src


def default_x0(run, ih, geo, omega0, sigma):
    """Group centre at t = 0: three envelope widths (c_g / sigma) upstream of the most upstream waterline."""
    b = np.radians(run.headings[ih])
    s = [g["centre"][0] * np.cos(b) + g["centre"][1] * np.sin(b) - g["radius"] for g in geo]
    cg = wg.group_velocity(np.array([omega0]), run.depth)[0]
    return min(s) - 3.0 * cg / sigma


def follow_weights(pts, geo, n_rest, spans):
    """For each body with a waterline: the surface points within spans[b] of its waterline and their weights, 1 on
    the waterline falling smoothly (cosine) to 0 at the span. The first n_rest points are field points, the rest
    waterline nodes (weight 1). Graphics only: a point keeps its computed elevation, it is only drawn where the hull
    moved it."""
    out = []
    xy = pts[:, :2]
    for b, g in enumerate(geo):
        if not g["loops"] or g["radius"] <= 0:
            continue
        span = spans[b]
        cand = np.where(np.hypot(*(xy - g["centre"]).T) < g["radius"] + span + 1e-9)[0]
        if not len(cand):
            continue
        wl = np.vstack(g["loops"])
        s = np.array([np.min(np.hypot(*(wl - xy[i]).T)) for i in cand])
        w = np.where(s < span, 0.5 * (1.0 + np.cos(np.pi * np.minimum(s, span) / span)), 0.0)
        w[cand >= n_rest] = np.where(s[cand >= n_rest] < 1e-6, 1.0, w[cand >= n_rest])
        keep = w > 0
        out.append((b, cand[keep], w[keep]))
    return out


def second_order_columns(path, run, ih, src):
    """The reduced second-order file, checked against the run, with cols: the column of the file behind each surface
    point (waterline nodes take the column of their nearest field point, as their first-order value)."""
    d = so.load(path)
    if abs(d["heading"] - run.headings[ih]) > 1e-6:
        raise SystemExit("%s is for heading %g, the movie for heading %g" % (path, d["heading"], run.headings[ih]))
    if len(d["omega"]) != len(run.omega) or np.max(np.abs(d["omega"] - run.omega)) > 1e-6 * run.omega.max():
        raise SystemExit("%s has other frequencies than the run" % path)
    if src is None:
        raise SystemExit("the run has no field points: no second-order surface")
    surface_ipt = np.where(np.abs(run.field_points[:, 2]) < 1e-6)[0] + 1
    col = {v: c for c, v in enumerate(d["ipt"])}
    missing = [int(v) for v in surface_ipt[src] if v not in col]
    if missing:
        raise SystemExit("%s has no rows for %d field points of the surface (the first is point %d); the second-order "
                         "run must have the same field points" % (path, len(set(missing)), missing[0]))
    d["cols"] = np.array([col[v] for v in surface_ipt[src]])
    d["content"] = "%d of %d difference and %d of %d sum pairs" % (d["have_m"].sum(), d["have_m"].size,
                                                                    d["have_p"].sum(), d["have_p"].size)
    return d


def surface_at(d, t):
    return wg.synthesise(d["amps"], d["eta_hat"], d["omega"], t)


def cmd_convert(args):
    run = hr.read_run(args.run_dir)
    ih = heading_index(run, args.heading)
    geo = body_geometry(run)
    pts, hat, xi, incident_only, src = surface_amplitudes(run, ih, geo)
    x0 = default_x0(run, ih, geo, args.omega0, args.sigma) if args.x0 is None else args.x0
    amps = wg.group_amplitudes(run.omega, args.omega0, args.sigma, args.a0, x0, run.headings[ih], run.depth)
    times = np.arange(int(round(args.duration * args.fps))) / float(args.fps)
    if len(run.omega) > 1:
        wg.assert_no_repeat(run.omega, args.duration)
    second = second_order_columns(args.second_order, run, ih, src) if args.second_order else None
    if second is not None:
        coef = so.coefficients(second["tm"], second["tp"], second["omega"], amps, tol=1e-6)
    os.makedirs(args.out, exist_ok=True)

    # free surface: one triangulation, holes at the waterlines
    nn = np.sort(np.linalg.norm(pts[:, None, :2] - pts[None, ::max(1, len(pts) // 400), :2], axis=2), axis=0)
    spacing = float(np.median(nn[1])) if len(pts) > 1 else 1.0
    holes = [loop for g in geo for loop in g["loops"]]
    tri = ve.triangulate_surface(pts[:, :2], [0.999 * (h - h.mean(axis=0)) + h.mean(axis=0) for h in holes],
                                 max_edge=3.0 * max(spacing, max(g["panel"] for g in geo)))
    tri_list = tri.tolist()
    # the surface edge follows the moving hull; the shift tapers off over max(2 R, 3 times the largest shift of the
    # body's waterline in the movie), so that the drawn surface does not fold over
    motions = [np.array([wg.synthesise(amps, xi[:, b, :], run.omega, t) for t in times]) for b in range(run.nbody)]
    spans = []
    for b, g in enumerate(geo):
        wl3 = np.column_stack([np.vstack(g["loops"]), np.zeros(sum(len(l) for l in g["loops"]))]) if g["loops"] \
            else np.zeros((0, 3))
        big = max([np.max(np.linalg.norm(wg.rigid_move(wl3, run.centres[b], m)[:, :2] - wl3[:, :2], axis=1))
                   for m in motions[b]] + [0.0]) if len(wl3) else 0.0
        spans.append(max(2.0 * g["radius"], 3.0 * big))
    follow = follow_weights(pts, geo, len(pts) - sum(len(h) for h in holes), spans)
    rest3 = np.column_stack([pts[:, :2], np.zeros(len(pts))])

    # hulls and topsides: all bodies in one file per frame
    freeboard = [args.freeboard if args.freeboard is not None else 0.5 * g["draft"] for g in geo]
    tops = [ve.topside(n, p, fb) for (n, p), fb in zip(run.hulls, freeboard)]

    def merged(parts):
        nodes, polys, body = [], [], []
        base = 0
        for b, (n, p) in enumerate(parts):
            nodes.append(n)
            polys += [[j + base for j in q] for q in p]
            body.append(np.full(len(n), b + 1.0))
            base += len(n)
        return nodes, polys, np.concatenate(body)

    hull_nodes, hull_polys, hull_body = merged(run.hulls)
    top_nodes, top_polys, top_body = merged(tops)
    field_data = {"label": LABEL_INCIDENT} if incident_only else None
    inc_hat = wg.incident(pts, run.omega, run.headings[ih], run.depth)     # for eta_bodies = eta - incident
    entries = {"surface": [], "hulls": [], "topsides": []}
    for k, t in enumerate(times):
        eta = wg.synthesise(amps, hat, run.omega, t)
        bodies = eta - wg.synthesise(amps, inc_hat, run.omega, t)
        arrays = {"eta": eta, "eta_bodies": bodies}
        if second is not None:
            eta2 = so.second_order_at(coef, t)[second["cols"]]
            eta = eta + eta2
            arrays = {"eta": eta, "eta_bodies": bodies, "eta2": eta2}
        motion = [motions[b][k] for b in range(run.nbody)]
        xy = pts[:, :2].copy()
        for b, idx, w in follow:      # the surface edge follows the moving hull, tapering off over 2 R
            shift = wg.rigid_move(rest3[idx], run.centres[b], motion[b])[:, :2] - pts[idx, :2]
            xy[idx] += w[:, None] * shift
        ve.write_vtp(os.path.join(args.out, "surface_%04d.vtp" % k), np.column_stack([xy, eta]), tri_list,
                     arrays, field_data)
        moved = [wg.rigid_move(n, run.centres[b], motion[b]) for b, n in enumerate(hull_nodes)]
        ve.write_vtp(os.path.join(args.out, "hulls_%04d.vtp" % k), np.vstack(moved), hull_polys, {"body": hull_body})
        moved = [wg.rigid_move(n, run.centres[b], motion[b]) for b, n in enumerate(top_nodes)]
        ve.write_vtp(os.path.join(args.out, "topsides_%04d.vtp" % k), np.vstack(moved), top_polys, {"body": top_body})
        for name in entries:
            entries[name].append((t, "%s_%04d.vtp" % (name, k)))
    for name, e in entries.items():
        ve.write_pvd(os.path.join(args.out, name + ".pvd"), e)
    np.savez(os.path.join(args.out, "amplitudes.npz"), omega=run.omega, amps=amps, eta_hat=hat, xi=xi, points=pts,
             triangles=tri)
    with open(os.path.join(args.out, "README.txt"), "w") as f:
        f.write("HAMS-MREL run: %s\nheading %g deg, %d frequencies %.4g to %.4g rad/s\n" % (
            os.path.abspath(args.run_dir), run.headings[ih], len(run.omega), run.omega.min(), run.omega.max()))
        f.write("wave group: omega0 %g rad/s, sigma %g rad/s, peak amplitude %g m at %.1f m along the heading at t = 0\n"
                % (args.omega0, args.sigma, args.a0, x0))
        f.write("%d frames, %g fps, %g s; true scale\n" % (len(times), args.fps, args.duration))
        f.write("surface: %s\n" % (LABEL_INCIDENT + " (the run has no field points)" if incident_only else
                                   "incident + scattered + radiated waves at the run's field points"))
        if second is not None:
            f.write("second order: eta2 from %s (%s), added to eta; partial: the quadratic part, the second-order "
                    "incident wave and the body-forced second-order potential where the run solved it, without the "
                    "free-surface-forced part, so it is incomplete near the bodies\n" % (
                        os.path.abspath(args.second_order), second["content"]))
        f.write("topsides (above z = 0) are drawn for the look only; the hull meshes are the wetted surface\n")
    print("%s: %d frames of the surface (%d points), %d bodies" % (args.out, len(times), len(pts), run.nbody))
    return 0


# ---------------------------------------------------------------------------------------------------------------------
# check

def read_damping(run):
    """Dimensional radiation damping B (nw, 6 nbody, 6 nbody) from AmssDamp.1 (WAMIT form B / (rho w L^k))."""
    d = np.loadtxt(os.path.join(run.run_dir, "Output", "Wamit_format", "AmssDamp.1"), ndmin=2)
    d = d[d[:, 0] > 0]
    n = 6 * run.nbody
    out = np.zeros((len(run.omega), n, n))
    w_rows = hr.to_omega(d[:, 0], run.output_ftype, run.depth)
    for r, w in zip(d, w_rows):
        iw = int(np.argmin(np.abs(run.omega - w)))
        if abs(run.omega[iw] - w) > 1e-4 * w:
            continue
        i, j = int(r[1]), int(r[2])
        k = 3 + ((i - 1) % 6 >= 3) + ((j - 1) % 6 >= 3)
        out[iw, i - 1, j - 1] = r[4] * hr.RHO * w * run.refl ** k
    return out


def _plot(path, title, xs, series, xlabel, ylabel):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 4))
    for label, y, style in series:
        ax.plot(xs, y, style, label=label, markersize=4)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def check_incident(run, out, isol2_dir, report):
    field = hr.read_field(run)
    pts = field["points"]
    if len(pts) == 0:
        report.append(("A", "skipped: no field points", True))
        return
    inc = np.stack([wg.incident(pts, run.omega, h, run.depth) for h in run.headings], axis=1)   # (nw, nh, np)
    cases = []
    if field["eta_i"] is not None:
        cases.append(("Incidence file", field["eta_i"]))
    if isol2_dir:
        run2 = hr.read_run(isol2_dir)
        if run2.isol != 2 or run.isol != 1:
            raise SystemExit("--isol2: the run must have Wave_diffrac_solution 1 and the other 2")
        cases.append(("ISOL 1 - ISOL 2", field["eta_d"] - hr.read_field(run2)["eta_d"]))
    if not cases:
        report.append(("A", "skipped: single-body run without --isol2", True))
        return
    for name, val in cases:
        err = np.max(np.abs(val - inc))
        ok = err < 1e-4 * max(1.0, np.max(np.abs(inc)))
        report.append(("A", "%s vs analytic incident: max |difference| %.2e" % (name, err), ok))
        x = np.arange(val.shape[-1])
        _plot(os.path.join(out, "check_A_%s.png" % ("incidence" if name.startswith("Inc") else "isol")),
              "Check A: incident wave, %.3g rad/s, heading %g deg" % (run.omega[-1], run.headings[0]), x,
              [("HAMS-MREL (%s), real part" % name, val[-1, 0].real, "o"),
               ("analytic e^{ik(x cos b + y sin b)}, real part", inc[-1, 0].real, "-")], "field point", "eta / A")


def check_radiation(run, out, ring, ring_dr, report):
    field = hr.read_field(run)
    pts = field["points"]
    if field["radiation_missing"]:
        report.append(("B", "skipped: the file has no radiation rows at the elevation points (single-body run)", True))
        return
    cx, cy, r = ring
    d = np.hypot(pts[:, 0] - cx, pts[:, 1] - cy)
    on = np.abs(d - r) < 1e-3
    if on.sum() < 36:
        report.append(("B", "skipped: fewer than 36 field points on the ring", True))
        return
    th = np.arctan2(pts[on, 1] - cy, pts[on, 0] - cx)
    order = np.argsort(th)
    th = th[order]
    dth = np.diff(np.concatenate([th, [th[0] + 2 * np.pi]]))
    B = read_damping(run)
    cg = wg.group_velocity(run.omega, run.depth)
    rows, x = [], []
    kr = hr.wave_number(run.omega, run.depth) * r
    for iw, w in enumerate(run.omega):
        if kr[iw] < 10.0:
            continue           # the ring must be in the far field of the radiated wave
        for b in range(run.nbody):
            for j in (0, 2):
                e = field["eta_r"][iw, b, j][on][order]
                flux = 0.5 * hr.RHO * hr.G * cg[iw] * np.sum(0.5 * (np.abs(e) ** 2 + np.abs(np.roll(e, -1)) ** 2)
                                                             * dth) * r
                power = 0.5 * w ** 2 * B[iw, 6 * b + j, 6 * b + j]
                rows.append((w, b + 1, j + 1, power, flux))
                x.append(len(x))
    if not rows:
        report.append(("B", "skipped: no frequency with k R > 10 on the ring", True))
        return
    rows = np.array(rows)
    big = rows[:, 3] > 1e-3 * rows[:, 3].max()
    rel = np.abs(rows[:, 4] - rows[:, 3]) / np.maximum(rows[:, 3], 1e-30)
    ok = bool(np.all(rel[big] < 0.03))
    report.append(("B", "radiated energy on the ring: max relative difference %.2e over %d cases" % (rel[big].max(),
                                                                                                    big.sum()), ok))
    _plot(os.path.join(out, "check_B_energy.png"), "Check B: radiated power, surge and heave of each body",
          np.arange(len(rows)), [("HAMS-MREL damping, 1/2 w^2 B_jj", rows[:, 3], "o"),
                                 ("HAMS-MREL field, 1/2 rho g c_g int |eta_R|^2 R dtheta", rows[:, 4], "x")],
          "case (frequency, body, mode)", "power per unit motion^2 (W/m^2)")
    if ring_dr:
        on2 = np.abs(d - (r + ring_dr)) < 1e-3
        if on2.sum() >= 1:
            k = hr.wave_number(run.omega, run.depth)
            i2 = np.where(on2)[0][0]
            i1 = np.where(on)[0][np.argmin(np.abs(np.arctan2(pts[on, 1] - cy, pts[on, 0] - cx)
                                                  - np.arctan2(pts[i2, 1] - cy, pts[i2, 0] - cx)))]
            dph = np.angle(field["eta_r"][:, 0, 2, i2] / field["eta_r"][:, 0, 2, i1])
            exp = np.angle(np.exp(1j * k * ring_dr))
            err = np.abs(np.angle(np.exp(1j * (dph - exp))))
            ok2 = bool(np.all(err < 0.15))
            report.append(("B", "outgoing radiated wave: phase step over DR within %.3f rad of +k DR" % err.max(), ok2))


def check_low_frequency(run, out, report):
    iw = int(np.argmin(run.omega))
    k = hr.wave_number(np.array([run.omega[iw]]), run.depth)[0]
    geo = body_geometry(run)
    if k * max(g["radius"] for g in geo) > 0.05:
        report.append(("C", "skipped: lowest frequency not low enough (k R > 0.05)", True))
        return
    xi = hr.read_motions(run)
    vals, refs = [], []
    for ih, h in enumerate(run.headings):
        for b, g in enumerate(geo):
            c = np.array([[g["centre"][0], g["centre"][1], 0.0]])
            refs.append(wg.incident(c, run.omega[iw:iw + 1], h, run.depth)[0, 0])
            vals.append(xi[iw, ih, b, 2])
    vals, refs = np.array(vals), np.array(refs)
    err_m = np.max(np.abs(np.abs(vals) - 1.0))
    err_p = np.degrees(np.max(np.abs(np.angle(vals / refs))))
    ok = err_m < 0.02 and err_p < 3.0
    report.append(("C", "heave at %.3g rad/s: |xi3| within %.3f of 1, phase within %.2f deg of the incident wave"
                   % (run.omega[iw], err_m, err_p), ok))
    x = np.arange(len(vals))
    _plot(os.path.join(out, "check_C_heave.png"), "Check C: heave at %.3g rad/s vs incident elevation" % run.omega[iw],
          x, [("HAMS-MREL heave, phase (deg)", np.degrees(np.angle(vals)), "o"),
              ("analytic incident at the body centre, phase (deg)", np.degrees(np.angle(refs)), "x")],
          "case (heading, body)", "phase (deg)")


def check_synthetic(out, report):
    sys.path.insert(0, os.path.join(HERE, "tests"))
    import synthetic
    ok = True
    for nbody, sep in ((1, None), (3, 0), (3, 1)):
        d = tempfile.mkdtemp(dir=out)
        true = synthetic.write_run(os.path.join(d, "run"), nbody=nbody, separate=sep)
        run = hr.read_run(os.path.join(d, "run"))
        f = hr.read_field(run)
        for got, want in ((hr.read_motions(run), true["xi"]), (f["eta_d"], true["eta_d"]), (f["eta_r"], true["eta_r"])):
            ok &= bool(np.max(np.abs(got - want)) <= 2e-6 * np.max(np.abs(want)))
    report.append(("D", "synthetic round trip of the file conventions (1 body; 3 bodies, both layouts)", ok))


def cmd_check(args):
    os.makedirs(args.out, exist_ok=True)
    report = []
    if args.synthetic:
        check_synthetic(args.out, report)
    else:
        run = hr.read_run(args.run_dir)
        check_incident(run, args.out, args.isol2, report)
        if args.ring:
            check_radiation(run, args.out, args.ring, args.ring_dr, report)
        check_low_frequency(run, args.out, report)
    with open(os.path.join(args.out, "check_report.txt"), "w") as f:
        for name, text, ok in report:
            line = "%s %s: %s" % (name, "PASS" if ok else "FAIL", text)
            print(line)
            f.write(line + "\n")
    return 0 if all(ok for _, _, ok in report) else 1


# ---------------------------------------------------------------------------------------------------------------------

def parser():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    sub = p.add_subparsers(dest="cmd")
    g = sub.add_parser("grid")
    g.add_argument("run_dir")
    g.add_argument("--x", type=float, nargs=2, required=True)
    g.add_argument("--y", type=float, nargs=2, required=True)
    g.add_argument("--spacing", type=float, required=True)
    g.add_argument("--omega", type=float, nargs=3, metavar=("W0", "W1", "DW"))
    g.add_argument("--write", action="store_true")
    g.add_argument("--second-order", action="store_true",
                   help="leave out the points the second-order field (qtf_field = 1) rejects as on a hull")
    h = sub.add_parser("hydrostatics")
    h.add_argument("run_dir")
    c = sub.add_parser("convert")
    c.add_argument("run_dir")
    c.add_argument("--out", required=True)
    c.add_argument("--heading", type=float, required=True)
    c.add_argument("--omega0", type=float, default=1.0)
    c.add_argument("--sigma", type=float, default=0.1)
    c.add_argument("--a0", type=float, default=1.0)
    c.add_argument("--x0", type=float)
    c.add_argument("--duration", type=float, default=60.0)
    c.add_argument("--fps", type=float, default=30.0)
    c.add_argument("--freeboard", type=float)
    c.add_argument("--second-order", help="reduced QTF_Field.txt of second_order.py: adds the second-order elevation")
    k = sub.add_parser("check")
    k.add_argument("run_dir", nargs="?")
    k.add_argument("--out", required=True)
    k.add_argument("--isol2")
    k.add_argument("--ring", type=float, nargs=3, metavar=("CX", "CY", "R"))
    k.add_argument("--ring-dr", type=float)
    k.add_argument("--synthetic", action="store_true")
    return p


def main(argv=None):
    args = parser().parse_args(argv)
    if args.cmd == "grid":
        return cmd_grid(args)
    if args.cmd == "hydrostatics":
        return cmd_hydrostatics(args)
    if args.cmd == "convert":
        return cmd_convert(args)
    if args.cmd == "check":
        if not args.synthetic and not args.run_dir:
            raise SystemExit("check needs a run folder or --synthetic")
        return cmd_check(args)
    parser().print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
