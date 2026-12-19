"""
Read a first-order HAMS-MREL run (one body or several) into complex amplitudes for animation.

A run folder has Input/ (ControlFile.in, HullMesh[_b].pnl, Hydrostatic[_b].in) and Output/Wamit_format/ (Motion.4 and the
field-point files PressureElevation*.6p). Everything returned here is in the time factor e^{-i omega t}, per unit wave
amplitude, with lengths in metres and rotations in radians: the WAMIT-format conventions of the files are undone in the
functions motion_from_file, diffraction_from_file and radiation_from_file (see docs/output_files.md, WAMIT Format).

    run = read_run("examples/example2_multi_bodies_wave_fields")
    xi = read_motions(run)          # (nw, nh, nbody, 6)
    field = read_field(run)         # eta_d (nw, nh, nfp), eta_r (nw, nbody, 6, nfp), eta_i (nw, nh, nfp) or None
"""

import os
import sys

import numpy as np

_MESH_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "HAMS_InputOutput", "Input", "Mesh")
if _MESH_DIR not in sys.path:
    sys.path.insert(0, _MESH_DIR)
import hams_mesh  # noqa: E402

G = 9.80665        # as src/WavDynMods.f90
RHO = 1000.0


# ---------------------------------------------------------------------------------------------------------------------
# Frequencies

def wave_number(omega, depth, g=G):
    """Wave number of omega (rad/s) at the depth; deep water when depth < 0."""
    omega = np.atleast_1d(np.asarray(omega, dtype=float))
    k0 = omega ** 2 / g
    if depth is None or depth < 0:
        return k0
    if np.all(k0 * depth > 20.0):
        return k0                      # tanh(kh) = 1 to machine precision
    k = np.where(k0 * depth > 1.0, k0, omega / np.sqrt(g * depth))
    for _ in range(100):
        f = g * k * np.tanh(k * depth) - omega ** 2
        df = g * np.tanh(k * depth) + g * k * depth / np.cosh(np.minimum(k * depth, 300.0)) ** 2
        step = f / df
        k = k - step
        if np.all(np.abs(step) < 1e-14 * np.maximum(k, 1e-30)):
            break
    return k


def to_omega(values, ftype, depth, g=G):
    """Frequencies of a ControlFile.in or output column as omega (rad/s). Types as Input_frequency_type in
    docs/input_files.md: 1 deep-water wave number, 2 finite-depth wave number, 3 frequency, 4 period, 5 wavelength."""
    v = np.atleast_1d(np.asarray(values, dtype=float))
    if ftype == 1:
        return np.sqrt(g * v)
    if ftype == 2:
        return np.sqrt(g * v * (np.tanh(v * depth) if depth > 0 else 1.0))
    if ftype == 3:
        return v
    if ftype == 4:
        return 2.0 * np.pi / v
    if ftype == 5:
        return to_omega(2.0 * np.pi / v, 2, depth, g)
    raise ValueError("frequency type %r is not 1 to 5" % ftype)


def from_omega(omega, ftype, depth, g=G):
    """Inverse of to_omega."""
    w = np.atleast_1d(np.asarray(omega, dtype=float))
    if ftype == 1:
        return w ** 2 / g
    if ftype == 2:
        return wave_number(w, depth, g)
    if ftype == 3:
        return w
    if ftype == 4:
        return 2.0 * np.pi / w
    if ftype == 5:
        return 2.0 * np.pi / wave_number(w, depth, g)
    raise ValueError("frequency type %r is not 1 to 5" % ftype)


# ---------------------------------------------------------------------------------------------------------------------
# ControlFile.in

def _num(s):
    return float(s.replace("D", "E").replace("d", "e"))


def _after(line, key):
    return line.split(key, 1)[1].split()


class Run(object):
    """The parts of a run that an animation needs. See read_run."""

    def __init__(self):
        self.run_dir = ""
        self.nbody = 1
        self.depth = -1.0
        self.input_ftype = 3
        self.output_ftype = 3
        self.omega = np.zeros(0)
        self.headings = np.zeros(0)
        self.lcs = np.zeros((1, 4))
        self.centres = np.zeros((1, 3))
        self.refl = 1.0
        self.isol = 1
        self.field_points = np.zeros((0, 3))
        self.separate = False
        self.gen_mod = False
        self.hulls = []


def read_control(path):
    """Parse ControlFile.in by its keywords (the same lines ReadControlFile reads, src/InputFiles.f90)."""
    run = Run()
    with open(path) as f:
        lines = f.read().splitlines()
    nbody = 1
    lcs, centres = {}, {}
    nfreq = None
    freqs, wmin, dw = [], None, None
    nhead, heads, bmin, db = None, [], None, None
    i = 0
    while i < len(lines):
        line = lines[i]
        s = line.strip()
        if s.startswith("Waterdepth"):
            run.depth = _num(_after(line, "Waterdepth")[0])
        elif s.startswith("Input_frequency_type"):
            run.input_ftype = int(_after(line, "Input_frequency_type")[0])
        elif s.startswith("Output_frequency_type"):
            run.output_ftype = int(_after(line, "Output_frequency_type")[0])
        elif s.startswith("Number_of_frequencies"):
            nfreq = int(_after(line, "Number_of_frequencies")[0])
            if nfreq > 0:
                vals = []
                while len(vals) < nfreq:
                    i += 1
                    vals += [_num(v) for v in lines[i].split()]
                freqs = vals[:nfreq]
            else:
                wmin = _num(lines[i + 1].split()[-1])
                dw = _num(lines[i + 2].split()[-1])
                i += 2
        elif s.startswith("Number_of_bodies"):
            nbody = int(_after(line, "Number_of_bodies")[0])
        elif s.startswith("LCS_"):
            b = int(s.split()[0][4:])
            lcs[b] = [float(v) for v in s.split()[1:5]]
        elif s.startswith("Number_of_headings"):
            nhead = int(_after(line, "Number_of_headings")[0])
            if nhead > 0:
                vals = []
                while len(vals) < nhead:
                    i += 1
                    vals += [_num(v) for v in lines[i].split()]
                heads = vals[:nhead]
            else:
                bmin = _num(lines[i + 1].split()[-1])
                db = _num(lines[i + 2].split()[-1])
                i += 2
        elif s.startswith("Reference_body_center"):
            parts = s.split()
            tag = parts[0]
            b = int(tag.split("_")[-1]) if tag[-1].isdigit() else 1
            centres[b] = [float(v) for v in parts[1:4]]
        elif s.startswith("Reference_body_length"):
            run.refl = _num(_after(line, "Reference_body_length")[0])
        elif s.startswith("Wave_diffrac_solution"):
            run.isol = int(_after(line, "Wave_diffrac_solution")[0])
        elif s.startswith("Number_of_field_points"):
            nfp = int(_after(line, "Number_of_field_points")[0])
            pts = []
            for j in range(nfp):
                pts.append([_num(v) for v in lines[i + 1 + j].split()[:3]])
            run.field_points = np.array(pts, dtype=float).reshape(-1, 3)
            i += nfp
        elif "separate" in s.lower() and "wamit" in s.lower():
            run.separate = int(s.split()[-1]) == 1
        i += 1
    if nfreq is None or nhead is None:
        raise ValueError("%s: no frequency or heading block" % path)
    if nfreq < 0:
        freqs = [wmin + j * dw for j in range(-nfreq)]
    if nhead < 0:
        heads = [bmin + j * db for j in range(-nhead)]
    run.nbody = nbody
    run.omega = to_omega(freqs, run.input_ftype, run.depth)
    run.headings = np.array(heads, dtype=float)
    run.lcs = np.array([lcs.get(b, [0.0, 0.0, 0.0, 0.0]) for b in range(1, nbody + 1)], dtype=float)
    run.centres = np.array([centres.get(b, [0.0, 0.0, 0.0]) for b in range(1, nbody + 1)], dtype=float)
    if nbody == 1:
        run.separate = False      # as ReadControlFile
    return run


# ---------------------------------------------------------------------------------------------------------------------
# Meshes

def mirrored(nodes, panels, isx, isy):
    """Full hull of a half or quarter mesh: ISX = 1 adds the image in x -> -x, ISY = 1 the image in y -> -y. The node
    order of an image panel is reversed so its normal stays on the same side of the surface."""
    nodes = np.asarray(nodes, dtype=float)
    out_nodes, out_panels = [nodes], [list(p) for p in panels]
    signs = [(1.0, 1.0)]
    if isx:
        signs.append((-1.0, 1.0))
    if isy:
        signs += [(sx, -1.0) for sx, _ in list(signs)]
    n = len(nodes)
    for k, (sx, sy) in enumerate(signs[1:], start=1):
        out_nodes.append(nodes * np.array([sx, sy, 1.0]))
        flip = (sx * sy) < 0
        for p in panels:
            q = [j + k * n for j in p]
            out_panels.append(q[::-1] if flip else q)
    if len(signs) == 1:
        return np.vstack(out_nodes), out_panels
    # the images share the nodes on the symmetry planes: merge coincident nodes so the hull is one closed surface
    allnodes = np.vstack(out_nodes)
    scale = max(1.0, np.abs(allnodes).max())
    key = np.round(allnodes / scale, 9)
    _, first, inverse = np.unique(key, axis=0, return_index=True, return_inverse=True)
    order = np.argsort(first)
    new = np.empty(len(order), dtype=int)
    new[order] = np.arange(len(order))
    remap = new[np.ravel(inverse)]
    return allnodes[first[order]], [[int(remap[j]) for j in p] for p in out_panels]


def place(nodes, lcs):
    """Body mesh in its local frame to global, as ReadBodyMeshMulti (src/ReadPanelMeshMulti.f90): rotation by the LCS
    angle (radians) about z, then the LCS translation."""
    x0, y0, z0, ang = lcs
    c, s = np.cos(ang), np.sin(ang)
    n = np.asarray(nodes, dtype=float)
    return np.column_stack([x0 + c * n[:, 0] - s * n[:, 1], y0 + s * n[:, 0] + c * n[:, 1], z0 + n[:, 2]])


def read_hulls(run):
    inp = os.path.join(run.run_dir, "Input")
    hulls = []
    for b in range(1, run.nbody + 1):
        name = "HullMesh.pnl" if run.nbody == 1 else "HullMesh_%d.pnl" % b
        nodes, panels, _dip, (isx, isy) = hams_mesh.read_pnl(os.path.join(inp, name))
        nodes, panels = mirrored(nodes, [[j - 1 for j in p] for p in panels], isx, isy)
        hulls.append((place(nodes, run.lcs[b - 1]), panels))
    return hulls


def read_run(run_dir):
    """Read ControlFile.in and the hull meshes of a run folder."""
    run = read_control(os.path.join(run_dir, "Input", "ControlFile.in"))
    run.run_dir = run_dir
    inp = os.path.join(run_dir, "Input")
    run.gen_mod = any(f.lower().startswith("gen_mod") for f in os.listdir(inp))
    if run.gen_mod:
        raise SystemExit("%s: generalized modes (gen_mod) are not drawn in this version" % run_dir)
    run.hulls = read_hulls(run)
    return run


# ---------------------------------------------------------------------------------------------------------------------
# File conventions (the inverse of WamitNondimens / WamitNondimensMulti, src/PressureElevation*.f90, and of the motion
# output of src/SolveMotion*.f90). Kept in these three functions so that a fix found by the checks is one line.

def motion_from_file(re, im, mode, refl):
    """Motion per unit amplitude, e^{-i omega t}: the file holds xi / (A / L^n), n = 0 for translations, 1 for
    rotations, in the e^{+i omega t} form of the WAMIT files."""
    v = np.asarray(re) + 1j * np.asarray(im)
    n = 0 if (mode - 1) % 6 < 3 else 1
    return np.conj(v) / refl ** n


def diffraction_from_file(re, im):
    """Diffraction (and incidence) elevation per unit amplitude, e^{-i omega t}: the complex conjugate of the file value,
    as for the radiation values. Measured, not read off the source: the incidence files of example 2 and of a trial
    run, and the difference of the diffraction files of runs with Wave_diffrac_solution 1 and 2, decode to
    e^{i k (x cos b + y sin b)} to 1e-7 this way, in the same convention as Motion.4 (array_animation.py check)."""
    return np.conj(np.asarray(re) + 1j * np.asarray(im))


def radiation_from_file(re, im, mode, refl):
    """Radiated elevation per unit motion of the mode, e^{-i omega t}: the file holds conj(v (-i omega) / L^n), v the
    elevation per unit velocity amplitude, n = 0 for modes 1-3, 1 for 4-6."""
    n = 0 if (mode - 1) % 6 < 3 else 1
    return np.conj(np.asarray(re) + 1j * np.asarray(im)) * refl ** n


def _freq_index(run, oufr):
    w = to_omega(oufr, run.output_ftype, run.depth)
    idx = np.array([int(np.argmin(np.abs(run.omega - x))) for x in w])
    if np.any(np.abs(run.omega[idx] - w) > 1e-4 * np.maximum(run.omega[idx], 1e-6)):
        raise ValueError("an output frequency is not in the ControlFile.in list")
    return idx


def _head_index(run, beta):
    idx = np.array([int(np.argmin(np.abs(run.headings - b))) for b in np.atleast_1d(beta)])
    if np.any(np.abs(run.headings[idx] - beta) > 1e-3):
        raise ValueError("an output heading is not in the ControlFile.in list")
    return idx


def _wamit(run, name):
    return os.path.join(run.run_dir, "Output", "Wamit_format", name)


def read_motions(run):
    """Motion.4 as (nw, nh, nbody, 6), e^{-i omega t}, per unit amplitude; rotations in rad per m of amplitude."""
    d = np.loadtxt(_wamit(run, "Motion.4"), ndmin=2)
    xi = np.zeros((len(run.omega), len(run.headings), run.nbody, 6), dtype=complex)
    iw = _freq_index(run, d[:, 0])
    ih = _head_index(run, d[:, 1])
    for r in range(len(d)):
        mode = int(d[r, 2])
        b, j = (mode - 1) // 6, (mode - 1) % 6
        xi[iw[r], ih[r], b, j] = motion_from_file(d[r, 5], d[r, 6], mode, run.refl)
    return xi


def _tokens(path):
    with open(path) as f:
        return [line.split() for line in f if line.strip()]


def read_field(run):
    """Elevations at the field points on z = 0 (pressure points, z != 0, are left out).
    eta_d (nw, nh, nfp): diffraction (incident + scattered when ISOL = 1, scattered when 2);
    eta_r (nw, nbody, 6, nfp): radiated elevation per unit motion; eta_i (nw, nh, nfp) from
    PressureElevationIncidence.6p (multi-body runs only), else None. All e^{-i omega t}. radiation_missing: True when
    the file has no radiation rows for some points on z = 0 (single-body runs, see below)."""
    nfp = len(run.field_points)
    nw, nh, nb = len(run.omega), len(run.headings), run.nbody
    eta_d = np.zeros((nw, nh, nfp), dtype=complex)
    eta_r = np.zeros((nw, nb, 6, nfp), dtype=complex)
    have_r = np.zeros(nfp, dtype=bool)
    if nfp == 0:
        return {"eta_d": eta_d, "eta_r": eta_r, "eta_i": None, "points": run.field_points,
                "radiation_missing": False}

    def put_radiation(v, body, oufr, ipt):
        iw = _freq_index(run, [oufr])[0]
        have_r[ipt - 1] = True
        vals = [float(x) for x in v]
        for j in range(6):
            eta_r[iw, body, j, ipt - 1] = radiation_from_file(vals[2 * j], vals[2 * j + 1], j + 1, run.refl)

    def put_diffraction(v):
        # multi-body rows: OUFR BETA IPT Re Im; single-body rows: OUFR BETA IPT Mod Pha Re Im
        iw = _freq_index(run, [float(v[0])])[0]
        ih = _head_index(run, float(v[1]))[0]
        eta_d[iw, ih, int(v[2]) - 1] = diffraction_from_file(float(v[-2]), float(v[-1]))

    def parse(rows, body=None):
        # Rows are read by their length, as the solver writes them per frequency: radiation (OUFR IPT and 12 values,
        # then for a multi-body file one line of 12 values per further body), then the diffraction rows per heading.
        cur, b = None, 0
        for v in rows:
            if len(v) == 14:
                cur, b = (float(v[0]), int(v[1])), 0
                put_radiation(v[2:], 0 if body is None else body, cur[0], cur[1])
            elif len(v) == 12:
                if cur is None:
                    raise ValueError("radiation continuation line before its first line")
                b += 1
                put_radiation(v, b, cur[0], cur[1])
            elif len(v) in (5, 7):
                put_diffraction(v)
            else:
                raise ValueError("unexpected line of %d values in a .6p file" % len(v))

    if run.separate:
        for b in range(nb):
            parse(_tokens(_wamit(run, "PressureElevationRadiation_%d.6p" % (b + 1))), body=b)
        parse(_tokens(_wamit(run, "PressureElevationDiffraction.6p")))
    else:
        parse(_tokens(_wamit(run, "PressureElevation.6p")))

    eta_i = None
    inc = _wamit(run, "PressureElevationIncidence.6p")
    if nb > 1 and os.path.exists(inc):
        eta_i = np.zeros((nw, nh, nfp), dtype=complex)
        for v in _tokens(inc):
            iw = _freq_index(run, [float(v[0])])[0]
            ih = _head_index(run, float(v[1]))[0]
            eta_i[iw, ih, int(v[2]) - 1] = diffraction_from_file(float(v[5]), float(v[6]))
    keep = np.abs(run.field_points[:, 2]) < 1e-6
    # A single-body run writes no radiation rows for points on z = 0 (OutputPressureElevation_Radiation,
    # src/PressureElevation.f90, writes inside IF (ABS(XP(3)).GT.1.E-6)); eta_r is then zero there and flagged.
    missing = bool(np.any(keep & ~have_r))
    return {"eta_d": eta_d[:, :, keep], "eta_r": eta_r[:, :, :, keep],
            "eta_i": None if eta_i is None else eta_i[:, :, keep], "points": run.field_points[keep],
            "radiation_missing": missing}
