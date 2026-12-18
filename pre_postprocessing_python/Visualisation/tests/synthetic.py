"""Synthetic HAMS-MREL run folders, written with the solver's forward file conventions (WamitNondimens and
WamitNondimensMulti in src/PressureElevation*.f90, the motion output of src/SolveMotion*.f90), for tests of the reader."""

import os
import shutil

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
EXAMPLE2 = os.path.join(REPO, "examples", "example2_multi_bodies_wave_fields")


def es(x):
    return "%14.6E" % x


def control_text(nbody, depth, ftype, freqs, headings, positions, refl, isol, points, separate):
    out = ["   --------------HAMS Control file---------------", "",
           "   Waterdepth  %sD0" % repr(float(depth)), "",
           "   #Start Definition of Wave Frequencies",
           "    0_inf_frequency_limits      0",
           "    Input_frequency_type        %d" % ftype,
           "    Output_frequency_type       %d" % ftype,
           "    Number_of_frequencies      %d" % len(freqs),
           "    " + " ".join("%.10g" % f for f in freqs),
           "   #End Definition of Wave Frequencies", ""]
    if nbody > 1:
        out += ["   # Start of definition of bodies for multi-body interaction",
                "    Number_of_bodies          %d" % nbody]
        out += ["    LCS_%d                   %.3f      %.3f      0.000      %.3f" % (b + 1, p[0], p[1], p[2])
                for b, p in enumerate(positions)]
        out += ["   # End of definition of bodies for multi-body interaction", ""]
    out += ["   #Start Definition of Wave Headings",
            "    Number_of_headings          %d" % len(headings),
            "    " + " ".join("%.6g" % h for h in headings),
            "   #End Definition of Wave Headings", ""]
    if nbody > 1:
        out += ["    Reference_body_center_%d     %.3f     %.3f     0.000" % (b + 1, p[0], p[1])
                for b, p in enumerate(positions)]
    else:
        out += ["    Reference_body_center     %.3f       %.3f       0.000" % (positions[0][0], positions[0][1])]
    out += ["    Reference_body_length   %sD0" % repr(float(refl)),
            "    Wave_diffrac_solution    %d" % isol,
            "    If_remove_irr_freq       0",
            "    Number of threads       1", "",
            "   #Start Definition of Pressure and/or Elevation (PE)",
            "    Number_of_field_points     %d" % len(points)]
    out += ["    %.6f    %.6f    %.6f    Global_coords_point_%d" % (p[0], p[1], p[2], i + 1)
            for i, p in enumerate(points)]
    out += ["   #End Definition of Pressure and/or Elevation", ""]
    if separate is not None:
        out += ["   #Start Definition of Wamit output", "",
                "    separate_wamit_diffraction_and_radiation_files   %d" % separate]
    out += ["", "   ----------End HAMS Control file---------------"]
    return "\n".join(out) + "\n"


def write_run(folder, nbody=2, separate=0, depth=14.5, ftype=3, omega=(0.8, 1.0), headings=(0.0, 30.0),
              points=((-100.0, 0.0, 0.0), (50.0, 60.0, 0.0), (10.0, -80.0, 0.0)), refl=2.0, seed=1,
              positions=None, mesh=None):
    """Write Input/ and Output/Wamit_format/ of a made-up run and return the true values, e^{-i omega t}:
    {"xi": (nw, nh, nb, 6), "eta_d": (nw, nh, np), "eta_r": (nw, nb, 6, np), "eta_i": (nw, nh, np)}."""
    import hams_run as hr
    rng = np.random.RandomState(seed)
    omega = np.asarray(omega, dtype=float)
    nw, nh, npt = len(omega), len(headings), len(points)
    if positions is None:
        positions = [(60.0 * b, -20.0 * b, 0.0) for b in range(nbody)]
    inp = os.path.join(folder, "Input")
    out = os.path.join(folder, "Output", "Wamit_format")
    os.makedirs(inp)
    os.makedirs(out)
    freqs = hr.from_omega(omega, ftype, depth)
    with open(os.path.join(inp, "ControlFile.in"), "w") as f:
        f.write(control_text(nbody, depth, ftype, freqs, headings, positions, refl, 1, points,
                             None if separate is None else separate))
    src = mesh or os.path.join(EXAMPLE2, "Input", "HullMesh_1.pnl")
    for b in range(nbody):
        shutil.copy(src, os.path.join(inp, "HullMesh.pnl" if nbody == 1 else "HullMesh_%d.pnl" % (b + 1)))

    def c(*shape):
        return rng.randn(*shape) + 1j * rng.randn(*shape)
    true = {"xi": c(nw, nh, nbody, 6), "eta_d": c(nw, nh, npt), "eta_r": c(nw, nbody, 6, npt), "eta_i": c(nw, nh, npt)}

    def lexp(j):
        return 0 if j < 3 else 1

    with open(os.path.join(out, "Motion.4"), "w") as f:
        for iw in range(nw):
            for ih in range(nh):
                for b in range(nbody):
                    for j in range(6):
                        v = np.conj(true["xi"][iw, ih, b, j]) * refl ** lexp(j)
                        f.write("%s%s%6d%s%s%s%s\n" % (es(freqs[iw]), es(headings[ih]), 6 * b + j + 1, es(abs(v)),
                                                      es(np.degrees(np.angle(v))), es(v.real), es(v.imag)))

    def rad_vals(iw, b, ip):
        vals = []
        for j in range(6):
            v = np.conj(true["eta_r"][iw, b, j, ip] / refl ** lexp(j))
            vals += [v.real, v.imag]
        return "".join(es(x) for x in vals)

    def dif(v):
        return v.real, -v.imag       # the file holds conj(v), measured on solver output (hams_run.diffraction_from_file)

    multi = nbody > 1
    sep = bool(separate) and multi
    main = open(os.path.join(out, "PressureElevationDiffraction.6p" if sep else "PressureElevation.6p"), "w")
    radf = [open(os.path.join(out, "PressureElevationRadiation_%d.6p" % (b + 1)), "w") for b in range(nbody)] if sep \
        else None
    inc = open(os.path.join(out, "PressureElevationIncidence.6p"), "w") if multi else None
    for iw in range(nw):
        for ip in range(npt):
            if sep:
                for b in range(nbody):
                    radf[b].write("%s%10d%s\n" % (es(freqs[iw]), ip + 1, rad_vals(iw, b, ip)))
            elif multi or abs(points[ip][2]) > 1e-6:
                # the single-body solver writes radiation rows for pressure points only (OutputPressureElevation_
                # Radiation, src/PressureElevation.f90: the WRITE is inside IF (ABS(XP(3)).GT.1.E-6))
                main.write("%s%10d%s\n" % (es(freqs[iw]), ip + 1, rad_vals(iw, 0, ip)))
                for b in range(1, nbody):
                    main.write("%24s%s\n" % ("", rad_vals(iw, b, ip)))
        for ih in range(nh):
            for ip in range(npt):
                a, bb = dif(true["eta_d"][iw, ih, ip])
                if multi:
                    main.write("%s%s%10d%s%s\n" % (es(freqs[iw]), es(headings[ih]), ip + 1, es(a), es(bb)))
                    ia, ib = dif(true["eta_i"][iw, ih, ip])
                    inc.write("%s%s%10d%s%s%s%s\n" % (es(freqs[iw]), es(headings[ih]), ip + 1, es(np.hypot(ia, ib)),
                                                       es(np.degrees(np.arctan2(ib, ia))), es(ia), es(ib)))
                else:
                    main.write("%s%s%10d%s%s%s%s\n" % (es(freqs[iw]), es(headings[ih]), ip + 1, es(np.hypot(a, bb)),
                                                        es(np.degrees(np.arctan2(bb, a))), es(a), es(bb)))
    main.close()
    if radf:
        for f in radf:
            f.close()
    if inc:
        inc.close()
    if not multi:
        true["eta_i"] = None
        for ip in range(npt):
            if abs(points[ip][2]) <= 1e-6:
                true["eta_r"][:, :, :, ip] = 0.0      # not written by the solver
    return true
