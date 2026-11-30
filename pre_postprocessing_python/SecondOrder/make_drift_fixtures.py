"""
Regenerate the mean drift integration fixtures test/data/drift_*/input and test/data/drift_cyl/field_panels.txt.

Usage:
    python make_drift_fixtures.py [path to test/data]

The cases are described in test/data/drift_cyl/README.md. The default path is that of this repository.
"""

import math
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # run with python -I: the sibling modules

import make_mesh

DRIFT_CYL_FREQUENCIES = (0.70, 0.95, 1.10)
DRIFT_CYL_HEADINGS = (0.0, 30.0)
DRIFT_CYL_MESH = dict(radius=10.0, draft=10.0, ntheta=32, nz=8, nr=6, graded=True)
# The hull of drift_cyl with a rounded bilge: near-field drift converges slowly at the sharp bilge (see the README)
ROUND_MESH = dict(radius=10.0, draft=10.0, bilge_radius=3.0, ntheta=32, nz=7, narc=4, nr=4)
TWO_ROUND_MESH = dict(radius=5.0, draft=5.0, bilge_radius=1.5, ntheta=20, nz=5, narc=3, nr=3)
ELLIPSOID_MESH = dict(ax=20.0, ay=10.0, draft=5.0, ntheta=48, nphi=12)
# On external springs: surge at about 0.43 rad/s, heave moved from 0.80 to about 0.86 rad/s, between the fixture frequencies
EXTERNAL_RESTORING = {0: 1.0e6, 2: 0.5e6}
# Removal of irregular frequencies: the last one is the first irregular frequency of the cylinder, J0(ka) = 0
IRSP_FREQUENCIES = (0.95, 1.10, 1.548)
TWO_CYL_MESH = dict(radius=5.0, draft=5.0, ntheta=20, nz=5, nr=4, graded=True)
# 50 wavelengths at this frequency, deep water wave length 2 pi g / omega^2
FAR_APART_FREQUENCY = 1.35
FAR_APART_SEPARATION = 50.0 * 2.0 * math.pi * 9.80665 / FAR_APART_FREQUENCY ** 2
DRIFT_BOX_MESH = dict(lx=20.0, ly=10.0, draft=5.0, nx=20, ny=10, nz=4)
OBLIQUE_FREQUENCIES = (0.8, 1.0)   # of the box and the ellipsoid
ROTATED_BOX_MESH = dict(lx=20.0, ly=10.0, draft=5.0, nx=10, ny=5, nz=3)
ROTATED_DEG = 30.0
# Bottom-mounted: the wall reaches the sea bed, with no bottom panels, so MacCamy-Fuchs is exact
BOTTOM_MOUNTED_MESH = dict(radius=5.0, draft=10.0, ntheta=64, nz=16, nr=0)
BOTTOM_MOUNTED_FREQUENCIES = (1.0, 1.6)
# Linton & Evans array (drift_le_square): four bottom-mounted cylinders of radius 5 m, depth 10 m, centres (+-10, +-10) m (the
# layout of drift_convergence.LE_CENTRES), 64 panels each (16 around, 4 rows), heading 45 deg, against the exact solution of
# linton_evans_reference.py, whose rows are written beside the input (array_reference.txt). Field points at z = 0 in three gaps
ARRAY_CENTRES = ((10.0, 10.0), (-10.0, 10.0), (-10.0, -10.0), (10.0, -10.0))
ARRAY_MESH = dict(radius=5.0, draft=10.0, ntheta=16, nz=4, nr=0)
ARRAY_FREQUENCIES = (0.95, 1.6)
ARRAY_HEADING = 45.0
ARRAY_FIELD_POINTS = ((0.0, 0.0, 0.0), (10.0, 0.0, 0.0), (0.0, 10.0, 0.0), (25.0, 25.0, 0.0))
# Fractions of the waterline segment length
WATERLINE_OFFSETS = (0.005, 0.01, 0.05, 0.1)
# Hull panels whose centroids are the field points of drift_cyl: side, bottom, bilge, lee and weather
FIELD_PANELS = (1, 4, 8, 9, 14, 40, 85, 130, 133, 200, 270, 448)
# Control-surface fixtures: threads, the frequency of the cases that need one, and the finite-difference steps besides 0.02
CONTROL_THREADS = 4
CONTROL_FREQUENCY = 0.95
CONTROL_STEPS = (0.005, 0.01, 0.05, 0.1)
# Main grid of qtf_round_low: differences 0.05 to 0.20 rad/s
QTF_LOW_FREQUENCIES = (0.40, 0.45, 0.50, 0.55, 0.60)
# QTF potential part (qtf_terms = body): the pair of qtf_round_body at 0.15 rad/s for IRSP = 1 and the half mesh, and two
# small rounded hulls 2000 m apart against one alone, at 0.20 rad/s. At 0.80 and 1.00 rad/s (ka 0.33 to 0.51) the wave
# scattered by the other hull changes .10d by 0.8% at 2000 m; at 1.35 and 1.55 rad/s it was 5.9%, too much for a 2% check
QTF_BODY_FREQUENCIES = (0.95, 1.10)
QTF_DISTANT_FREQUENCIES = (0.80, 1.00)
QTF_DISTANT_SEPARATION = 2000.0
# qtf_direct_field_six: three points on the free surface (elevation) and three below it (pressure), all off the hull
QTF_DIRECT_FIELD_POINTS = ((15.0, 0.0, 0.0), (0.0, 15.0, 0.0), (-12.0, 9.0, 0.0),
                           (15.0, 0.0, -3.0), (0.0, 15.0, -3.0), (10.0, 10.0, -6.0))
# B2 by the control surface (qtf_b2 = control) and by the hull on the sharp cylinder of drift_cyl, free, against the exact
# reference: (0.47, 0.77) is where the hull form is worst (the heave resonance at 0.77 rad/s), Omega = 0.07, 0.23, 0.30
QTF_SHARP_FREQUENCIES = (0.47, 0.70, 0.77)
# The same hull with C and F at 6 m panels, at (0.47, 0.70): Omega = 0.23 from a radiation-only solve, from the main grid
# (0.23 added, qtf_max_dw 0.23 keeps that pair only), and on the half mesh
QTF_B2C_FREQUENCIES = (0.47, 0.70)
QTF_B2C_MAIN_FREQUENCIES = (0.23, 0.47, 0.70)
# The direct method (qtf_direct = 1) against the indirect one: two small rounded hulls at the spacing of drift_two_round,
# where each scatters onto the other, and the sharp cylinder of drift_cyl (m1) at half its panel size (m2, 1792 panels)
QTF_DIRECT_SEPARATION = 30.0
QTF_DIRECT_SHARP_M2 = dict(DRIFT_CYL_MESH, ntheta=64, nz=16, nr=12)
# Periods (Input_frequency_type 4) whose differences in omega include two 1.1e-6 rad/s apart, 0.7e-6 of the largest omega:
# the 1e-6 merge of the first difference frequencies put them on one psi, which the check of potential_pair then refused
# for the pair at the lower frequencies, after all the solves (final review, Important 1)
QTF_PERIOD_GRID = (4.0, 4.6, 7.002, 9.0738)
# Field points of QTF_FieldPartial.txt on the rounded hull (radius 10, draft 10): free-surface points and points below z = 0,
# on the weather side, the lee side, ahead and astern, and one with y < 0 and two on y = 0 for the half mesh
QTF_FIELD_POINTS = ((30.0, 0.0, 0.0), (0.0, 40.0, 0.0), (-50.0, 20.0, 0.0), (30.0, 0.0, -5.0), (0.0, -40.0, -10.0),
                    (60.0, 60.0, -20.0))
# A hull of radius and draft 0.05 m in 20 m of water at 0.9 rad/s has ka of about 0.004: the field is that of the incident
# wave alone, and the Stokes wave of the incident pair is the reference
QTF_TINY_MESH = dict(radius=0.05, draft=0.05, ntheta=8, nz=2, nr=2)
QTF_TINY_FREQUENCY = 0.9
QTF_TINY_DEPTH = 20.0
QTF_TINY_POINTS = ((30.0, 0.0, 0.0), (30.0, 10.0, 0.0), (30.0, 0.0, -3.0))
# Panel convergence of the quadratic part: the small rounded hull (radius 5) at three resolutions, panel counts about 1.8 to
# 2.2 times each step, with points one and two body sizes from the hull
QTF_CONVERGENCE_MESHES = (dict(ntheta=16, nz=4, narc=2, nr=2), dict(ntheta=24, nz=6, narc=3, nr=3),
                          dict(ntheta=32, nz=8, narc=4, nr=4))
QTF_CONVERGENCE_POINTS = ((15.0, 0.0, 0.0), (0.0, 15.0, 0.0), (-25.0, 0.0, 0.0), (15.0, 0.0, -3.0), (0.0, -25.0, -5.0))
QTF_CONVERGENCE_FREQUENCIES = (0.8, 1.0)
# The free-surface integral of the QTF potential part (qtf_terms = full): the small rounded hull of qtf_two_round_body in
# 20 m of water (N_ev and the circle samples stay few), the circle at R = 10 m (r_wl = 5 m), Omega = 0.2 rad/s. The main
# grid with 0.2 rad/s added takes psi of that Omega from the main grid (qtf_max_dw 0.2 keeps the pair (0.8, 1.0) only).
# Two of the hulls at y = +-10 m inside a circle of 25 m, with FSInnerMesh.pnl (two_body_free_surface), at heading 0:
# the layout is its own mirror image about y = 0
QTF_FS_FREQUENCIES = (0.8, 1.0)
QTF_FS_MAIN_FREQUENCIES = (0.2, 0.8, 1.0)
QTF_FS_DEPTH = 20.0
QTF_FS_RADIUS = 10.0

# The direct method at the sum frequency (qtf_direct = 1, qtf = 2 or 3, QTF_Direct.12s), Phase 7c-2. The rounded hull
# of qtf_direct_round has its cutoff of the sum (the estimate of the lowest irregular frequency, 1.536 rad/s) between
# 0.70 + 0.70 and 0.70 + 0.95, so only Omega = 1.40 rad/s survives. With IRSP = 1 no cutoff applies (qtf_directsum_irsp:
# the lid hull of qtf_directfs_irsp, depth 20, Omega = 1.90, 2.05 and 2.20 rad/s). The half mesh and its whole mesh are the
# hull of qtf_directfs_round at 0.50, 0.60 and 0.70 rad/s, IRSP = 0, whose sums 1.0 to 1.4 rad/s are below the cutoff.
# qtf_directsum_d1 and _d3 are qtf_directsum_irsp with qtf = 1 and 3 and the panel size and the angular modes of the
# free-surface integral given, so that the sum frequencies do not change the mesh and the modes of the difference run
QTF_DIRECTSUM_HALF_FREQUENCIES = (0.50, 0.60, 0.70)
QTF_DIRECTSUM_FS_PANEL = 3.0
QTF_DIRECTSUM_FS_MODES = 24

QTF_FS_TWO_OFFSET = 10.0
QTF_FS_TWO_RADIUS = 25.0
QTF_FS_TWO_SPACING = 4.0   # point spacing of FSInnerMesh.pnl away from the waterlines, about lambda/15 at 1.0 rad/s
# IRSP = 1 against IRSP = 0 on a finer mesh of the same hull (960 panels): the lid changes the first-order solution at the
# discretisation level, and the free-surface terms with it (measured 3.0e-3 at 220 panels, 9.6e-4 at 512, 6.3e-4 at 960)
QTF_FS_IRSP_MESH = dict(TWO_ROUND_MESH, ntheta=48, nz=10, narc=5, nr=5)
# The direct method with the free-surface forcing (qtf_direct = 1, qtf_terms = full), Phase 7b: the rounded hull of
# qtf_round_body (480 panels) at 0.70, 0.95 and 1.10 rad/s, whose pairs within 0.3 rad/s are Omega = 0.25 and 0.15 rad/s,
# the same on its half mesh, with IRSP = 1 (the lid of qtf_round_body_irsp, 0.95 and 1.10 rad/s), and the two hulls of
# qtf_fs_two with FSInnerMesh.pnl. 8 threads. In 20 m of water instead of the 100 m of qtf_round_body: at 100 m the run took
# 330 s (6136 samples on the circle for the fields and psi of the indirect free-surface terms, 50 to 70 s per frequency) and
# 160 s in 30 m (1976 samples); deep water is not available with qtf_terms = full
QTF_DIRECTFS_FREQUENCIES = (0.70, 0.95, 1.10)
QTF_DIRECTFS_THREADS = 8
QTF_DIRECTFS_DEPTH = 20.0


def real12(value):
    """A real for a 12 character field of ReadControlFile. The reader takes all the digits that fit in the field."""
    return "%12.3f" % value if abs(value - round(value, 3)) < 1e-12 else ("%.9f" % value)[:12].rjust(12)


def write_control(path, depth=100.0, frequencies=(1.0,), headings=(0.0,), rotation_centre=(0.0, 0.0, 0.0), refl="1.0D0",
                  sybo=0, solver=None, field_points=(), body_origins=None, lcs_angle=0.0, irsp=0, threads=1, input_type=3):
    """Write ControlFile.in, in the fixed layout read by ReadControlFile. body_origins lists (x, y) per body of a
    multi-body case, which is both the LCS origin and the rotation centre. lcs_angle is the rotation of every body's
    LCS in radians, which is what ReadBodyMeshMulti expects. input_type is Input_frequency_type: 3 omega, 4 period."""
    with open(path, "w") as f:
        f.write("   --------------HAMS Control file---------------\n\n")
        f.write("   Waterdepth  %.1fD0\n\n" % depth)
        f.write("   #Start Definition of Wave Frequencies\n")
        f.write("    0_inf_frequency_limits      %d\n" % sybo)
        f.write("    Input_frequency_type        %d\n    Output_frequency_type       3\n" % input_type)
        f.write("    Number_of_frequencies      %d\n" % len(frequencies))
        f.write("  " + " ".join("%.4f" % x for x in frequencies) + "\n")
        f.write("   #End Definition of Wave Frequencies\n\n")
        if body_origins:
            f.write("   # Start of definition of bodies for multi-body interaction\n")
            f.write("    Number_of_bodies          %d\n" % len(body_origins))
            for i, (x, y) in enumerate(body_origins, start=1):
                f.write(("    LCS_%d" % i).ljust(26) + real12(x) + real12(y) + real12(0.0) + real12(lcs_angle) + "\n")
            f.write("   # End of definition of bodies for multi-body interaction\n\n")
        f.write("   #Start Definition of Wave Headings\n")
        f.write("    Number_of_headings          %d\n" % len(headings))
        f.write("  " + " ".join("%.4f" % x for x in headings) + "\n")
        f.write("   #End Definition of Wave Headings\n\n")
        if body_origins:
            for i, (x, y) in enumerate(body_origins, start=1):
                f.write(("    Reference_body_center_%d" % i).ljust(28) + real12(x) + real12(y) + real12(0.0) + "\n")
        else:
            f.write("    Reference_body_center".ljust(28) + "%12.3f%12.3f%12.3f\n" % tuple(rotation_centre))
        f.write("    Reference_body_length   %s\n" % refl)
        f.write("    Wave_diffrac_solution    1\n    If_remove_irr_freq       %d\n" % irsp)
        f.write("    Number of threads       %d\n" % threads)
        if solver:
            f.write("    Solver_type              %d\n" % solver)
        f.write("\n   #Start Definition of Pressure and/or Elevation (PE)\n")
        f.write("    Number_of_field_points     %d\n" % len(field_points))
        for point in field_points:
            f.write("    %.17g  %.17g  %.17g\n" % tuple(point))
        f.write("   #End Definition of Pressure and/or Elevation\n\n")
        f.write("   ----------End HAMS Control file---------------\n\n")
        f.write("   Note: generated by pre_postprocessing_python/SecondOrder/make_drift_fixtures.py.\n")


def write_second_order(path, **options):
    # The fixtures were made with differencing, the default before source; keep them on it unless a case says otherwise
    options.setdefault("velocity_method", "differencing")
    with open(path, "w") as f:
        f.write("! Mean drift options of this integration test\n")
        for key, value in options.items():
            f.write("%s = %s\n" % (key, value))


def case_dir(data, name):
    path = os.path.join(data, name, "input")
    os.makedirs(path, exist_ok=True)
    return path


def panel_centroid(mesh, number):
    """Centroid as CalPanelCentre computes it from the node coordinates as written to the mesh file, so that a field
    point written at full precision lies on the panel as HAMS sees it."""
    nodes = mesh.panels[number - 1]
    total = [0.0, 0.0, 0.0]
    for node in nodes:
        for k in range(3):
            total[k] += float(make_mesh.NODE_FORMAT % mesh.nodes[node - 1][k])
    return [value / len(nodes) for value in total]


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    data = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "..", "test", "data")

    both = "far near"

    # Single cylinder with field points on the hull
    path = case_dir(data, "drift_cyl")
    mesh = make_mesh.write_cylinder(os.path.join(path, "HullMesh.pnl"), os.path.join(path, "Hydrostatic.in"),
                                    **DRIFT_CYL_MESH)
    write_control(os.path.join(path, "ControlFile.in"), frequencies=DRIFT_CYL_FREQUENCIES, headings=DRIFT_CYL_HEADINGS,
                  field_points=[panel_centroid(mesh, p) for p in FIELD_PANELS])
    write_second_order(os.path.join(path, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state="free",
                       write_terms=2)
    with open(os.path.join(data, "drift_cyl", "field_panels.txt"), "w") as f:
        f.write("! field point number in ControlFile.in, hull panel whose centroid it is\n")
        for point, panel in enumerate(FIELD_PANELS, start=1):
            f.write("%d %d\n" % (point, panel))

    # The same case with the limit frequencies and all heading pairs, with the iterative solver, and held fixed
    for name, control, options in (("drift_cyl_sybo", dict(sybo=1), dict(drift_methods=both, motion_state="free", write_terms=0,
                                                                         mean_drift=2)),
                                   ("drift_cyl_gmres", dict(solver=2), dict(drift_methods="far", motion_state="free", write_terms=0,
                                                                            mean_drift=1)),
                                   ("drift_cyl_fixed", dict(), dict(mean_drift=1, drift_methods=both, write_terms=1,
                                                                    motion_state="fixed"))):
        target = case_dir(data, name)
        for file in ("HullMesh.pnl", "Hydrostatic.in"):
            shutil.copyfile(os.path.join(path, file), os.path.join(target, file))
        write_control(os.path.join(target, "ControlFile.in"), frequencies=DRIFT_CYL_FREQUENCIES,
                      headings=DRIFT_CYL_HEADINGS, **control)
        write_second_order(os.path.join(target, "SecondOrder.in"), **options)

    # The cylinder with a rounded bilge: free, held fixed, and free on external surge and heave springs.
    for name, motion, external in (("drift_round", "free", None),
                                   ("drift_round_fixed", "fixed", None),
                                   ("drift_round_kstf", "free", EXTERNAL_RESTORING)):
        target = case_dir(data, name)
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                         external_restoring=external, **ROUND_MESH)
        write_control(os.path.join(target, "ControlFile.in"), frequencies=DRIFT_CYL_FREQUENCIES,
                      headings=DRIFT_CYL_HEADINGS)
        write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state=motion,
                           write_terms=1)

    # The same cylinder as a half mesh with a y symmetry plane
    target = case_dir(data, "drift_cyl_half")
    make_mesh.write_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"), half_y=True,
                             **DRIFT_CYL_MESH)
    write_control(os.path.join(target, "ControlFile.in"), frequencies=DRIFT_CYL_FREQUENCIES, headings=DRIFT_CYL_HEADINGS)
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state="free",
                       write_terms=0)

    # That cylinder with and without irregular frequency removal, at two frequencies of drift_cyl and at the first irregular
    # frequency. The lid is uniform.
    for name, irsp in (("drift_irsp", 1), ("drift_irsp_ref", 0)):
        target = case_dir(data, name)
        for file in ("HullMesh.pnl", "Hydrostatic.in"):
            shutil.copyfile(os.path.join(path, file), os.path.join(target, file))
        if irsp == 1:
            make_mesh.write_waterplane(os.path.join(target, "WaterPlaneMesh.pnl"), DRIFT_CYL_MESH["radius"],
                                       DRIFT_CYL_MESH["ntheta"], DRIFT_CYL_MESH["nr"])
        write_control(os.path.join(target, "ControlFile.in"), frequencies=IRSP_FREQUENCIES, headings=(0.0,), irsp=irsp)
        write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state="free",
                           write_terms=0)

    # A small cylinder off the origin, so that M_z is not zero, for the REFL scaling and the near-field M_z
    for name, refl, methods in (("drift_offset", "1.0D0", both), ("drift_offset_refl2", "2.0D0", "far")):
        target = case_dir(data, name)
        make_mesh.write_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                 radius=5.0, draft=5.0, ntheta=16, nz=3, nr=3, x0=6.0, y0=8.0)
        write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=(1.2,), headings=(30.0,),
                      rotation_centre=(6.0, 8.0, 0.0), refl=refl)
        write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=methods,
                           motion_state="fixed", write_terms=0)

    # A box at an oblique heading has a yaw moment of its own
    target = case_dir(data, "drift_box")
    make_mesh.write_box(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"), **DRIFT_BOX_MESH)
    write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=OBLIQUE_FREQUENCIES, headings=(30.0,))
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state="fixed",
                       write_terms=1)

    # So does a half ellipsoid, which has no edges
    target = case_dir(data, "drift_ellipsoid")
    make_mesh.write_half_ellipsoid(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                   **ELLIPSOID_MESH)
    write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=OBLIQUE_FREQUENCIES, headings=(30.0,))
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state="fixed",
                       write_terms=1)

    # Two cylinders, multi-body path
    target = case_dir(data, "drift_two_cyl")
    for body in (1, 2):
        make_mesh.write_cylinder(os.path.join(target, "HullMesh_%d.pnl" % body),
                                 os.path.join(target, "Hydrostatic_%d.in" % body), **TWO_CYL_MESH)
    write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=(1.35, 1.55), headings=(0.0, 30.0),
                  body_origins=[(0.0, 0.0), (0.0, 30.0)])
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=2, drift_methods=both, motion_state="free",
                       write_terms=2)

    # The same with and without irregular frequency removal, uniform lids
    for name, irsp in (("drift_two_irsp", 1), ("drift_two_irsp_ref", 0)):
        target = case_dir(data, name)
        for body in (1, 2):
            make_mesh.write_cylinder(os.path.join(target, "HullMesh_%d.pnl" % body),
                                     os.path.join(target, "Hydrostatic_%d.in" % body), **TWO_CYL_MESH)
            if irsp == 1:
                make_mesh.write_waterplane(os.path.join(target, "WaterPlaneMesh_%d.pnl" % body), TWO_CYL_MESH["radius"],
                                           TWO_CYL_MESH["ntheta"], TWO_CYL_MESH["nr"])
        write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=(1.35,), headings=(0.0, 30.0),
                      body_origins=[(0.0, 0.0), (0.0, 30.0)], irsp=irsp)
        write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state="free",
                           write_terms=0)

    # Two cylinders with rounded bilges
    target = case_dir(data, "drift_two_round")
    for body in (1, 2):
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh_%d.pnl" % body),
                                         os.path.join(target, "Hydrostatic_%d.in" % body), **TWO_ROUND_MESH)
    write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=(1.35, 1.55), headings=(0.0, 30.0),
                  body_origins=[(0.0, 0.0), (0.0, 30.0)])
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=2, drift_methods=both, motion_state="free",
                       write_terms=0)

    # Two of the sharp cylinders far apart, and one alone
    target = case_dir(data, "drift_far_apart")
    for body in (1, 2):
        make_mesh.write_cylinder(os.path.join(target, "HullMesh_%d.pnl" % body),
                                 os.path.join(target, "Hydrostatic_%d.in" % body), **TWO_CYL_MESH)
    write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=(FAR_APART_FREQUENCY,), headings=(0.0,),
                  body_origins=[(0.0, 0.0), (0.0, FAR_APART_SEPARATION)])
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state="free",
                       write_terms=0)
    target = case_dir(data, "drift_isolated")
    make_mesh.write_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"), **TWO_CYL_MESH)
    write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=(FAR_APART_FREQUENCY,), headings=(0.0,))
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods="near", motion_state="free",
                       write_terms=0)

    # A surface-piercing and a submerged body
    target = case_dir(data, "drift_mixed")
    make_mesh.write_cylinder(os.path.join(target, "HullMesh_1.pnl"), os.path.join(target, "Hydrostatic_1.in"),
                             **TWO_CYL_MESH)
    make_mesh.write_submerged_cylinder(os.path.join(target, "HullMesh_2.pnl"), os.path.join(target, "Hydrostatic_2.in"),
                                       radius=3.0, top=4.0, height=4.0, ntheta=16, nz=3, nr=3)
    write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=(1.35,), headings=(0.0,),
                  body_origins=[(0.0, 0.0), (0.0, 20.0)])
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state="free",
                       write_terms=1)

    # Two fixed boxes, not in line with the wave, and the whole layout rotated about the origin through the LCS, with the
    # wave
    angle = math.radians(ROTATED_DEG)
    x2, y2 = 30.0, 25.0
    for name, origins, lcs_angle, heading in (
            ("drift_unrotated", [(0.0, 0.0), (x2, y2)], 0.0, 0.0),
            ("drift_rotated", [(0.0, 0.0), (x2 * math.cos(angle) - y2 * math.sin(angle),
                                            x2 * math.sin(angle) + y2 * math.cos(angle))], angle, ROTATED_DEG)):
        target = case_dir(data, name)
        for body in (1, 2):
            make_mesh.write_box(os.path.join(target, "HullMesh_%d.pnl" % body),
                                os.path.join(target, "Hydrostatic_%d.in" % body), **ROTATED_BOX_MESH)
        write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=(1.0,), headings=(heading,),
                      body_origins=origins, lcs_angle=lcs_angle)
        write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state="fixed",
                           write_terms=0)

    # The waterline potential by field evaluation, on the bottom-mounted cylinder at each offset
    for offset in WATERLINE_OFFSETS:
        target = case_dir(data, "drift_field_%s" % str(offset).replace(".", "p"))
        make_mesh.write_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                 **BOTTOM_MOUNTED_MESH)
        write_control(os.path.join(target, "ControlFile.in"), depth=BOTTOM_MOUNTED_MESH["draft"],
                      frequencies=BOTTOM_MOUNTED_FREQUENCIES, headings=(0.0,))
        write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods="near", motion_state="fixed",
                           write_terms=1, waterline_method="field", waterline_offset=offset)

    # The same method with and without irregular frequency removal
    for name, irsp in (("drift_field_irsp", 1), ("drift_field_irsp_ref", 0)):
        target = case_dir(data, name)
        for file in ("HullMesh.pnl", "Hydrostatic.in"):
            shutil.copyfile(os.path.join(path, file), os.path.join(target, file))
        if irsp == 1:
            make_mesh.write_waterplane(os.path.join(target, "WaterPlaneMesh.pnl"), DRIFT_CYL_MESH["radius"],
                                       DRIFT_CYL_MESH["ntheta"], DRIFT_CYL_MESH["nr"])
        write_control(os.path.join(target, "ControlFile.in"), frequencies=IRSP_FREQUENCIES[:2], headings=(0.0,), irsp=irsp)
        write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods="near", motion_state="free",
                           write_terms=1, waterline_method="field")

    # The same method through the multi-body path, on the hulls of drift_two_cyl
    target = case_dir(data, "drift_field_two")
    for body in (1, 2):
        make_mesh.write_cylinder(os.path.join(target, "HullMesh_%d.pnl" % body),
                                 os.path.join(target, "Hydrostatic_%d.in" % body), **TWO_CYL_MESH)
    write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=(1.35,), headings=(0.0, 30.0),
                  body_origins=[(0.0, 0.0), (0.0, 30.0)])
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods="near", motion_state="free",
                       write_terms=1, waterline_method="field")

    # The velocity by source solve, on the hulls above: sharp and rounded, free and fixed, half mesh, deep water, two bodies
    # Frequencies are cut to keep the suite short, with every mesh as in the hulls above: the sharp hull at 0.95 rad/s (free) and
    # at 0.70 rad/s (fixed), the fixed rounded hull at 0.70 and 1.10, deep water at 1.10, and the free rounded hull at all three
    for name, source, motion, write_terms, depth, frequencies in (
            ("drift_source_cyl", "drift_cyl", "free", 2, 100.0, (0.95,)),
            ("drift_source_cyl_half", "drift_cyl_half", "free", 0, 100.0, (0.95,)),
            ("drift_source_cyl_fixed", "drift_cyl_fixed", "fixed", 0, 100.0, (0.70,)),
            ("drift_source_round", "drift_round", "free", 2, 100.0, DRIFT_CYL_FREQUENCIES),
            ("drift_source_round_fixed", "drift_round_fixed", "fixed", 0, 100.0, (0.70, 1.10)),
            ("drift_source_deep", "drift_round_fixed", "fixed", 0, -1.0, (1.10,))):
        target = case_dir(data, name)
        for file in ("HullMesh.pnl", "Hydrostatic.in"):
            shutil.copyfile(os.path.join(data, source, "input", file), os.path.join(target, file))
        write_control(os.path.join(target, "ControlFile.in"), depth=depth, frequencies=frequencies,
                      headings=DRIFT_CYL_HEADINGS)
        write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state=motion,
                           write_terms=write_terms, velocity_method="source")
    # drift_source_cyl with the iterative solver: an explicit source runs with ISOLV = 2, on its own dense operator
    target = case_dir(data, "drift_source_cyl_gmres")
    for file in ("HullMesh.pnl", "Hydrostatic.in"):
        shutil.copyfile(os.path.join(data, "drift_cyl", "input", file), os.path.join(target, file))
    write_control(os.path.join(target, "ControlFile.in"), depth=100.0, frequencies=(0.95,), headings=DRIFT_CYL_HEADINGS,
                  solver=2)
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state="free",
                       write_terms=0, velocity_method="source")
    target = case_dir(data, "drift_source_two_round")
    for body in (1, 2):
        for file in ("HullMesh_%d.pnl" % body, "Hydrostatic_%d.in" % body):
            shutil.copyfile(os.path.join(data, "drift_two_round", "input", file), os.path.join(target, file))
    shutil.copyfile(os.path.join(data, "drift_two_round", "input", "ControlFile.in"), os.path.join(target, "ControlFile.in"))
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=2, drift_methods=both, motion_state="free",
                       write_terms=0, velocity_method="source")

    # Quadratic QTFs: the free rounded hull with the limit frequencies (which must stay out of the QTF grid) and a
    # qtf_max_dw that drops the pair (0.70, 1.10) from .10d, and the two rounded hulls with every heading pair
    target = case_dir(data, "qtf_round")
    for file in ("HullMesh.pnl", "Hydrostatic.in"):
        shutil.copyfile(os.path.join(data, "drift_round", "input", file), os.path.join(target, file))
    write_control(os.path.join(target, "ControlFile.in"), frequencies=DRIFT_CYL_FREQUENCIES, headings=DRIFT_CYL_HEADINGS,
                  sybo=1)
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state="free",
                       write_terms=0, velocity_method="source", qtf=3, qtf_max_dw=0.3)
    # The radiation potentials of the indirect method (qtf_terms = body): the qtf_round case with the check file, and the same
    # hull on a low-frequency grid whose differences go down to 0.05 rad/s, with the zero frequency of SYBO = 1 to compare
    for name, frequencies, options in (("qtf_round_body", DRIFT_CYL_FREQUENCIES, dict(qtf=3, qtf_max_dw=0.3)),
                                       ("qtf_round_low", QTF_LOW_FREQUENCIES, dict(qtf=1))):
        target = case_dir(data, name)
        for file in ("HullMesh.pnl", "Hydrostatic.in"):
            shutil.copyfile(os.path.join(data, "drift_round", "input", file), os.path.join(target, file))
        write_control(os.path.join(target, "ControlFile.in"), frequencies=frequencies, headings=DRIFT_CYL_HEADINGS, sybo=1)
        write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods=both, motion_state="free",
                           write_terms=1, velocity_method="source", qtf_terms="body", **options, qtf_b2="body",
                           qtf_edge_weights="off")
    target = case_dir(data, "qtf_two_round")
    for file in ("HullMesh_1.pnl", "HullMesh_2.pnl", "Hydrostatic_1.in", "Hydrostatic_2.in", "ControlFile.in"):
        shutil.copyfile(os.path.join(data, "drift_two_round", "input", file), os.path.join(target, file))
    # qtf_b2 has no effect on the quadratic part: the log says so
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=2, drift_methods=both, motion_state="free",
                       write_terms=0, velocity_method="source", qtf=3, qtf_b2="body")
    write_qtf_body_fixtures(data, both)
    write_qtf_field_fixtures(data, both)
    write_qtf_fs_fixtures(data, both)
    write_qtf_directfs_fixtures(data, both)
    write_qtf_directsum_fixtures(data)
    write_qtf_indsum_fixtures(data)
    write_qtf_motion_fixtures(data)
    write_array_fixture(data)

    # The control-surface method on the hull of drift_cyl: held fixed, and with the limit frequencies and all heading pairs
    for name, control, options in (("control_cyl", dict(), dict(mean_drift=1, drift_methods="far control", write_terms=1,
                                                                motion_state="fixed")),
                                   ("control_cyl_sybo", dict(sybo=1), dict(drift_methods="far near control",
                                                                           motion_state="free", write_terms=0, mean_drift=2))):
        target = case_dir(data, name)
        for file in ("HullMesh.pnl", "Hydrostatic.in"):
            shutil.copyfile(os.path.join(path, file), os.path.join(target, file))
        write_control(os.path.join(target, "ControlFile.in"), frequencies=DRIFT_CYL_FREQUENCIES,
                      headings=DRIFT_CYL_HEADINGS, **control)
        write_second_order(os.path.join(target, "SecondOrder.in"), **options)

    write_control_physics(data)


def write_qtf_body_fixtures(data, both):
    """Fixtures of QTF_Indirect.11d (qtf_terms = body), besides qtf_round_body and qtf_round_low. Kept small: two
    frequencies where one pair is enough."""
    body = dict(mean_drift=1, drift_methods=both, motion_state="free", write_terms=1, qtf_terms="body", qtf=1,
                qtf_b2="body", qtf_edge_weights="off")
    # The rounded hull of qtf_round_body with irregular frequency removal, as a half mesh, and the whole mesh without
    # removal as their reference. Velocity by differencing in all three, since the source solve does not take IRSP = 1.
    for name, irsp, half in (("qtf_round_body_ref", 0, False), ("qtf_round_body_irsp", 1, False),
                             ("qtf_half_body", 0, True)):
        target = case_dir(data, name)
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                         half_y=half, **ROUND_MESH)
        if irsp == 1:
            make_mesh.write_waterplane(os.path.join(target, "WaterPlaneMesh.pnl"), ROUND_MESH["radius"],
                                       ROUND_MESH["ntheta"], ROUND_MESH["nr"])
        write_control(os.path.join(target, "ControlFile.in"), frequencies=QTF_BODY_FREQUENCIES, headings=DRIFT_CYL_HEADINGS,
                      irsp=irsp)
        write_second_order(os.path.join(target, "SecondOrder.in"), **body)
    # The direct method (qtf_direct = 1) on the inputs of qtf_round_body_irsp: the lid rows of the direct right side
    target = case_dir(data, "qtf_direct_irsp")
    copy_inputs(data, "qtf_round_body_irsp", target, ("HullMesh.pnl", "Hydrostatic.in", "WaterPlaneMesh.pnl",
                                                      "ControlFile.in"))
    write_second_order(os.path.join(target, "SecondOrder.in"), **dict(body, qtf_direct=1))
    write_qtf_direct_fixtures(data, body)
    # Two of the small rounded hulls far apart, with every heading pair, and one alone
    for name, origins, pairs in (("qtf_two_round_body", [(0.0, 0.0), (0.0, QTF_DISTANT_SEPARATION)], 2),
                                 ("qtf_isolated_body", None, 1)):
        target = case_dir(data, name)
        for b in ((1, 2) if origins else (0,)):
            suffix = "_%d" % b if b else ""
            make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh%s.pnl" % suffix),
                                             os.path.join(target, "Hydrostatic%s.in" % suffix), **TWO_ROUND_MESH)
        write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=QTF_DISTANT_FREQUENCIES,
                      headings=DRIFT_CYL_HEADINGS, body_origins=origins)
        write_second_order(os.path.join(target, "SecondOrder.in"), **dict(body, mean_drift=pairs, velocity_method="source"))
    # Every second frequency of qtf_round_low: psi is solved at each difference frequency, so the grid spacing must not
    # change the common pairs
    target = case_dir(data, "qtf_round_low_spacing")
    for file in ("HullMesh.pnl", "Hydrostatic.in"):
        shutil.copyfile(os.path.join(data, "drift_round", "input", file), os.path.join(target, file))
    write_control(os.path.join(target, "ControlFile.in"), frequencies=QTF_LOW_FREQUENCIES[::2], headings=DRIFT_CYL_HEADINGS)
    write_second_order(os.path.join(target, "SecondOrder.in"), **dict(body, velocity_method="source"))
    # The period grid of QTF_PERIOD_GRID on the rounded hull: every pair finds its psi (final review, Important 1)
    target = case_dir(data, "qtf_period_body")
    make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                     **ROUND_MESH)
    write_control(os.path.join(target, "ControlFile.in"), frequencies=QTF_PERIOD_GRID, headings=(0.0,), input_type=4)
    write_second_order(os.path.join(target, "SecondOrder.in"), **body)
    write_qtf_sharp_fixtures(data, body)


def write_qtf_direct_fixtures(data, body):
    """Fixtures of the direct method (qtf_direct = 1, QTF_Direct.12d) against the indirect one (QTF_Indirect.11d with
    qtf_b2 = body) of the same run, Phase 7a. Each is an indirect fixture with qtf_direct = 1, or a variant of one."""
    direct = dict(body, qtf_direct=1)
    # The rounded hull of qtf_round_body (480 panels, three frequencies, two headings)
    target = case_dir(data, "qtf_direct_round")
    copy_inputs(data, "qtf_round_body", target, ("HullMesh.pnl", "Hydrostatic.in", "ControlFile.in"))
    write_second_order(os.path.join(target, "SecondOrder.in"),
                       **dict(direct, qtf=3, qtf_max_dw=0.3, velocity_method="source"))
    # The whole mesh and the half mesh (ISY = 1) of qtf_round_body_ref and qtf_half_body, and the whole mesh with ISOLV = 2
    # (velocity by differencing in all three: the source solve needs ISOLV = 1)
    for name, twin in (("qtf_direct_full", "qtf_round_body_ref"), ("qtf_direct_half", "qtf_half_body"),
                       ("qtf_direct_gmres", "qtf_round_body_ref")):
        target = case_dir(data, name)
        copy_inputs(data, twin, target, ("HullMesh.pnl", "Hydrostatic.in"))
        write_control(os.path.join(target, "ControlFile.in"), frequencies=QTF_BODY_FREQUENCIES, headings=DRIFT_CYL_HEADINGS,
                      solver=2 if name == "qtf_direct_gmres" else None)
        write_second_order(os.path.join(target, "SecondOrder.in"), **direct)
    # Two small rounded hulls close together (the layout of drift_two_round), with every heading pair
    target = case_dir(data, "qtf_direct_two")
    for b in (1, 2):
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh_%d.pnl" % b),
                                         os.path.join(target, "Hydrostatic_%d.in" % b), **TWO_ROUND_MESH)
    write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=QTF_DISTANT_FREQUENCIES,
                  headings=DRIFT_CYL_HEADINGS, body_origins=[(0.0, 0.0), (0.0, QTF_DIRECT_SEPARATION)])
    write_second_order(os.path.join(target, "SecondOrder.in"), **dict(direct, mean_drift=2, velocity_method="source"))
    # One such hull alone, with the same inputs: its mesh error of the moments is the scale of that of qtf_direct_two
    target = case_dir(data, "qtf_direct_one")
    make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                     **TWO_ROUND_MESH)
    write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=QTF_DISTANT_FREQUENCIES,
                  headings=DRIFT_CYL_HEADINGS)
    write_second_order(os.path.join(target, "SecondOrder.in"), **dict(direct, mean_drift=2, velocity_method="source"))
    # qtf_direct = 1 with qtf_field = 1 (QTF_Field.txt, Phase 7c-1): the hull of qtf_direct_one, the difference QTF, a pressure
    # point and an elevation point off the hull
    target = case_dir(data, "qtf_direct_field")
    make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                     **TWO_ROUND_MESH)
    write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=QTF_DISTANT_FREQUENCIES,
                  headings=(0.0,), field_points=((15.0, 0.0, 0.0), (0.0, 15.0, -3.0)))
    write_second_order(os.path.join(target, "SecondOrder.in"),
                       **dict(direct, mean_drift=1, velocity_method="source", qtf_field=1))
    # The same hull, six field points (three on z = 0, so elevation points) and the difference QTF, with qtf_direct = 1 and
    # with qtf_direct = 0 (Phase 7c-1): the second run is the independent reference of the partial columns, and
    # qtf_direct_field_six/expected_direct.txt holds the direct part of the solved rows (extract_direct_field_expected.py)
    for name, mode in (("qtf_direct_field_six", 1), ("qtf_direct_field_six_off", 0)):
        target = case_dir(data, name)
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                         **TWO_ROUND_MESH)
        write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=QTF_DISTANT_FREQUENCIES,
                      headings=(0.0,), field_points=QTF_DIRECT_FIELD_POINTS)
        write_second_order(os.path.join(target, "SecondOrder.in"),
                           **dict(body, qtf_direct=mode, mean_drift=1, velocity_method="source", qtf_field=1))
    # The sharp cylinder of qtf_sharp_b2_body (m1, the mesh of drift_cyl) and the same at half the panel size (m2)
    for name, mesh in (("qtf_direct_sharp_m1", DRIFT_CYL_MESH), ("qtf_direct_sharp_m2", QTF_DIRECT_SHARP_M2)):
        target = case_dir(data, name)
        make_mesh.write_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"), **mesh)
        write_control(os.path.join(target, "ControlFile.in"), frequencies=QTF_SHARP_FREQUENCIES, headings=(0.0,),
                      threads=CONTROL_THREADS)
        write_second_order(os.path.join(target, "SecondOrder.in"),
                           **dict(direct, velocity_method="source", qtf_max_dw=0.3))
    # IRSP = 1 with lid meshes that have no panels: the direct method stops in its set-up, for one body and for two
    target = case_dir(data, "qtf_direct_no_lid")
    copy_inputs(data, "qtf_round_body_ref", target, ("HullMesh.pnl", "Hydrostatic.in"))
    make_mesh.write_mesh(os.path.join(target, "WaterPlaneMesh.pnl"), make_mesh.Mesh(), title="Waterplane Mesh File")
    write_control(os.path.join(target, "ControlFile.in"), frequencies=QTF_BODY_FREQUENCIES, headings=(0.0,), irsp=1)
    write_second_order(os.path.join(target, "SecondOrder.in"), **direct)
    target = case_dir(data, "qtf_direct_no_lid_two")
    for b in (1, 2):
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh_%d.pnl" % b),
                                         os.path.join(target, "Hydrostatic_%d.in" % b), **TWO_ROUND_MESH)
        make_mesh.write_mesh(os.path.join(target, "WaterPlaneMesh_%d.pnl" % b), make_mesh.Mesh(),
                             title="Waterplane Mesh File")
    write_control(os.path.join(target, "ControlFile.in"), depth=50.0, frequencies=QTF_DISTANT_FREQUENCIES,
                  headings=(0.0,), body_origins=[(0.0, 0.0), (0.0, QTF_DIRECT_SEPARATION)], irsp=1)
    write_second_order(os.path.join(target, "SecondOrder.in"), **direct)


def write_qtf_sharp_fixtures(data, body):
    """The sharp cylinder of drift_cyl, free, heading 0, with B2 by the control surface and by the hull, for the comparison
    with the exact reference of truncated_cylinder_reference.py. On CONTROL_THREADS threads: the fields on C and F are
    evaluated at each frequency and each difference frequency."""
    # C and F at 3 m panels (default: the median hull panel, 1474 points): B2 within 1% of the default, half the run time.
    # The control case has the default (qtf_edge_weights = off); qtf_sharp_b2_edges is the same with the weights on
    control = {key: value for key, value in body.items() if key != "qtf_edge_weights"}
    for name, base, b2 in (("qtf_sharp_b2_control", control, dict(qtf_b2="control", cs_panel_size=3.0)),
                           ("qtf_sharp_b2_edges", control, dict(qtf_b2="control", cs_panel_size=3.0,
                                                                qtf_edge_weights="on")),
                           ("qtf_sharp_b2_body", body, dict(qtf_b2="body"))):
        target = case_dir(data, name)
        copy_inputs(data, "drift_cyl", target, ("HullMesh.pnl", "Hydrostatic.in"))
        write_control(os.path.join(target, "ControlFile.in"), frequencies=QTF_SHARP_FREQUENCIES, headings=(0.0,),
                      threads=CONTROL_THREADS)
        write_second_order(os.path.join(target, "SecondOrder.in"),
                           **dict(base, velocity_method="source", qtf_max_dw=0.3, **b2))
    # Routes of qtf_b2 = control: psi of Omega = 0.23 from a radiation-only solve, from the main grid, and on the half mesh,
    # with the edge weights on (so that the half mesh checks them too)
    for name, hull, frequencies, max_dw in (("qtf_b2c_rad", "drift_cyl", QTF_B2C_FREQUENCIES, 0.3),
                                            ("qtf_b2c_main", "drift_cyl", QTF_B2C_MAIN_FREQUENCIES, 0.23),
                                            ("qtf_b2c_half", "drift_cyl_half", QTF_B2C_FREQUENCIES, 0.3)):
        target = case_dir(data, name)
        copy_inputs(data, hull, target, ("HullMesh.pnl", "Hydrostatic.in"))
        write_control(os.path.join(target, "ControlFile.in"), frequencies=frequencies, headings=(0.0,),
                      threads=CONTROL_THREADS)
        write_second_order(os.path.join(target, "SecondOrder.in"),
                           **dict(control, velocity_method="source", qtf_max_dw=max_dw, qtf_b2="control",
                                  cs_panel_size=6.0, qtf_edge_weights="on"))
    write_qtf_default_b2_fixtures(data, control)


def write_qtf_default_b2_fixtures(data, control):
    """The default qtf_b2 = control on the routes the fixtures above pin to qtf_b2 = body, each against its twin (final
    review, Important 2): two bodies (qtf_two_round_body), IRSP = 1 (qtf_round_body_irsp), and drift_methods = control
    together with qtf_b2 = control, where B2 takes C and F from the drift (qtf_b2c_rad). On CONTROL_THREADS threads."""
    twins = (("qtf_two_round_control", "qtf_two_round_body"), ("qtf_irsp_control", "qtf_round_body_irsp"))
    for name, twin in twins:
        target = case_dir(data, name)
        source = os.path.join(data, twin, "input")
        for file in sorted(os.listdir(source)):
            if file in ("ControlFile.in", "SecondOrder.in"):
                continue
            shutil.copyfile(os.path.join(source, file), os.path.join(target, file))
        with open(os.path.join(source, "ControlFile.in")) as f:
            text = f.read()
        old = "    Number of threads       1\n"
        assert old in text, twin
        with open(os.path.join(target, "ControlFile.in"), "w") as f:
            f.write(text.replace(old, "    Number of threads       %d\n" % CONTROL_THREADS))
        options = {}
        with open(os.path.join(source, "SecondOrder.in")) as f:
            for line in f:
                if "=" in line and not line.startswith("!"):
                    key, value = (part.strip() for part in line.split("=", 1))
                    options[key] = value
        # The defaults: qtf_b2 = control, qtf_edge_weights = off, C and F at the median hull panel
        del options["qtf_b2"], options["qtf_edge_weights"]
        write_second_order(os.path.join(target, "SecondOrder.in"), **options)
    target = case_dir(data, "qtf_b2c_drift")
    copy_inputs(data, "drift_cyl", target, ("HullMesh.pnl", "Hydrostatic.in"))
    write_control(os.path.join(target, "ControlFile.in"), frequencies=QTF_B2C_FREQUENCIES, headings=(0.0,),
                  threads=CONTROL_THREADS)
    write_second_order(os.path.join(target, "SecondOrder.in"),
                       **dict(control, drift_methods="far near control", velocity_method="source", qtf_max_dw=0.3,
                              qtf_b2="control", cs_panel_size=6.0, qtf_edge_weights="on"))


def write_qtf_field_fixtures(data, both):
    """Fixtures of QTF_FieldPartial.txt (qtf_field = 1): the rounded hull with the limit frequencies and every heading pair,
    its half mesh against the whole mesh (the set-up of qtf_half_body), a hull too small to scatter, and the two ways the
    field points can stop the run. The reader needs near in drift_methods for every qtf."""
    field = dict(mean_drift=2, drift_methods=both, motion_state="free", write_terms=0, qtf=3, qtf_max_dw=0.3, qtf_field=1)

    def rounded_case(name, frequencies, points, half=False, sybo=0, **options):
        target = case_dir(data, name)
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                         half_y=half, **ROUND_MESH)
        write_control(os.path.join(target, "ControlFile.in"), frequencies=frequencies, headings=DRIFT_CYL_HEADINGS,
                      sybo=sybo, field_points=points)
        write_second_order(os.path.join(target, "SecondOrder.in"), **dict(field, **options))

    rounded_case("qtf_field", DRIFT_CYL_FREQUENCIES, QTF_FIELD_POINTS, sybo=1)
    # The half mesh (ISY = 1) and the whole mesh of the same hull, at the frequencies and headings of qtf_half_body
    rounded_case("qtf_field_half", QTF_BODY_FREQUENCIES, QTF_FIELD_POINTS, half=True)
    rounded_case("qtf_field_full", QTF_BODY_FREQUENCIES, QTF_FIELD_POINTS)
    # A point inside the hull, and no points at all
    rounded_case("qtf_field_inside", DRIFT_CYL_FREQUENCIES, QTF_FIELD_POINTS + ((0.0, 0.0, -5.0),), sybo=1)
    rounded_case("qtf_field_no_points", DRIFT_CYL_FREQUENCIES, (), sybo=1)
    for number, mesh in enumerate(QTF_CONVERGENCE_MESHES, 1):
        target = case_dir(data, "qtf_field_m%d" % number)
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                         **dict(TWO_ROUND_MESH, **mesh))
        write_control(os.path.join(target, "ControlFile.in"), depth=100.0, frequencies=QTF_CONVERGENCE_FREQUENCIES,
                      headings=(0.0,), field_points=QTF_CONVERGENCE_POINTS)
        write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods="near", motion_state="free",
                           write_terms=0, qtf=3, qtf_field=1, velocity_method="source")
    target = case_dir(data, "qtf_field_tiny")
    make_mesh.write_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"), **QTF_TINY_MESH)
    write_control(os.path.join(target, "ControlFile.in"), depth=QTF_TINY_DEPTH, frequencies=(QTF_TINY_FREQUENCY,),
                  headings=(0.0,), field_points=QTF_TINY_POINTS)
    write_second_order(os.path.join(target, "SecondOrder.in"), **dict(field, mean_drift=1))


def write_qtf_fs_fixtures(data, both):
    """Fixtures of the free-surface integral (qtf_terms = full): the small rounded hull with the generated inner mesh, its
    qtf_terms = body twin, its half mesh, the main grid with Omega = 0.2 rad/s on it, IRSP = 1 and its IRSP = 0 reference
    on a finer mesh of the hull, and two hulls with FSInnerMesh.pnl. Velocity by differencing in all (the source solve
    does not take IRSP = 1). On CONTROL_THREADS threads."""
    full = dict(mean_drift=1, drift_methods=both, motion_state="free", write_terms=1, qtf_terms="full", qtf=1,
                qtf_b2="body", qtf_edge_weights="off", qtf_fs_radius=QTF_FS_RADIUS)
    for name, irsp, half, frequencies, options, hull in (
            ("qtf_fs_round", 0, False, QTF_FS_FREQUENCIES, {}, TWO_ROUND_MESH),
            ("qtf_fs_body", 0, False, QTF_FS_FREQUENCIES, dict(qtf_terms="body"), TWO_ROUND_MESH),
            ("qtf_fs_half", 0, True, QTF_FS_FREQUENCIES, {}, TWO_ROUND_MESH),
            ("qtf_fs_main", 0, False, QTF_FS_MAIN_FREQUENCIES, dict(qtf_max_dw=0.2), TWO_ROUND_MESH),
            ("qtf_fs_irsp_ref", 0, False, QTF_FS_FREQUENCIES, {}, QTF_FS_IRSP_MESH),
            ("qtf_fs_irsp", 1, False, QTF_FS_FREQUENCIES, {}, QTF_FS_IRSP_MESH)):
        target = case_dir(data, name)
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                         half_y=half, **hull)
        if irsp == 1:
            make_mesh.write_waterplane(os.path.join(target, "WaterPlaneMesh.pnl"), hull["radius"], hull["ntheta"],
                                       hull["nr"])
        write_control(os.path.join(target, "ControlFile.in"), depth=QTF_FS_DEPTH, frequencies=frequencies,
                      headings=DRIFT_CYL_HEADINGS, irsp=irsp, threads=CONTROL_THREADS)
        write_second_order(os.path.join(target, "SecondOrder.in"), **dict(full, **options))
    target = case_dir(data, "qtf_fs_two")
    for b in (1, 2):
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh_%d.pnl" % b),
                                         os.path.join(target, "Hydrostatic_%d.in" % b), **TWO_ROUND_MESH)
    free = two_body_free_surface(QTF_FS_TWO_OFFSET, TWO_ROUND_MESH["radius"], TWO_ROUND_MESH["ntheta"], QTF_FS_TWO_RADIUS,
                                 QTF_FS_TWO_SPACING)
    make_mesh.write_mesh(os.path.join(target, "FSInnerMesh.pnl"), free, title="Free Surface Mesh File")
    write_control(os.path.join(target, "ControlFile.in"), depth=QTF_FS_DEPTH, frequencies=QTF_FS_FREQUENCIES,
                  headings=(0.0,), body_origins=[(0.0, QTF_FS_TWO_OFFSET), (0.0, -QTF_FS_TWO_OFFSET)],
                  threads=CONTROL_THREADS)
    write_second_order(os.path.join(target, "SecondOrder.in"), **dict(full, qtf_fs_radius=QTF_FS_TWO_RADIUS))


def write_qtf_directfs_fixtures(data, both):
    """Fixtures of the direct method with the free-surface forcing (qtf_direct = 1, qtf_terms = full): qtf_directfs_round,
    qtf_directfs_half, qtf_directfs_irsp and qtf_directfs_two. Velocity by differencing in all (the source solve does not
    take IRSP = 1), the generated inner mesh of the hull and FSInnerMesh.pnl of the two hulls."""
    full = dict(mean_drift=1, drift_methods=both, motion_state="free", write_terms=1, qtf_terms="full", qtf=1,
                qtf_max_dw=0.3, qtf_b2="body", qtf_edge_weights="off", qtf_direct=1)
    for name, irsp, half, frequencies in (("qtf_directfs_round", 0, False, QTF_DIRECTFS_FREQUENCIES),
                                          ("qtf_directfs_half", 0, True, QTF_DIRECTFS_FREQUENCIES),
                                          ("qtf_directfs_irsp", 1, False, QTF_BODY_FREQUENCIES)):
        target = case_dir(data, name)
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                         half_y=half, **ROUND_MESH)
        if irsp == 1:
            make_mesh.write_waterplane(os.path.join(target, "WaterPlaneMesh.pnl"), ROUND_MESH["radius"],
                                       ROUND_MESH["ntheta"], ROUND_MESH["nr"])
        write_control(os.path.join(target, "ControlFile.in"), depth=QTF_DIRECTFS_DEPTH, frequencies=frequencies,
                      headings=DRIFT_CYL_HEADINGS, irsp=irsp, threads=QTF_DIRECTFS_THREADS)
        write_second_order(os.path.join(target, "SecondOrder.in"), **full)
    # Two hulls with FSInnerMesh.pnl, the layout of qtf_fs_two: the layout is its own mirror image about y = 0
    target = case_dir(data, "qtf_directfs_two")
    for b in (1, 2):
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh_%d.pnl" % b),
                                         os.path.join(target, "Hydrostatic_%d.in" % b), **TWO_ROUND_MESH)
    free = two_body_free_surface(QTF_FS_TWO_OFFSET, TWO_ROUND_MESH["radius"], TWO_ROUND_MESH["ntheta"], QTF_FS_TWO_RADIUS,
                                 QTF_FS_TWO_SPACING)
    make_mesh.write_mesh(os.path.join(target, "FSInnerMesh.pnl"), free, title="Free Surface Mesh File")
    write_control(os.path.join(target, "ControlFile.in"), depth=QTF_FS_DEPTH, frequencies=QTF_FS_FREQUENCIES,
                  headings=(0.0,), body_origins=[(0.0, QTF_FS_TWO_OFFSET), (0.0, -QTF_FS_TWO_OFFSET)],
                  threads=QTF_DIRECTFS_THREADS)
    write_second_order(os.path.join(target, "SecondOrder.in"),
                       **dict(full, qtf_fs_radius=QTF_FS_TWO_RADIUS))


def two_body_free_surface(offset, wl_radius, ntheta, radius, spacing):
    """FSInnerMesh.pnl of two hulls with the waterline polygons of make_mesh.revolved (ntheta nodes at wl_radius) about
    (0, +-offset): the plane z = 0 between the waterlines and the polygon of the circle of the given radius about the origin,
    as triangles with HAMS normals -z, mirror symmetric about y = 0 by construction. The half y >= 0 is a Delaunay
    triangulation (make_mesh._Triangulation) of: the waterline nodes of the upper hull, the nodes of the upper half of the
    circle, nodes on y = 0 spaced from the waterline spacing up to spacing, rings around the waterline (spacing growing by
    make_mesh.FS_GROWTH, as make_mesh.oc4_free_surface) and in from the circle, and a hexagonal lattice of the given
    spacing elsewhere; the hull centre is added and its triangles removed, so that the waterplane stays a hole. The nodes
    on y = 0 go in last, in ascending x, so that no three of them form a triangle. Then the half is mirrored. Checked: the
    triangles tile the half exactly (area) and its boundary is the waterline, the arc and y = 0."""
    a0 = 2.0 * math.pi * wl_radius / ntheta
    c_count = 2 * max(8, int(math.ceil(math.pi * radius / spacing)))
    wl = [(wl_radius * math.cos(2.0 * math.pi * j / ntheta), offset + wl_radius * math.sin(2.0 * math.pi * j / ntheta))
          for j in range(ntheta)]
    arc = [(radius * math.cos(2.0 * math.pi * k / c_count), radius * math.sin(2.0 * math.pi * k / c_count))
           for k in range(1, c_count // 2)]
    xs = [0.0]
    step = a0
    while xs[-1] + step <= radius - 0.5 * step:
        xs.append(xs[-1] + step)
        step = min(spacing, step * make_mesh.FS_GROWTH)
    line = sorted(set([-x for x in xs] + xs))
    line = [(-radius, 0.0)] + [(x, 0.0) for x in line] + [(radius, 0.0)]
    centre = (0.0, offset)
    accepted = []

    def clear(p, sp, own):
        if math.hypot(p[0], p[1]) > radius - 0.5 * sp or p[1] < 0.5 * sp:
            return False
        if math.hypot(p[0] - centre[0], p[1] - centre[1]) < wl_radius + (0.3 if own == 0 else 0.6) * sp:
            return False
        return all(math.hypot(p[0] - q[0], p[1] - q[1]) >= 0.7 * sp for q, owner in accepted if owner != own)

    sources = [(centre, wl_radius, a0, 1.0, 0), ((0.0, 0.0), radius, 2.0 * math.pi * radius / c_count, -1.0, -1)]
    state = [dict(radius=r, spacing=a) for _, r, a, _, _ in sources]
    level = 0
    while any(st["spacing"] < spacing for st in state):
        level += 1
        candidates = []
        for (c, _, a, direction, owner), st in zip(sources, state):
            if st["spacing"] >= spacing:
                continue
            sp = min(spacing, a * make_mesh.FS_GROWTH ** level)
            st["radius"] += direction * 0.5 * math.sqrt(3.0) * 0.5 * (st["spacing"] + sp)
            st["spacing"] = sp
            count = max(6, int(round(2.0 * math.pi * st["radius"] / sp)))
            shift = math.pi / count if level % 2 else 0.0
            ring = [make_mesh._ring_point(c[0], c[1], st["radius"], count, k, 0.0, shift)[:2] for k in range(count)]
            candidates += [(p, sp, owner) for p in ring]
        kept = [(p, owner) for p, sp, owner in candidates if clear(p, sp, owner)
                and all(math.hypot(p[0] - q[0], p[1] - q[1]) >= 0.7 * sp for q, _, o in candidates if o != owner)]
        accepted += kept
    rows = int(radius / (0.5 * math.sqrt(3.0) * spacing)) + 1
    for row in range(1, rows + 1):
        y = row * 0.5 * math.sqrt(3.0) * spacing
        shift = 0.5 * spacing if row % 2 else 0.0
        for col in range(-rows - 1, rows + 2):
            p = (col * spacing + shift, y)
            if clear(p, spacing, None) and all(math.hypot(p[0] - q[0], p[1] - q[1]) >= 0.75 * spacing
                                                for q, _ in accepted):
                accepted.append((p, -2))
    free = [p for p, _ in accepted]
    jitter = [((math.sin(12.9898 * i + 78.233) * 43758.5453) % 1.0 - 0.5, (math.sin(39.346 * i + 11.135) * 24634.6345) % 1.0
               - 0.5) for i in range(len(free))]
    free = [(p[0] + 1e-6 * j[0], p[1] + 1e-6 * j[1]) for p, j in zip(free, jitter)]
    points = wl + arc + line + [centre] + free
    n_wl, n_arc, n_line = len(wl), len(arc), len(line)
    first_line = n_wl + n_arc
    i_centre = first_line + n_line
    order = [i_centre] + list(range(i_centre + 1, len(points))) + list(range(first_line)) + \
        list(range(first_line, first_line + n_line))
    triangles = [t for t in make_mesh._Triangulation(points, order).triangles if i_centre not in t]

    # Checks of the half: the area, and the boundary edges (used once) are the waterline, the arc and y = 0
    area = sum(abs(make_mesh._signed_area(*[points[i] for i in t])) for t in triangles)
    boundary = [line[-1]] + arc + [line[0]] + line[1:-1]
    region = make_mesh.polygon_moments(boundary)[0] - make_mesh.polygon_moments(wl)[0]
    if abs(area - region) > 1e-9 * region:
        raise ValueError("the half of FSInnerMesh.pnl does not tile: %.9f against %.9f m^2" % (area, region))
    use = {}
    for t in triangles:
        for k in range(3):
            key = (min(t[k], t[(k + 1) % 3]), max(t[k], t[(k + 1) % 3]))
            use[key] = use.get(key, 0) + 1
    expected = set()
    for k in range(n_wl):
        expected.add((min(k, (k + 1) % n_wl), max(k, (k + 1) % n_wl)))
    chain = [first_line + n_line - 1] + list(range(n_wl, n_wl + n_arc)) + list(range(first_line, first_line + n_line))
    for k in range(len(chain) - 1):
        expected.add((min(chain[k], chain[k + 1]), max(chain[k], chain[k + 1])))
    found = set(key for key, count in use.items() if count == 1)
    if found != expected or max(use.values()) > 2:
        raise ValueError("the boundary of the half of FSInnerMesh.pnl is not the waterline, the arc and y = 0")
    smallest = min(abs(make_mesh._signed_area(*[points[i] for i in t])) for t in triangles)
    if smallest < 1e-6 * a0 ** 2:
        raise ValueError("FSInnerMesh.pnl has a degenerate triangle")

    out = make_mesh.Mesh()
    for t in triangles:
        corners = [points[i] + (0.0,) for i in t]
        make_mesh._add_oriented(out, corners, (0.0, 0.0, -1.0))
        make_mesh._add_oriented(out, [(x, -y, z) for x, y, z in corners], (0.0, 0.0, -1.0))
    return out


def copy_inputs(data, source, target, files):
    for file in files:
        shutil.copyfile(os.path.join(data, source, "input", file), os.path.join(target, file))


def write_control_physics(data):
    """The control-surface method against far-field, exact results and itself. These run on CONTROL_THREADS threads, with as
    few frequencies and headings as each test needs: the field rows cost about 50 s per frequency on one thread at 448 hull
    panels."""
    hull = ("HullMesh.pnl", "Hydrostatic.in")
    two_hulls = ("HullMesh_1.pnl", "Hydrostatic_1.in", "HullMesh_2.pnl", "Hydrostatic_2.in")
    one = (CONTROL_FREQUENCY,)
    fixed = dict(mean_drift=1, drift_methods="far control", write_terms=0, motion_state="fixed")
    free = dict(fixed, motion_state="free")
    # (name, source fixture, files, ControlFile.in options, SecondOrder.in options)
    cases = [
        ("control_cyl_free", "drift_cyl", hull, dict(frequencies=DRIFT_CYL_FREQUENCIES), free),
        ("control_cyl_wide", "drift_cyl", hull, dict(frequencies=one), dict(fixed, cs_margin=30)),
        ("control_cyl_box", "drift_cyl", hull, dict(frequencies=one), dict(fixed, cs_shape="box")),
        ("control_bottom", "drift_field_0p01", hull, dict(depth=BOTTOM_MOUNTED_MESH["draft"],
                                                          frequencies=BOTTOM_MOUNTED_FREQUENCIES, headings=(0.0,)), fixed),
        ("control_box", "drift_box", hull, dict(depth=50.0, frequencies=OBLIQUE_FREQUENCIES, headings=(30.0,)), fixed),
        # C at half the default panel size: with the default, the sum over the bodies is 2.28% from far-field, with this 0.58%
        ("control_two_round", "drift_two_round", two_hulls,
         dict(depth=50.0, frequencies=(1.35,), body_origins=[(0.0, 0.0), (0.0, 30.0)]),
         dict(free, drift_methods="far near control", cs_panel_size=0.75)),
        ("control_far_apart", "drift_far_apart", two_hulls,
         dict(depth=50.0, frequencies=(FAR_APART_FREQUENCY,), headings=(0.0,),
              body_origins=[(0.0, 0.0), (0.0, FAR_APART_SEPARATION)]), free),
        ("control_isolated", "drift_isolated", hull, dict(depth=50.0, frequencies=(FAR_APART_FREQUENCY,), headings=(0.0,)),
         free),
        ("control_irsp", "drift_irsp", hull + ("WaterPlaneMesh.pnl",),
         dict(frequencies=IRSP_FREQUENCIES, headings=(0.0,), irsp=1), free),
        ("control_irsp_ref", "drift_irsp_ref", hull, dict(frequencies=IRSP_FREQUENCIES, headings=(0.0,)), free),
        ("control_half", "drift_cyl_half", hull, dict(frequencies=one), free),
        ("control_gmres", "drift_cyl", hull, dict(frequencies=one, solver=2), free),
        ("control_pairs", "drift_cyl", hull, dict(frequencies=one), dict(free, mean_drift=2)),
        # The source route on C, with near-field by differencing: the driver builds the sources on a scratch copy of the
        # state. control_source_ref is the same case without control, for the near-field rows
        ("control_source", "drift_cyl", hull, dict(frequencies=DRIFT_CYL_FREQUENCIES),
         dict(free, drift_methods="far near control", velocity_method="differencing", cs_velocity="source")),
        ("control_source_ref", "drift_cyl", hull, dict(frequencies=DRIFT_CYL_FREQUENCIES),
         dict(free, drift_methods="far near", velocity_method="differencing")),
        # Deep water: the Green function goes by INFGREEN3D, as drift_source_deep
        ("control_deep", "drift_round_fixed", hull, dict(depth=-1.0, frequencies=(1.10,)), fixed),
    ]
    # The finite-difference step of the green route. 0.02, the default, is control_cyl
    for step in CONTROL_STEPS:
        cases.append(("control_step_%s" % str(step).replace(".", "p"), "drift_cyl", hull, dict(frequencies=one),
                      dict(fixed, cs_fd_step=step)))
    for name, source, files, control, options in cases:
        target = case_dir(data, name)
        copy_inputs(data, source, target, files)
        control = dict(dict(headings=DRIFT_CYL_HEADINGS, threads=CONTROL_THREADS), **control)
        write_control(os.path.join(target, "ControlFile.in"), **control)
        write_second_order(os.path.join(target, "SecondOrder.in"), **options)


def write_qtf_directsum_fixtures(data):
    """Fixtures of the direct method at the sum frequency (QTF_Direct.12s), Phase 7c-2: qtf_directsum_round,
    qtf_directsum_irsp, qtf_directsum_half and its whole mesh qtf_directsum_halfref, qtf_directsum_d1 and _d3 (qtf = 1 and
    3, the difference outputs must be the same), and qtf_directsum_field."""
    inputs = ("HullMesh.pnl", "Hydrostatic.in", "ControlFile.in")
    # qtf_direct_round with qtf = 3 (body terms, IRSP = 0, depth 100, velocity by the source solve)
    target = case_dir(data, "qtf_directsum_round")
    copy_inputs(data, "qtf_direct_round", target, inputs)
    write_second_order(os.path.join(target, "SecondOrder.in"),
                       **dict(mean_drift=1, drift_methods="far near", motion_state="free", write_terms=1, qtf_terms="body",
                              qtf=3, qtf_b2="body", qtf_edge_weights="off", qtf_direct=1, qtf_max_dw=0.3,
                              velocity_method="source"))
    # The lid hull of qtf_directfs_irsp, the sum only, with the free-surface terms
    full = dict(mean_drift=1, drift_methods="far near", motion_state="free", write_terms=1, qtf_terms="full", qtf=2,
                qtf_max_dw=0.3, qtf_b2="body", qtf_edge_weights="off", qtf_direct=1)
    target = case_dir(data, "qtf_directsum_irsp")
    copy_inputs(data, "qtf_directfs_irsp", target, inputs + ("WaterPlaneMesh.pnl",))
    write_second_order(os.path.join(target, "SecondOrder.in"), **full)
    # qtf_directsum_irsp with the default qtf_b2 = control (no qtf_b2 line), Phase 6b Task B2 fix 1: P_BODY of
    # QTF_DirectTermsSum.txt takes the control-surface B2, .12s and the D columns do not change
    target = case_dir(data, "qtf_directsum_q2_def")
    copy_inputs(data, "qtf_directfs_irsp", target, inputs + ("WaterPlaneMesh.pnl",))
    write_second_order(os.path.join(target, "SecondOrder.in"), **{key: value for key, value in full.items() if key != "qtf_b2"})
    # The same two difference runs, qtf = 1 and 3
    for name, qtf in (("qtf_directsum_d1", 1), ("qtf_directsum_d3", 3)):
        target = case_dir(data, name)
        copy_inputs(data, "qtf_directfs_irsp", target, inputs + ("WaterPlaneMesh.pnl",))
        write_second_order(os.path.join(target, "SecondOrder.in"),
                           **dict(full, qtf=qtf, qtf_fs_panel=QTF_DIRECTSUM_FS_PANEL, qtf_fs_modes=QTF_DIRECTSUM_FS_MODES))
    # The half mesh (ISY = 1) and the whole mesh of the rounded hull, IRSP = 0
    for name, half in (("qtf_directsum_half", True), ("qtf_directsum_halfref", False)):
        target = case_dir(data, name)
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                         half_y=half, **ROUND_MESH)
        write_control(os.path.join(target, "ControlFile.in"), depth=QTF_DIRECTFS_DEPTH,
                      frequencies=QTF_DIRECTSUM_HALF_FREQUENCIES, headings=DRIFT_CYL_HEADINGS, threads=QTF_DIRECTFS_THREADS)
        write_second_order(os.path.join(target, "SecondOrder.in"), **full)
    # qtf_direct_field_six with qtf = 3
    target = case_dir(data, "qtf_directsum_field")
    copy_inputs(data, "qtf_direct_field_six", target, inputs)
    write_second_order(os.path.join(target, "SecondOrder.in"),
                       **dict(mean_drift=1, drift_methods="far near", motion_state="free", write_terms=1, qtf_terms="body",
                              qtf=3, qtf_b2="body", qtf_edge_weights="off", qtf_direct=1, velocity_method="source",
                              qtf_field=1))


def write_qtf_indsum_fixtures(data):
    """Fixtures of the indirect sum frequency QTF (qtf_direct = 0, QTF_Indirect.11s), Phase 6b: the 7c-2 sum fixtures
    with qtf_direct = 0 (qtf_indsum_round, _irsp, _half, _halfref), qtf_indsum_gmres and _gmres_dir (qtf_indsum_irsp with the
    GMRES solve, Solver_type 2, without and with the direct solve), and the two hulls of qtf_directfs_two with qtf = 3:
    qtf_indsum_two, its qtf_direct = 1 twin qtf_indsum_two_dir and its qtf = 1 twin qtf_indsum_two1. The two-hull
    cases set qtf_fs_panel and qtf_fs_modes, so that the difference files do not depend on qtf = 3 (7c-2 final review)."""
    inputs = ("HullMesh.pnl", "Hydrostatic.in", "ControlFile.in")
    # qtf_directsum_round and qtf_directsum_irsp with qtf_direct = 0
    target = case_dir(data, "qtf_indsum_round")
    copy_inputs(data, "qtf_directsum_round", target, inputs)
    write_second_order(os.path.join(target, "SecondOrder.in"),
                       **dict(mean_drift=1, drift_methods="far near", motion_state="free", write_terms=1, qtf_terms="body",
                              qtf=3, qtf_b2="body", qtf_edge_weights="off", qtf_direct=0, qtf_max_dw=0.3,
                              velocity_method="source"))
    full = dict(mean_drift=1, drift_methods="far near", motion_state="free", write_terms=1, qtf_terms="full", qtf=2,
                qtf_max_dw=0.3, qtf_b2="body", qtf_edge_weights="off", qtf_direct=0)
    target = case_dir(data, "qtf_indsum_irsp")
    copy_inputs(data, "qtf_directsum_irsp", target, inputs + ("WaterPlaneMesh.pnl",))
    write_second_order(os.path.join(target, "SecondOrder.in"), **full)
    # The same with the GMRES solve (Solver_type 2, the unfactored matrix), and with the direct solve too (the direct
    # method re-factors the matrix when ISOLV /= 1)
    for name, direct in (("qtf_indsum_gmres", 0), ("qtf_indsum_gmres_dir", 1)):
        target = case_dir(data, name)
        copy_inputs(data, "qtf_directsum_irsp", target, inputs + ("WaterPlaneMesh.pnl",))
        write_control(os.path.join(target, "ControlFile.in"), depth=QTF_DIRECTFS_DEPTH, frequencies=QTF_BODY_FREQUENCIES,
                      headings=DRIFT_CYL_HEADINGS, irsp=1, threads=QTF_DIRECTFS_THREADS, solver=2)
        write_second_order(os.path.join(target, "SecondOrder.in"), **dict(full, qtf_direct=direct))
    # The half mesh (ISY = 1) and the whole mesh of the rounded hull, IRSP = 0
    for name, half in (("qtf_indsum_half", True), ("qtf_indsum_halfref", False)):
        target = case_dir(data, name)
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                         half_y=half, **ROUND_MESH)
        write_control(os.path.join(target, "ControlFile.in"), depth=QTF_DIRECTFS_DEPTH,
                      frequencies=QTF_DIRECTSUM_HALF_FREQUENCIES, headings=DRIFT_CYL_HEADINGS, threads=QTF_DIRECTFS_THREADS)
        write_second_order(os.path.join(target, "SecondOrder.in"), **full)
    # Two hulls with FSInnerMesh.pnl (the inputs of qtf_directfs_two)
    two_inputs = ("HullMesh_1.pnl", "HullMesh_2.pnl", "Hydrostatic_1.in", "Hydrostatic_2.in", "FSInnerMesh.pnl",
                  "ControlFile.in")
    two = dict(full, qtf=3, qtf_fs_radius=QTF_FS_TWO_RADIUS, qtf_fs_panel=QTF_DIRECTSUM_FS_PANEL,
               qtf_fs_modes=QTF_DIRECTSUM_FS_MODES)
    for name, options in (("qtf_indsum_two", two), ("qtf_indsum_two_dir", dict(two, qtf_direct=1)),
                          ("qtf_indsum_two1", dict(two, qtf=1))):
        target = case_dir(data, name)
        copy_inputs(data, "qtf_directfs_two", target, two_inputs)
        write_second_order(os.path.join(target, "SecondOrder.in"), **options)
    # qtf = 2 and qtf = 3 of qtf_indsum_irsp with the default qtf_b2 = control and the same inner mesh (qtf_fs_panel and
    # qtf_fs_modes given), Phase 6b Task B2: .11s and QTF_PotentialTermsSum.txt are those of the one B2 form
    # (one heading, two frequencies: only the equality of the two runs is tested, and the pairs off the diagonal exist)
    control = {key: value for key, value in full.items() if key != "qtf_b2"}
    for name, qtf in (("qtf_indsum_b2_q2", 2), ("qtf_indsum_b2_q3", 3)):
        target = case_dir(data, name)
        copy_inputs(data, "qtf_directsum_irsp", target, inputs + ("WaterPlaneMesh.pnl",))
        write_control(os.path.join(target, "ControlFile.in"), depth=QTF_DIRECTFS_DEPTH, frequencies=QTF_BODY_FREQUENCIES,
                      headings=(0.0,), irsp=1, threads=QTF_DIRECTFS_THREADS)
        write_second_order(os.path.join(target, "SecondOrder.in"),
                           **dict(control, qtf=qtf, qtf_fs_panel=QTF_DIRECTSUM_FS_PANEL, qtf_fs_modes=QTF_DIRECTSUM_FS_MODES))



# The second-order motion (qtf_motion = 1, QTF_Motion.11d/.11s/.12d/.12s), Phase 6c: the free rounded hull of
# qtf_direct_round (radius 10, draft 10, bilge radius 3, depth 100) at a coarse mesh, 16 x (4 + 2 + 2) = 128 panels against
# its 480, at two frequencies and heading 0, to keep the run cheap. Omega = 0 (the diagonal) and 0.25 rad/s for the
# difference, and for the sum 1.40 rad/s only (the cutoff of the sum, the estimate of the lowest irregular frequency, 1.536
# rad/s, leaves out 1.65 and 1.90).
QTF_MOTION_MESH = dict(ROUND_MESH, ntheta=16, nz=4, narc=2, nr=2)
QTF_MOTION_FIXTURE_FREQUENCIES = (0.70, 0.95)
# A surge spring and damping as in drift_convergence.py, for this hull: K_11 for a natural period of 100 s and B_11 = 5 %
# of critical. omega_n = 2 pi / 100 = 0.0628319 rad/s; M = 2.95113e6 kg (Hydrostatic.in of this mesh: rho times the volume
# of the 16-gon with the rounded bilge); A_11(omega_n) = 1.82474e6 kg, that of the sharp cylinder of the same radius and
# draft (truncated_cylinder_reference.added_mass_damping, 64000 modes), taken for this hull, whose rounded bilge lowers
# it by a few percent, so the period is 100 s to within about that. K_11 = (M + A_11) omega_n^2 = 4.77587e6 x 3.94784e-3
# = 1.8854e4 N/m; B_11 = 0.05 x 2 sqrt(K_11 (M + A_11)) = 0.1 (M + A_11) omega_n = 3.0008e4 N s/m. The spring makes the
# surge column of C + K_ext regular; sway and yaw stay without restoring, so Omega = 0 stays singular and is left out
# of the motion files (rcond < 1e-12: docs/input_files.md, second-order motion)
QTF_MOTION_K11 = 1.8854e4
QTF_MOTION_B11 = 3.0008e4


def write_qtf_motion_fixtures(data):
    """Fixtures of the second-order motion (qtf_motion = 1), Phase 6c: qtf_motion_round, the hull of QTF_MOTION_MESH
    with the surge spring and damping (QTF_MOTION_K11, QTF_MOTION_B11), and qtf_motion_round_free, the same without
    them. Both qtf = 3 with qtf_direct = 1 (the options of qtf_direct_round), so that each writes the four motion files."""
    options = dict(mean_drift=1, drift_methods="far near", motion_state="free", write_terms=1, qtf_terms="body", qtf=3,
                   qtf_b2="body", qtf_edge_weights="off", qtf_direct=1, qtf_max_dw=0.3, velocity_method="source",
                   qtf_motion=1)
    for name, spring, damping in (("qtf_motion_round", {0: QTF_MOTION_K11}, {0: QTF_MOTION_B11}),
                                  ("qtf_motion_round_free", None, None)):
        target = case_dir(data, name)
        make_mesh.write_rounded_cylinder(os.path.join(target, "HullMesh.pnl"), os.path.join(target, "Hydrostatic.in"),
                                         external_restoring=spring, external_damping=damping, **QTF_MOTION_MESH)
        write_control(os.path.join(target, "ControlFile.in"), frequencies=QTF_MOTION_FIXTURE_FREQUENCIES, headings=(0.0,))
        write_second_order(os.path.join(target, "SecondOrder.in"), **options)


def write_array_fixture(data):
    """drift_le_square: the Linton & Evans array at test size (ARRAY_*), fixed, mean drift far and near, and the exact rows
    of linton_evans_reference.py in array_reference.txt (needs numpy and scipy)."""
    import linton_evans_reference as le
    target = case_dir(data, "drift_le_square")
    for b in range(1, len(ARRAY_CENTRES) + 1):
        make_mesh.write_cylinder(os.path.join(target, "HullMesh_%d.pnl" % b), os.path.join(target, "Hydrostatic_%d.in" % b),
                                 **ARRAY_MESH)
    write_control(os.path.join(target, "ControlFile.in"), depth=ARRAY_MESH["draft"], frequencies=ARRAY_FREQUENCIES,
                  headings=(ARRAY_HEADING,), body_origins=list(ARRAY_CENTRES), field_points=ARRAY_FIELD_POINTS)
    write_second_order(os.path.join(target, "SecondOrder.in"), mean_drift=1, drift_methods="far near", motion_state="fixed",
                       write_terms=0, velocity_method="differencing")
    array = le.Array([c for c in ARRAY_CENTRES], ARRAY_MESH["radius"], ARRAY_MESH["draft"])
    rows = le.reference_rows(array, ARRAY_FREQUENCIES, (ARRAY_HEADING,), ARRAY_FIELD_POINTS)
    with open(os.path.join(data, "drift_le_square", "array_reference.txt"), "w") as f:
        f.write("! Exact rows of drift_le_square, from pre_postprocessing_python/SecondOrder/linton_evans_reference.py, in the\n"
                "! conventions of the HAMS files (ExcForce.3: NREL NIMG; MeanDriftPressure.9 and MeanDriftMomentum.8: Re, per rho g A^2;\n"
                "! PressureElevation.6p: Re Im of the total elevation per unit amplitude). Moments about each body centre, M_z of\n"
                "! the array about the origin. Rows:\n"
                "! body  omega heading b X1re X1im X2re X2im X4re X4im X5re X5im Fx Fy Mx My\n"
                "! array omega heading Fx Fy Mz\n"
                "! field omega heading point eta_re eta_im\n")
        for r in rows:
            if r["kind"] == "body":
                values = [r[k] for k in ("X1_re", "X1_im", "X2_re", "X2_im", "X4_re", "X4_im", "X5_re", "X5_im", "Fx", "Fy",
                                         "Mx", "My")]
                f.write("body %.4f %.3f %d %s\n" % (r["omega"], r["heading"], r["body"], " ".join("%.15e" % v for v in values)))
            elif r["kind"] == "array":
                f.write("array %.4f %.3f %s\n" % (r["omega"], r["heading"], " ".join("%.15e" % r[k] for k in ("Fx", "Fy", "Mz"))))
            else:
                f.write("field %.4f %.3f %d %.15e %.15e\n" % (r["omega"], r["heading"], r["point"], r["eta_re"], r["eta_im"]))


if __name__ == "__main__":
    main()
