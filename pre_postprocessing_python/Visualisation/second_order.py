"""
The second-order free-surface elevation of a wave group at the field points of a HAMS-MREL run, from the elevation rows
of QTF_Field.txt (qtf_field = 1 with qtf_direct = 1) or QTF_FieldPartial.txt (qtf_field = 1), for animations.

The files hold, per frequency pair and point, transfer functions T- (rows K = 1, difference frequency) and T+ (rows
K = 2, sum frequency) in the time factor e^{+i w t}, scaled by A^2 / L (docs/output_files.md, QTF_FieldPartial.txt).
With the amplitudes a_i of wave_group.group_amplitudes (time factor e^{-i w t}, hence the conjugates):

    eta2(t) = sum_ij Re[ T-_ij conj(a_i) a_j e^{i (w_i - w_j) t} + T+_ij conj(a_i) conj(a_j) e^{i (w_i + w_j) t} ].

The value read is the partial field plus the direct part, Re + Re_dir and Im + Im_dir. It is still partial near the
bodies: the free-surface forcing of the second-order diffracted potential is not evaluated at the field points.
"""

import argparse
import sys

import numpy as np

import hams_run as hr

COLS_PARTIAL = 15          # PER1 PER2 BETA1 BETA2 K IPT TYPE Mod Pha Re Im Re_quad Im_quad Re_inc Im_inc


def _blocks(path, rows=200000):
    """Numeric rows of the file, in blocks of up to `rows` rows: (rows, columns) arrays. Comment lines (#) are
    skipped."""
    ncol = None
    with open(path, "r") as f:
        batch = []
        for line in f:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            batch.append(line)
            if len(batch) == rows:
                ncol, blk = _parse(path, batch, ncol)
                yield blk
                batch = []
        if batch:
            yield _parse(path, batch, ncol)[1]


def _parse(path, lines, ncol):
    if ncol is None:
        ncol = len(lines[0].split())
        if ncol < COLS_PARTIAL:
            raise ValueError("%s: %d columns, expected at least %d" % (path, ncol, COLS_PARTIAL))
    v = np.array(" ".join(lines).split(), dtype=float)
    if v.size != ncol * len(lines):
        raise ValueError("%s: rows of unequal length" % path)
    return ncol, v.reshape(-1, ncol)


def read_field(path, run, heading):
    """The elevation transfer functions of one heading (beta1 = beta2 = heading) at the elevation points (TYPE 2):
    {"omega" (n,), "ipt" (np,), "points" (np, 3), "tm", "tp" (n, n, np) complex, per m^2 of amplitude (divided by
    REFL), "have_m", "have_p" (n, n) bool (pairs with rows), "heading"}. Pressure rows are skipped."""
    n = len(run.omega)
    found = {}
    parts = []
    for blk in _blocks(path):
        keep = (blk[:, 6] == 2) & (np.abs(blk[:, 2] - heading) < 1e-3) & (np.abs(blk[:, 3] - heading) < 1e-3)
        blk = blk[keep]
        if not len(blk):
            continue
        for col in (0, 1):
            for p in np.unique(blk[:, col]):
                if p not in found:
                    found[p] = int(hr._freq_index(run, np.array([p]))[0])
        val = blk[:, 9] + 1j * blk[:, 10]
        if blk.shape[1] > COLS_PARTIAL + 1:
            val = val + blk[:, 15] + 1j * blk[:, 16]
        i = np.array([found[p] for p in blk[:, 0]])
        j = np.array([found[p] for p in blk[:, 1]])
        parts.append((blk[:, 4].astype(int), i, j, blk[:, 5].astype(int), val))
    if not parts:
        raise SystemExit("%s: no elevation rows for heading %g" % (path, heading))
    ipt = np.unique(np.concatenate([p[3] for p in parts]))
    col = {v: c for c, v in enumerate(ipt)}
    tm = np.zeros((n, n, len(ipt)), dtype=complex)
    tp = np.zeros_like(tm)
    have_m = np.zeros((n, n), bool)
    have_p = np.zeros((n, n), bool)
    for kk, i, j, pt, val in parts:
        c = np.array([col[v] for v in pt])
        m = kk == 1
        tm[i[m], j[m], c[m]] = val[m]
        have_m[i[m], j[m]] = True
        tp[i[~m], j[~m], c[~m]] = val[~m]
        have_p[i[~m], j[~m]] = True
    pts = np.asarray(run.field_points, dtype=float)[ipt - 1] if len(run.field_points) else np.zeros((len(ipt), 3))
    return {"omega": run.omega.copy(), "ipt": ipt, "points": pts, "tm": tm / run.refl, "tp": tp / run.refl,
            "have_m": have_m, "have_p": have_p, "heading": float(heading)}


def save(path, d):
    np.savez(path, omega=d["omega"], ipt=d["ipt"], points=d["points"], tm=d["tm"].astype(np.complex64),
             tp=d["tp"].astype(np.complex64), have_m=d["have_m"], have_p=d["have_p"], heading=d["heading"])


def load(path):
    z = np.load(path)
    d = {k: z[k] for k in z.files}
    d["heading"] = float(d["heading"])
    return d


def coefficients(tm, tp, omega, amps, tol=0.0):
    """Collapse the pairs onto their distinct frequencies Omega = w_i - w_j and w_i + w_j, for the amplitudes amps of
    convert: {"omega" (M,), "c" (M, np)}, with eta2(t) = Re sum_m c_m e^{i Omega_m t}. With tol > 0, frequencies with
    |a| below tol times the largest are left out."""
    omega = np.asarray(omega, dtype=float)
    a = np.asarray(amps, dtype=complex)
    use = np.arange(len(a)) if tol <= 0 else np.where(np.abs(a) >= tol * np.abs(a).max())[0]
    om, coef, pairs = [], [], []
    for kind, t in ((1, tm), (2, tp)):
        for i in use:
            for j in use:
                if kind == 1:
                    om.append(omega[i] - omega[j])
                    coef.append(np.conj(a[i]) * a[j])
                else:
                    om.append(omega[i] + omega[j])
                    coef.append(np.conj(a[i]) * np.conj(a[j]))
                pairs.append((t, i, j))
    key, inv = np.unique(np.round(np.array(om), 9), return_inverse=True)
    c = np.zeros((len(key), tm.shape[2]), dtype=complex)
    for p, (t, i, j) in enumerate(pairs):
        c[inv[p]] += coef[p] * t[i, j]
    return {"omega": key, "c": c}


def second_order_at(coef, t):
    """eta2 at the points at time t."""
    return np.real(np.exp(1j * coef["omega"] * t).dot(coef["c"]))


def main(argv=None):
    p = argparse.ArgumentParser(description="Reduce QTF_Field.txt (or QTF_FieldPartial.txt) to the elevation transfer "
                                            "functions of one heading, saved as .npz for array_animation.py convert.")
    p.add_argument("run_dir")
    p.add_argument("--file", help="default: <run>/Output/Wamit_format/QTF_Field.txt")
    p.add_argument("--heading", type=float, required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args(argv)
    import os
    run = hr.read_control(os.path.join(a.run_dir, "Input", "ControlFile.in"))
    path = a.file or os.path.join(a.run_dir, "Output", "Wamit_format", "QTF_Field.txt")
    d = read_field(path, run, a.heading)
    save(a.out, d)
    print("%s: %d points, %d frequencies, %d difference and %d sum pairs" % (
        a.out, len(d["ipt"]), len(d["omega"]), d["have_m"].sum(), d["have_p"].sum()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
