#!/usr/bin/env python3
"""Compare two neXtSIM restart files (field_*.bin/.dat + mesh_*.bin/.dat).

    python3 experiment/compare_restarts.py REF_DIR TEST_DIR [--name final] [--tol 0]

REF_DIR and TEST_DIR are run directories (experiment/output/NAME) or their
restart/ subdirectories.

* If both meshes have the same nodes (matched by coordinates), every element
  and nodal field is compared value by value: max |diff| and relative RMS
  difference (RMS(diff) / RMS(ref)).
* If the meshes differ (e.g. remeshing diverged), fields are compared after
  area-weighted averaging onto a common 25 km grid, plus global integrals
  (ice area, ice volume, snow volume, mean damage).

Exit status: 0 if the largest relative RMS difference <= --tol, 1 otherwise.
"""
import argparse
import os
import sys

import numpy as np

SKIP = {"Misc_int", "M_dirichlet_flags", "Time", "PreviousNumbering"}


def read_records(base):
    """Read name/type/count from BASE.dat and the matching data from BASE.bin."""
    recs = {}
    with open(base + ".dat") as fd, open(base + ".bin", "rb") as fb:
        for line in fd:
            parts = line.split()
            if not parts:
                continue
            name, typ, count = parts[0], parts[1], int(parts[2])
            dtype = {"int": "<i4", "double": "<f8", "float": "<f4"}[typ]
            nrec = np.fromfile(fb, "<i4", 1)[0]
            assert nrec == count, f"{base}: size mismatch for {name}"
            recs[name] = np.fromfile(fb, dtype, count)
    return recs


def load(path, name):
    rdir = path if os.path.basename(path.rstrip("/")) == "restart" else os.path.join(path, "restart")
    mesh = read_records(os.path.join(rdir, f"mesh_{name}"))
    fields = read_records(os.path.join(rdir, f"field_{name}"))
    x, y = mesh["Nodes_x"], mesh["Nodes_y"]
    tri = mesh["Elements"].reshape(-1, 3) - 1
    xa, ya = x[tri], y[tri]
    area = 0.5 * np.abs((xa[:, 1] - xa[:, 0]) * (ya[:, 2] - ya[:, 0])
                        - (xa[:, 2] - xa[:, 0]) * (ya[:, 1] - ya[:, 0]))
    return dict(x=x, y=y, tri=tri, area=area, cx=xa.mean(1), cy=ya.mean(1), fields=fields)


def split_fields(run):
    ne, nn = len(run["tri"]), len(run["x"])
    elt, nod = {}, {}
    for k, v in run["fields"].items():
        if k in SKIP:
            continue
        if v.size == ne:
            elt[k] = v
        elif v.size == 2 * nn:
            nod[k + "_u"], nod[k + "_v"] = v[:nn], v[nn:]
    return elt, nod


def integrals(run):
    f, a = run["fields"], run["area"]
    conc = f["M_conc"] + f.get("M_conc_young", 0)
    return {
        "ice_area [1e6 km2]": np.sum(conc * a) / 1e12,
        "ice_volume [1e3 km3]": np.sum((f["M_thick"] + f.get("M_h_young", 0)) * a) / 1e12,
        "snow_volume [1e3 km3]": np.sum((f["M_snow_thick"] + f.get("M_hs_young", 0)) * a) / 1e12,
        "mean_damage": np.sum(f["M_damage"] * conc * a) / max(np.sum(conc * a), 1e-30),
    }


def rel_rms(d, r):
    """RMS(diff) / max(RMS(ref), RMS(test)): 0 = identical, 2 = opposite."""
    rr = max(np.sqrt(np.mean(r ** 2)), np.sqrt(np.mean((r + d) ** 2)))
    return np.sqrt(np.mean(d ** 2)) / rr if rr > 0 else 0.0


def match_index(xa, ya, xb, yb):
    """Return idx such that (xb[idx], yb[idx]) == (xa, ya), or None."""
    if len(xa) != len(xb):
        return None
    oa, ob = np.lexsort((ya, xa)), np.lexsort((yb, xb))
    if not (np.array_equal(xa[oa], xb[ob]) and np.array_equal(ya[oa], yb[ob])):
        return None
    idx = np.empty_like(oa)
    idx[oa] = ob
    return idx


def compare_same_mesh(ref, tst, node_idx):
    # elements: match by sorted (mapped) vertex triplets
    tri_t_in_ref = np.sort(np.argsort(node_idx)[tst["tri"]], axis=1)
    tri_r = np.sort(ref["tri"], axis=1)
    if len(tri_r) != len(tri_t_in_ref):
        return None
    kr = np.lexsort(tri_r.T[::-1]); kt = np.lexsort(tri_t_in_ref.T[::-1])
    if not np.array_equal(tri_r[kr], tri_t_in_ref[kt]):
        return None
    elt_idx = np.empty_like(kr); elt_idx[kr] = kt
    er, nr = split_fields(ref); et, nt = split_fields(tst)
    rows = []
    for k in er:
        if k in et:
            d = et[k][elt_idx] - er[k]
            rows.append((k, np.max(np.abs(d)), rel_rms(d, er[k])))
    for k in nr:
        if k in nt:
            d = nt[k][node_idx] - nr[k]
            rows.append((k, np.max(np.abs(d)), rel_rms(d, nr[k])))
    return rows


def grid_average(run, values, edges):
    ix = np.digitize(run["cx"], edges[0]); iy = np.digitize(run["cy"], edges[1])
    shape = (len(edges[0]) + 1, len(edges[1]) + 1)
    w = np.zeros(shape); s = np.zeros(shape)
    np.add.at(w, (ix, iy), run["area"]); np.add.at(s, (ix, iy), values * run["area"])
    with np.errstate(invalid="ignore", divide="ignore"):
        return s / w


def compare_gridded(ref, tst, res=25e3):
    xmin = min(ref["x"].min(), tst["x"].min()); xmax = max(ref["x"].max(), tst["x"].max())
    ymin = min(ref["y"].min(), tst["y"].min()); ymax = max(ref["y"].max(), tst["y"].max())
    edges = (np.arange(xmin, xmax + res, res), np.arange(ymin, ymax + res, res))
    er, _ = split_fields(ref); et, _ = split_fields(tst)
    rows = []
    for k in er:
        if k not in et:
            continue
        gr, gt = grid_average(ref, er[k], edges), grid_average(tst, et[k], edges)
        ok = np.isfinite(gr) & np.isfinite(gt)
        d = gt[ok] - gr[ok]
        rows.append((k, np.max(np.abs(d)) if d.size else 0.0, rel_rms(d, gr[ok])))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("ref"); p.add_argument("test")
    p.add_argument("--name", default="final", help="restart basename (default: final)")
    p.add_argument("--tol", type=float, default=0.0, help="max allowed relative RMS difference")
    p.add_argument("--quiet", action="store_true", help="only print the summary line")
    a = p.parse_args()

    ref, tst = load(a.ref, a.name), load(a.test, a.name)
    node_idx = match_index(ref["x"], ref["y"], tst["x"], tst["y"])
    rows = compare_same_mesh(ref, tst, node_idx) if node_idx is not None else None
    mode = "same mesh, pointwise" if rows is not None else "different meshes, 25 km grid averages"
    if rows is None:
        rows = compare_gridded(ref, tst)

    ir, it = integrals(ref), integrals(tst)
    worst = max((r[2] for r in rows), default=0.0)
    nbitid = sum(1 for r in rows if r[1] == 0)

    if not a.quiet:
        print(f"ref : {a.ref}  ({len(ref['x'])} nodes, {len(ref['tri'])} elements)")
        print(f"test: {a.test}  ({len(tst['x'])} nodes, {len(tst['tri'])} elements)")
        print(f"mode: {mode}\n")
        print(f"{'integral':24s} {'ref':>14s} {'test':>14s} {'rel diff':>10s}")
        for k in ir:
            rd = (it[k] - ir[k]) / ir[k] if ir[k] else 0.0
            print(f"{k:24s} {ir[k]:14.8g} {it[k]:14.8g} {rd:10.2e}")
        print(f"\n{'field':24s} {'max|diff|':>12s} {'rel RMS':>10s}")
        for k, mx, rr in sorted(rows, key=lambda r: -r[2]):
            print(f"{k:24s} {mx:12.4e} {rr:10.2e}")
        print()
    status = "PASS" if worst <= a.tol else "FAIL"
    print(f"{status}: {mode}; {nbitid}/{len(rows)} fields bit-identical; "
          f"worst rel RMS = {worst:.2e} (tol {a.tol:g})")
    sys.exit(0 if status == "PASS" else 1)


if __name__ == "__main__":
    main()
