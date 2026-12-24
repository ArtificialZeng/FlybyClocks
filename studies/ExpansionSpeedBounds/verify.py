#!/usr/bin/env python3
import hashlib
import sys
from fractions import Fraction
from itertools import combinations, product
# ----------------------------------------------------------------------
FROZEN_DATA = """0.295 25.339 0.123 NA NA
0.510 22.438 0.075 21.863 0.425
0.706 20.025 0.085 19.455 0.330
0.934 17.529 0.093 17.641 0.193
1.321 14.078 0.076 14.176 0.221
1.484 12.894 0.079 12.817 0.516
2.330 8.603 0.062 8.632 0.101
"""
EXPECTED_BYTES = 215
EXPECTED_SHA256 = "caa986d443842741643079ce96dc72acdffe83b913a39523415d4f87f600579f"
DROP_REQ = Fraction(1, 10)
RISE_REQ = Fraction(2, 100)
HALF_ULP = Fraction(5, 10000)
# ----------------------------------------------------------------------
def check_frozen_table():
    raw = FROZEN_DATA.encode("ascii")
    nb = len(raw)
    sha = hashlib.sha256(raw).hexdigest()
    ok = (nb == EXPECTED_BYTES) and (sha == EXPECTED_SHA256)
    print("=== 1. FROZEN DATA INTEGRITY CHECK ===")
    print(f"Bytes  : {nb} (expected {EXPECTED_BYTES})")
    print(f"SHA256 : {sha}")
    print(f"Status : {'PASS' if ok else 'FAIL'}")
    if not ok:
        sys.exit(1)
    rows = []
    for ln in FROZEN_DATA.strip().split("\n"):
        p = ln.split()
        z = Fraction(p[0])
        dj = Fraction(p[1])
        sj = Fraction(p[2])
        dr = None if p[3] == "NA" else Fraction(p[3])
        sr = None if p[4] == "NA" else Fraction(p[4])
        rows.append((z, dj, sj, dr, sr))
    return rows
# ----------------------------------------------------------------------
def point_bounds(pts, e_idx, l_idx, i_idx, k, ud=Fraction(0), us=Fraction(0)):
    zE, dE, sE = pts[e_idx]
    zL, dL, sL = pts[l_idx]
    zi, di, si = pts[i_idx]
    hwE = k * (sE + us) + ud
    hwi = k * (si + us) + ud
    hwL = k * (sL + us) + ud
    dE_hi, dE_lo = dE + hwE, dE - hwE
    di_lo, di_hi = di - hwi, di + hwi
    dL_hi, dL_lo = dL + hwL, dL - hwL
    drop_nom = 1 - ((1 + zE) * dE) / ((1 + zi) * di)
    drop_min = 1 - ((1 + zE) * dE_hi) / ((1 + zi) * di_lo)
    drop_max = 1 - ((1 + zE) * dE_lo) / ((1 + zi) * di_hi)
    rise_nom = ((1 + zi) * di) / ((1 + zL) * dL) - 1
    rise_min = ((1 + zi) * di_lo) / ((1 + zL) * dL_hi) - 1
    rise_max = ((1 + zi) * di_hi) / ((1 + zL) * dL_lo) - 1
    c1 = 1 - DROP_REQ
    c2 = 1 + RISE_REQ
    kd10 = (c1 * (1 + zi) * (di - ud) - (1 + zE) * (dE + ud)) / ((1 + zE) * (sE + us) + c1 * (1 + zi) * (si + us))
    kr02 = ((1 + zi) * (di - ud) - c2 * (1 + zL) * (dL + ud)) / ((1 + zi) * (si + us) + c2 * (1 + zL) * (sL + us))
    kd0 = ((1 + zi) * (di - ud) - (1 + zE) * (dE + ud)) / ((1 + zE) * (sE + us) + (1 + zi) * (si + us))
    kr0 = ((1 + zi) * (di - ud) - (1 + zL) * (dL + ud)) / ((1 + zi) * (si + us) + (1 + zL) * (sL + us))
    km = min(kd10, kr02)
    dE_lim = dE + ud + km * (sE + us)
    di_lim = di - ud - km * (si + us)
    dL_lim = dL + ud + km * (sL + us)
    return {
        "zi": zi,
        "drop_nom": drop_nom,
        "drop_min": drop_min,
        "drop_max": drop_max,
        "rise_nom": rise_nom,
        "rise_min": rise_min,
        "rise_max": rise_max,
        "worst_2sig": (dE_hi, di_lo, dL_hi),
        "crit_kmax": (dE_lim, di_lim, dL_lim),
        "kd10": kd10,
        "kr02": kr02,
        "kmax": km,
        "kmax0": min(kd0, kr0),
        "passed": (drop_min > DROP_REQ) and (rise_min > RISE_REQ),
    }
# ----------------------------------------------------------------------
def vertex_check(pts, e_idx, l_idx, i_idx, k):
    d_lo, d_hi, r_lo, r_hi = None, None, None, None
    for signs in product((-1, 1), repeat=len(pts)):
        us = []
        for (z, d, s), sg in zip(pts, signs):
            us.append(Fraction(1, 1) / ((1 + z) * (d + sg * k * s)))
        dv = 1 - us[i_idx] / us[e_idx]
        rv = us[l_idx] / us[i_idx] - 1
        d_lo = dv if d_lo is None or dv < d_lo else d_lo
        d_hi = dv if d_hi is None or dv > d_hi else d_hi
        r_lo = rv if r_lo is None or rv < r_lo else r_lo
        r_hi = rv if r_hi is None or rv > r_hi else r_hi
    return d_lo, d_hi, r_lo, r_hi
# ----------------------------------------------------------------------
def audit_table(title, pts, k=Fraction(2)):
    print(f"\n=== {title} ===")
    l_idx, e_idx = 0, len(pts) - 1
    print(f"Endpoints: z_L={float(pts[l_idx][0]):.3f}, z_E={float(pts[e_idx][0]):.3f}, box=+-{float(k):.1f} sigma")
    for z, d, s in pts:
        un = Fraction(1, 1) / ((1 + z) * d)
        ulo = Fraction(1, 1) / ((1 + z) * (d + k * s))
        uhi = Fraction(1, 1) / ((1 + z) * (d - k * s))
        print(f"  z={float(z):.3f}: DH/rd={float(d):.3f}+-{float(s):.3f} | u_nom={float(un):.9f} | u_box=({float(ulo):.9f}, {float(uhi):.9f})")
    passed_list = []
    for idx in range(1, len(pts) - 1):
        r = point_bounds(pts, e_idx, l_idx, idx, k)
        vc = vertex_check(pts, e_idx, l_idx, idx, k)
        if (r["drop_min"], r["drop_max"], r["rise_min"], r["rise_max"]) != vc:
            sys.exit(2)
        if r["passed"]:
            passed_list.append(f"{float(r['zi']):.3f}")
        wE, wi, wL = r["worst_2sig"]
        cE, ci, cL = r["crit_kmax"]
        tag = "PASS" if r["passed"] else "FAIL"
        print(f"  Interior z_i={float(r['zi']):.3f} -> {tag} (2^{len(pts)} vertex check=EXACT)")
        print(f"    Drop 1-u_i/u_E : nom={float(r['drop_nom'])*100:.6f}%, tight_bounds=({float(r['drop_min'])*100:.6f}%, {float(r['drop_max'])*100:.6f}%)")
        print(f"    Rise u_L/u_i-1 : nom={float(r['rise_nom'])*100:.6f}%, tight_bounds=({float(r['rise_min'])*100:.6f}%, {float(r['rise_max'])*100:.6f}%)")
        print(f"    Endpoint worst : (d_E, d_i, d_L)=({float(wE):.3f}, {float(wi):.3f}, {float(wL):.3f})")
        print(f"    k_max(>10,>2)  : min({float(r['kd10']):.6f}, {float(r['kr02']):.6f}) = {float(r['kmax']):.6f} (exact {r['kmax']}) | k_max(>0,>0)={float(r['kmax0']):.6f}")
        print(f"    Critical @k_max: (d_E, d_i, d_L)=({float(cE):.6f}, {float(ci):.6f}, {float(cL):.6f})")
    joined = ", ".join(passed_list) if passed_list else "NONE"
    print(f"  Passing fixed interior points: {joined}")
# ----------------------------------------------------------------------
def audit_ulp(title, pts):
    print(f"\n=== HALF-ULP (+-0.0005) STRESS TEST: {title} ===")
    l_idx, e_idx = 0, len(pts) - 1
    modes = (
        ("Pure_ULP_D(k=0,ud=0.0005,us=0)", Fraction(0), HALF_ULP, Fraction(0)),
        ("Stacked_2sig_ULP_D(k=2,ud=0.0005,us=0)", Fraction(2), HALF_ULP, Fraction(0)),
        ("Stacked_2sig_ULP_D_sig_adv(k=2,ud=0.0005,us=0.0005)", Fraction(2), HALF_ULP, HALF_ULP),
        ("Stacked_2sig_ULP_D_sig_fav(k=2,ud=-0.0005,us=-0.0005)", Fraction(2), -HALF_ULP, -HALF_ULP),
    )
    for mname, k, ud, us in modes:
        ok_pts = []
        rows_txt = []
        for idx in range(1, len(pts) - 1):
            r = point_bounds(pts, e_idx, l_idx, idx, k, ud, us)
            if r["passed"]:
                ok_pts.append(f"{float(r['zi']):.3f}")
            rows_txt.append(f"z={float(r['zi']):.3f}:drop_min={float(r['drop_min'])*100:.6f}%,rise_min={float(r['rise_min'])*100:.6f}%,k_max={float(r['kmax']):.6f}")
        joined = ", ".join(ok_pts) if ok_pts else "NONE"
        print(f"  {mname} -> PASS: {joined}")
        for rt in rows_txt:
            print(f"    {rt}")
# ----------------------------------------------------------------------
def audit_swaps(title, pts, k=Fraction(2), ud=Fraction(0)):
    print(f"\n=== MINIMUM-SPEED SWAP AUDIT: {title} (k={float(k):.1f}, ud={float(ud):.4f}) ===")
    ub = []
    for z, d, s in pts:
        hw = k * s + ud
        ulo = Fraction(1, 1) / ((1 + z) * (d + hw))
        un = Fraction(1, 1) / ((1 + z) * d)
        uhi = Fraction(1, 1) / ((1 + z) * (d - hw))
        ub.append((z, ulo, un, uhi))
    ns = sorted(ub, key=lambda x: x[2])
    print("  Nominal u order (min to max):", ", ".join(f"{float(x[0]):.3f}" for x in ns))
    winners = []
    for idx, (zj, dj, sj) in enumerate(pts):
        k_req = Fraction(0)
        b_lbl = "none"
        for m, (zm, dm, sm) in enumerate(pts):
            if m == idx:
                continue
            km = ((1 + zm) * dm - (1 + zj) * dj) / ((1 + zj) * sj + (1 + zm) * sm)
            if km > k_req:
                k_req = km
                b_lbl = f"{float(zm):.3f}"
        other_ceil = min(ub[m][3] for m in range(len(ub)) if m != idx)
        can_win = ub[idx][1] < other_ceil
        if can_win:
            winners.append(f"{float(zj):.3f}")
        print(f"  z={float(zj):.3f}: can_be_global_min={can_win} | threshold k > {float(k_req):.6f} (vs z={b_lbl})")
    print("  Global-minimum-capable points:", ", ".join(winners))
    pairs = []
    for (ia, (za, ualo, _, uahi)), (ib, (zb, ublo, _, ubhi)) in combinations(enumerate(ub), 2):
        za_p, da_p, sa_p = pts[ia]
        zb_p, db_p, sb_p = pts[ib]
        kp = abs((1 + za_p) * da_p - (1 + zb_p) * db_p) / ((1 + za_p) * sa_p + (1 + zb_p) * sb_p)
        rem = [ub[m][3] for m in range(len(ub)) if m not in (ia, ib)]
        flr = min(rem) if rem else None
        aw = ualo < (ubhi if flr is None else min(ubhi, flr))
        bw = ublo < (uahi if flr is None else min(uahi, flr))
        if aw and bw:
            pairs.append(f"({float(za):.3f}, {float(zb):.3f}; k_eq={float(kp):.6f})")
    print("  Pairs swapping #1 minimum rank:", ", ".join(pairs) if pairs else "NONE")
# ----------------------------------------------------------------------
def audit_calibration_drift(joint_7):
    print("\n=== 5. CALIBRATION DRIFT SENSITIVITY AT z_i=0.706 (JOINT 7-PT) ===")
    r = point_bounds(joint_7, 6, 0, 2, Fraction(2))
    r_min = 1 + r["rise_min"]
    r_nom = 1 + r["rise_nom"]
    d_max = 1 - r["drop_min"]
    tol_late_2s = r_min / Fraction(102, 100) - 1
    tol_late_0s = r_nom / Fraction(102, 100) - 1
    tol_early_2s = Fraction(9, 10) / d_max - 1
    print(f"  Max late-vs-trough relative calibration drift @+-2sig : {float(tol_late_2s)*100:.6f}%")
    print(f"  Max late-vs-trough relative calibration drift @nominal: {float(tol_late_0s)*100:.6f}%")
    print(f"  Max early-vs-trough relative calibration drift @+-2sig: {float(tol_early_2s)*100:.6f}%")
# ----------------------------------------------------------------------
def main():
    rows = check_frozen_table()
    j7 = [(r[0], r[1], r[2]) for r in rows]
    r6 = [(r[0], r[3], r[4]) for r in rows if r[3] is not None]
    j6 = [(r[0], r[1], r[2]) for r in rows if r[0] != Fraction("0.295")]
    audit_table("2. JOINT 7-POINT TABLE (DR2alpha+Unite, L=0.295, E=2.330)", j7)
    audit_ulp("JOINT 7-POINT TABLE", j7)
    audit_swaps("JOINT 7-PT ALL POINTS", j7, Fraction(2))
    audit_swaps("JOINT 7-PT 1-SIGMA REF", j7, Fraction(1))
    audit_swaps("JOINT 7-PT PURE HALF-ULP", j7, Fraction(0), HALF_ULP)
    audit_table("3. RAW DESI DR2 6-POINT CONTROL (NO SN, L=0.510, E=2.330)", r6)
    audit_ulp("RAW DESI DR2 6-POINT CONTROL", r6)
    audit_swaps("RAW 6-PT ALL POINTS", r6, Fraction(2))
    audit_swaps("RAW 6-PT 1-SIGMA REF", r6, Fraction(1))
    audit_table("4. TRUNCATED JOINT 6-POINT CONTROL (DROP 0.295, L=0.510, E=2.330)", j6)
    audit_ulp("TRUNCATED JOINT 6-POINT CONTROL", j6)
    audit_swaps("TRUNCATED JOINT 6-PT ALL POINTS", j6, Fraction(2))
    audit_swaps("TRUNCATED JOINT 6-PT 4 INTERIOR POINTS", j6[1:5], Fraction(2))
    audit_calibration_drift(j7)
# ----------------------------------------------------------------------
if __name__ == "__main__":
    main()
