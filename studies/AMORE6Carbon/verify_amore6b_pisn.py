#!/usr/bin/env python3
"""AMORE6-B PISN C/O and Si/O nucleosynthetic yield mixture audit.

Reads only pisn.dat from the same directory using the Python 3 standard library.
Verifies file integrity, computes per-model atomic nuclear yields and ratios,
evaluates subset and +-0.5 ULP printing-precision bounds, derives separate
external-carbon and differential-retention thresholds plus conditional C IV / ICF
flip factors, constructs the 2D linear (C/O, Si/O) convex hull with half-plane
verification, and evaluates the log10(C/O) = -0.80 cross-section witnesses.
"""

from decimal import Decimal
import hashlib
import math
import os
import random

EXPECTED_BYTES = 2911
EXPECTED_SHA256 = (
    "a0a93bd1779847ac9864b1d5ed46aaacea81551deaa1e410e04d1d2c8c61df65"
)


def half_ulp_from_token(token):
    dec = Decimal(token)
    ulp = Decimal(10) ** dec.as_tuple().exponent
    return float(ulp / Decimal(2))


def parse_header_isotopes(iso_cols):
    parsed = []
    for col in iso_cols:
        digits = "".join(ch for ch in col if ch.isdigit())
        elem = "".join(ch for ch in col if ch.isalpha())
        if not digits or elem not in ("C", "O", "Si"):
            raise ValueError(f"Invalid isotope header token: {col}")
        parsed.append((elem, int(digits)))
    return parsed


def load_pisn_table(filepath):
    with open(filepath, "rb") as fobj:
        raw_bytes = fobj.read()
    byte_len = len(raw_bytes)
    sha_hex = hashlib.sha256(raw_bytes).hexdigest()
    if byte_len != EXPECTED_BYTES or sha_hex != EXPECTED_SHA256:
        raise ValueError(
            f"pisn.dat integrity mismatch: bytes={byte_len}, sha256={sha_hex}"
        )
    lines = raw_bytes.decode("utf-8").splitlines()
    header = lines[0].split()
    iso_specs = parse_header_isotopes(header[2:])
    models = []
    for idx, line in enumerate(lines[1:], 1):
        parts = line.split()
        grid = parts[0]
        mass = int(parts[1])
        tokens = parts[2:]
        vals = [float(tok) for tok in tokens]
        hulps = [half_ulp_from_token(tok) for tok in tokens]
        nom = {"C": 0.0, "O": 0.0, "Si": 0.0}
        hi = {"C": 0.0, "O": 0.0, "Si": 0.0}
        lo = {"C": 0.0, "O": 0.0, "Si": 0.0}
        for (elem, anum), val, hulp in zip(iso_specs, vals, hulps):
            nom[elem] += val / anum
            hi[elem] += (val + hulp) / anum
            lo[elem] += max(0.0, val - hulp) / anum
        mzams = (24.0 / 13.0) * mass + 20.0 if grid == "HW" else float(mass)
        co = nom["C"] / nom["O"]
        sio = nom["Si"] / nom["O"]
        co_hi = hi["C"] / lo["O"]
        co_lo = lo["C"] / hi["O"]
        models.append(
            {
                "idx": idx,
                "label": f"{grid}_{mass}",
                "grid": grid,
                "mass": mass,
                "mzams": mzams,
                "c": nom["C"],
                "o": nom["O"],
                "si": nom["Si"],
                "co": co,
                "log_co": math.log10(co),
                "sio": sio,
                "log_sio": math.log10(sio),
                "co_lo": co_lo,
                "co_hi": co_hi,
                "log_co_lo": math.log10(co_lo),
                "log_co_hi": math.log10(co_hi),
            }
        )
    if len(models) != 36:
        raise ValueError(f"Expected 36 models, got {len(models)}")
    return byte_len, sha_hex, iso_specs, models


def cross_2d(origin, pt_a, pt_b):
    return (
        (pt_a[0] - origin[0]) * (pt_b[1] - origin[1])
        - (pt_a[1] - origin[1]) * (pt_b[0] - origin[0])
    )


def convex_hull_ccw(models_subset):
    pts = sorted(
        [(m["co"], m["sio"], m["idx"], m["label"], m) for m in models_subset],
        key=lambda item: (item[0], item[1]),
    )
    lower = []
    for pt in pts:
        while len(lower) >= 2 and cross_2d(lower[-2], lower[-1], pt) <= 0.0:
            lower.pop()
        lower.append(pt)
    upper = []
    for pt in reversed(pts):
        while len(upper) >= 2 and cross_2d(upper[-2], upper[-1], pt) <= 0.0:
            upper.pop()
        upper.append(pt)
    return lower[:-1] + upper[:-1]


def slice_hull_at_co(hull, target_co):
    hits = []
    nh = len(hull)
    for k in range(nh):
        va = hull[k]
        vb = hull[(k + 1) % nh]
        if (va[0] - target_co) * (vb[0] - target_co) <= 0.0 and va[0] != vb[0]:
            frac = (target_co - va[0]) / (vb[0] - va[0])
            sio_val = va[1] + frac * (vb[1] - va[1])
            alpha_a = 1.0 - frac
            alpha_b = frac
            ma = va[4]
            mb = vb[4]
            wa_raw = alpha_a / ma["o"]
            wb_raw = alpha_b / mb["o"]
            w_tot = wa_raw + wb_raw
            wa = wa_raw / w_tot
            wb = wb_raw / w_tot
            c_chk = wa * ma["c"] + wb * mb["c"]
            o_chk = wa * ma["o"] + wb * mb["o"]
            si_chk = wa * ma["si"] + wb * mb["si"]
            hits.append(
                {
                    "sio": sio_val,
                    "log_sio": math.log10(sio_val),
                    "a_label": va[3],
                    "b_label": vb[3],
                    "alpha_a": alpha_a,
                    "alpha_b": alpha_b,
                    "w_a": wa,
                    "w_b": wb,
                    "co_chk": c_chk / o_chk,
                    "sio_chk": si_chk / o_chk,
                }
            )
    hits.sort(key=lambda item: item["sio"])
    return hits


def run_audit():
    here = os.path.dirname(os.path.abspath(__file__))
    dat_path = os.path.join(here, "pisn.dat")
    byte_len, sha_hex, iso_specs, models = load_pisn_table(dat_path)

    print("=== 1. INPUT INTEGRITY & HEADER VERIFICATION ===")
    print(f"File: pisn.dat | Bytes: {byte_len} | Models: {len(models)}")
    print(f"SHA256: {sha_hex}")
    print(f"Header isotope divisors: {iso_specs}")

    print()
    print("=== 2. PER-MODEL ATOMIC NUCLEAR YIELDS & RATIOS ===")
    hdr = (
        f"{'ID':>2} {'Model':<8} {'MZAMS~':>7} {'N_C':>10} {'N_O':>10} "
        f"{'N_Si':>10} {'C/O':>11} {'log10(C/O)':>11} {'Si/O':>11} "
        f"{'log10(Si/O)':>11} {'ULP_log_lo':>11} {'ULP_log_hi':>11}"
    )
    print(hdr)
    for m in models:
        print(
            f"{m['idx']:2d} {m['label']:<8} {m['mzams']:7.2f} "
            f"{m['c']:10.6f} {m['o']:10.6f} {m['si']:10.6f} "
            f"{m['co']:11.8f} {m['log_co']:11.6f} "
            f"{m['sio']:11.8f} {m['log_sio']:11.6f} "
            f"{m['log_co_lo']:11.6f} {m['log_co_hi']:11.6f}"
        )

    best_all = max(models, key=lambda x: x["co"])
    best_ulp = max(models, key=lambda x: x["co_hi"])
    best_ws = max([m for m in models if m["grid"] != "HW"], key=lambda x: x["co"])
    print()
    print("=== 3. PRIMARY HYPOTHESIS VERDICT & STRONGEST COUNTEREXAMPLES ===")
    print(
        f"Global max C/O (36 models): {best_all['label']} (100% weight) | "
        f"linear C/O = {best_all['co']:.10f} | "
        f"log10(C/O) = {best_all['log_co']:.8f}"
    )
    print(
        f"Worst-case +0.5 ULP max C/O: {best_ulp['label']} | "
        f"linear C/O = {best_ulp['co_hi']:.10f} | "
        f"log10(C/O) = {best_ulp['log_co_hi']:.8f}"
    )
    print(
        f"Whole-star max C/O (22 models): {best_ws['label']} (100% weight) | "
        f"linear C/O = {best_ws['co']:.10f} | "
        f"log10(C/O) = {best_ws['log_co']:.8f}"
    )
    strictly_below = best_all["log_co"] < -0.55 and best_ulp["log_co_hi"] < -0.55
    margin_nom = -0.55 - best_all["log_co"]
    margin_ulp = -0.55 - best_ulp["log_co_hi"]
    print(
        f"Strictly below -0.55? {strictly_below} | "
        f"Nominal margin = {margin_nom:.6f} dex | "
        f"+0.5 ULP margin = {margin_ulp:.6f} dex"
    )

    subsets = [
        ("ALL_36 (Merged 36 models)", lambda m: True),
        ("Set: HW (He-core 65-130, n=14)", lambda m: m["grid"] == "HW"),
        ("Set: UN (Whole-star 150-270, n=4)", lambda m: m["grid"] == "UN"),
        ("Set: TKMR (Mag. rot. 160-260, n=6)", lambda m: m["grid"] == "TKMR"),
        ("Set: TKNR (Non-rot. 180-280, n=6)", lambda m: m["grid"] == "TKNR"),
        ("Set: TKNM (Non-mag. rot. 160-260, n=6)", lambda m: m["grid"] == "TKNM"),
        ("Team: TK_ALL (All Takahashi, n=18)", lambda m: m["grid"][:2] == "TK"),
        ("Drop HW (Whole-star only, n=22)", lambda m: m["grid"] != "HW"),
        ("Drop UN (n=32)", lambda m: m["grid"] != "UN"),
        ("Drop TKMR (n=30)", lambda m: m["grid"] != "TKMR"),
        ("Drop TKNR (n=30)", lambda m: m["grid"] != "TKNR"),
        ("Drop TKNM (n=30)", lambda m: m["grid"] != "TKNM"),
        ("Drop TK_ALL (HW + UN, n=18)", lambda m: m["grid"][:2] != "TK"),
        (
            "Whole-star 140-260 Msun (n=20)",
            lambda m: m["grid"] != "HW" and 140 <= m["mass"] <= 260,
        ),
        (
            "HW Eq.(1) 140-260 Msun (n=14)",
            lambda m: m["grid"] == "HW" and 140.0 - 1e-9 <= m["mzams"] <= 260.0 + 1e-9,
        ),
        (
            "Combined 140-260 Msun (HW Eq.1+WS, n=34)",
            lambda m: 140.0 - 1e-9 <= m["mzams"] <= 260.0 + 1e-9,
        ),
        (
            "Strict open (140,260) Msun (n=29)",
            lambda m: 140.0 + 1e-9 < m["mzams"] < 260.0 - 1e-9,
        ),
        (
            "Rot: Non-rotating all (HW+UN+TKNR, n=24)",
            lambda m: m["grid"] in ("HW", "UN", "TKNR"),
        ),
        (
            "Rot: Non-rotating whole-star (UN+TKNR, n=10)",
            lambda m: m["grid"] in ("UN", "TKNR"),
        ),
        (
            "Rot: All rotating (TKNM+TKMR, n=12)",
            lambda m: m["grid"] in ("TKNM", "TKMR"),
        ),
        (
            "Drop max column (no HW_65, n=35)",
            lambda m: m["label"] != "HW_65",
        ),
        (
            "Drop top-2 columns (no HW_65/UN_150, n=34)",
            lambda m: m["label"] not in ("HW_65", "UN_150"),
        ),
        (
            "Whole-star drop max (no HW/UN_150, n=21)",
            lambda m: m["grid"] != "HW" and m["label"] != "UN_150",
        ),
    ]
    print()
    print("=== 4. SUBSET & +-0.5 ULP PERTURBATION EXTREMES ===")
    for sname, spred in subsets:
        sub = [m for m in models if spred(m)]
        smin = min(sub, key=lambda x: x["co"])
        smax = max(sub, key=lambda x: x["co"])
        slo = min(sub, key=lambda x: x["co_lo"])
        shi = max(sub, key=lambda x: x["co_hi"])
        print(
            f"{sname:<44} | min={smin['co']:.8f} ({smin['log_co']:.6f}, {smin['label']:<8}) "
            f"| max={smax['co']:.8f} ({smax['log_co']:.6f}, {smax['label']:<8}) "
            f"| ULP_log=[{slo['log_co_lo']:.6f}, {shi['log_co_hi']:.6f}]"
        )

    print()
    print("=== 5. SEPARATE REMEDIATION & OBSERVATIONAL FLIP THRESHOLDS ===")
    targets = [
        ("Alt. metal-poor plateau", -0.80),
        ("Conservative lower bound", -0.55),
        ("Direct Te/PyNeb center", -0.30),
        ("Preferred SED/photoion. fit", 0.20),
        ("Summary range upper bound", 0.40),
    ]
    rmax_36 = best_all["co"]
    rmax_ulp = best_ulp["co_hi"]
    rmax_ws = best_ws["co"]
    for tname, lval in targets:
        rtarg = 10.0 ** lval
        f_ext_36 = max(0.0, 1.0 - rmax_36 / rtarg)
        f_ext_ulp = max(0.0, 1.0 - rmax_ulp / rtarg)
        k_ret_36 = max(1.0, rtarg / rmax_36)
        icf_scale_36 = min(1.0, rmax_36 / rtarg)
        dlog_36 = min(0.0, best_all["log_co"] - lval)
        f_ext_ws = max(0.0, 1.0 - rmax_ws / rtarg)
        k_ret_ws = max(1.0, rtarg / rmax_ws)
        print(
            f"{tname:<27} log10={lval:+5.2f} (C/O={rtarg:.8f}) | "
            f"36-mod: f_C_ext>={f_ext_36:.6f} (+0.5ULP:{f_ext_ulp:.6f}), "
            f"k_ret>={k_ret_36:.6f}, "
            f"ICF_or_CIV_scale<={icf_scale_36:.6f} ({dlog_36:+.6f} dex) | "
            f"WS-22: f_C_ext>={f_ext_ws:.6f}, k_ret>={k_ret_ws:.6f}"
        )

    print()
    print("=== 6. 2D LINEAR (C/O, Si/O) CONVEX HULL & HALF-PLANE CHECK ===")
    hull_36 = convex_hull_ccw(models)
    print(f"36-model hull vertices (CCW, count={len(hull_36)}):")
    for idx_h, v in enumerate(hull_36, 1):
        print(
            f"  V{idx_h}: ID={v[2]:2d} {v[3]:<8} | "
            f"C/O={v[0]:.10f} (log10={math.log10(v[0]):.6f}) | "
            f"Si/O={v[1]:.10f} (log10={math.log10(v[1]):.6f})"
        )
    print("CCW edge half-plane inequalities A*(C/O) + B*(Si/O) + C >= 0:")
    min_slack = float("inf")
    nh = len(hull_36)
    for k in range(nh):
        va = hull_36[k]
        vb = hull_36[(k + 1) % nh]
        a_coef = -(vb[1] - va[1])
        b_coef = vb[0] - va[0]
        c_coef = -(a_coef * va[0] + b_coef * va[1])
        edge_min = min(
            a_coef * m["co"] + b_coef * m["sio"] + c_coef for m in models
        )
        if edge_min < min_slack:
            min_slack = edge_min
        print(
            f"  E{k+1} ({va[3]}->{vb[3]}): "
            f"A={a_coef:+.10f}, B={b_coef:+.10f}, C={c_coef:+.10f} | "
            f"min_slack={edge_min:+.3e}"
        )

    print()
    print("=== 7. CROSS-SECTION AT log10(C/O) = -0.80 ===")
    target_80 = 10.0 ** (-0.80)
    hits_36 = slice_hull_at_co(hull_36, target_80)
    print(
        f"36-model feasible Si/O at C/O={target_80:.10f}: "
        f"[{hits_36[0]['sio']:.10f}, {hits_36[-1]['sio']:.10f}] "
        f"(log10: [{hits_36[0]['log_sio']:.6f}, {hits_36[-1]['log_sio']:.6f}])"
    )
    for tag, h in [("36-mod MIN Si/O", hits_36[0]), ("36-mod MAX Si/O", hits_36[-1])]:
        print(
            f"  {tag}: {h['a_label']} + {h['b_label']} | "
            f"O-shares=({h['alpha_a']:.8f}, {h['alpha_b']:.8f}) | "
            f"model-weights=({h['w_a']:.8f}, {h['w_b']:.8f}) | "
            f"check C/O={h['co_chk']:.10f}, Si/O={h['sio_chk']:.10f}"
        )
    hull_ws = convex_hull_ccw([m for m in models if m["grid"] != "HW"])
    hits_ws = slice_hull_at_co(hull_ws, target_80)
    print(
        f"22-whole-star feasible Si/O at C/O={target_80:.10f}: "
        f"[{hits_ws[0]['sio']:.10f}, {hits_ws[-1]['sio']:.10f}] "
        f"(log10: [{hits_ws[0]['log_sio']:.6f}, {hits_ws[-1]['log_sio']:.6f}])"
    )
    for tag, h in [("WS-22 MIN Si/O", hits_ws[0]), ("WS-22 MAX Si/O", hits_ws[-1])]:
        print(
            f"  {tag}: {h['a_label']} + {h['b_label']} | "
            f"O-shares=({h['alpha_a']:.8f}, {h['alpha_b']:.8f}) | "
            f"model-weights=({h['w_a']:.8f}, {h['w_b']:.8f}) | "
            f"check C/O={h['co_chk']:.10f}, Si/O={h['sio_chk']:.10f}"
        )

    print()
    print("=== 8. AUTOMATED SELF-CHECKS ===")
    rng = random.Random(20261225)
    max_rand_co = 0.0
    for _ in range(20000):
        weights = [rng.expovariate(1.0) if rng.random() < 0.25 else 0.0 for _ in models]
        if sum(weights) == 0.0:
            weights[rng.randrange(len(models))] = 1.0
        c_sum = sum(w * m["c"] for w, m in zip(weights, models))
        o_sum = sum(w * m["o"] for w, m in zip(weights, models))
        si_sum = sum(w * m["si"] for w, m in zip(weights, models))
        co_mix = c_sum / o_sum
        sio_mix = si_sum / o_sum
        if co_mix > max_rand_co:
            max_rand_co = co_mix
        if co_mix > rmax_36 + 1e-15:
            raise AssertionError("Random mixture exceeded vertex max C/O")
        for k in range(nh):
            va = hull_36[k]
            vb = hull_36[(k + 1) % nh]
            if cross_2d(va, vb, (co_mix, sio_mix)) < -1e-14:
                raise AssertionError("Random mixture fell outside 2D convex hull")
    print(
        f"20,000 random non-negative linear mixtures checked: "
        f"max sampled C/O = {max_rand_co:.10f} <= {rmax_36:.10f} | "
        f"min hull slack = {min_slack:+.3e} | ALL CHECKS PASSED"
    )


if __name__ == "__main__":
    run_audit()
