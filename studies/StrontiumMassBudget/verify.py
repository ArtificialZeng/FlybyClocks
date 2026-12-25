#!/usr/bin/env python3
"""
SR04 Standalone Verification Suite:
Per-gram Strontium Solid-Mass Budget for Pacific Seafloor Spherules S10 and IS17M-15
Against 44 Allende Fine-Grained CAI Step-Leaching Fractions (Charlier et al. 2021).
Dependencies: Python >= 3.10, numpy, scipy
Input: SR04.txt in the same working directory (5558 bytes).
"""

import hashlib
import math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, linprog, minimize

EXPECTED_BYTES = 5558
EXPECTED_SHA256 = "018ab789fe60c72c513e12ea7a8b6005cdfd02fe5b0022f4a2a5edfccbbce15f"

# Nuclidic atomic masses (AME2020 / IUPAC) and internal normalization constants
M86 = 85.9092607
M88 = 87.9056123
M87 = 86.9088775
M84 = 83.9134191
NORM_86_88 = 0.1194
STD_84_86 = 0.056487

A0 = M86 + (M88 / NORM_86_88) + (M84 * STD_84_86)
ALPHA84 = (M84 * STD_84_86) / 1.0e6

BG_MU_LO = -300.0
BG_MU_HI = 300.0
BG_R_LO = 0.6990
BG_R_HI = 0.7300
PURE_SR_PPM = 1.0e6


def molar_mass_per_86sr(mu84, r87):
    return A0 + (M87 * r87) + (ALPHA84 * mu84)


def load_sr04(filepath):
    raw_bytes = Path(filepath).read_bytes()
    n_bytes = len(raw_bytes)
    digest = hashlib.sha256(raw_bytes).hexdigest()
    if n_bytes != EXPECTED_BYTES or digest != EXPECTED_SHA256:
        raise ValueError(
            f"SR04.txt integrity mismatch: bytes={n_bytes}, sha256={digest}"
        )
    lines = [ln.strip() for ln in raw_bytes.decode("utf-8").splitlines() if ln.strip()]

    targets = []
    for ln in lines[1:3]:
        parts = ln.split()
        targets.append(
            {
                "id": parts[0],
                "Sr_ppm": float(parts[1]),
                "mu84": float(parts[2]),
                "mu84err": float(parts[3]),
                "R87": float(parts[4]),
                "R87err": float(parts[5]),
            }
        )

    cols = lines[3].split()[2:]
    leaches = []
    for ln in lines[4:]:
        parts = ln.split()
        row = {"id": parts[0], "lab": parts[1]}
        for col_name, val_str in zip(cols, parts[2:]):
            row[col_name] = float(val_str)
        leaches.append(row)

    return n_bytes, digest, targets, leaches


def select_components(leaches, use_bremen_l3=False):
    excluded = {"L3_Jean", "L3_Logan"} if use_bremen_l3 else {"L3_Jean6", "L3_Logan6"}
    return [row for row in leaches if row["id"] not in excluded]


def solve_mass_lp(
    components,
    s_target,
    mu_bounds=None,
    r_bounds=None,
    bg_mode="realistic",
    conc_mult=1.0,
):
    """
    Exact bijective 4-corner linear program minimizing solid mass (g per g spherule).
    Decision variable n_k >= 0 is 86Sr moles (umol) at corner k of component j's box.
    """
    corners = []
    for idx, row in enumerate(components):
        c_eff = min(PURE_SR_PPM, row["Sr_ppm"] * conc_mult)
        c_inv = 1.0 / c_eff
        mu_ends = (row["mu84"] - row["mu84err"], row["mu84"] + row["mu84err"])
        r_ends = (row["R87"] - row["R87err"], row["R87"] + row["R87err"])
        for me in mu_ends:
            for re in r_ends:
                d_val = molar_mass_per_86sr(me, re)
                corners.append(
                    {
                        "comp_idx": idx,
                        "id": row["id"],
                        "c_eff": c_eff,
                        "c_inv": c_inv,
                        "mu": me,
                        "R": re,
                        "D": d_val,
                        "cost": c_inv * d_val,
                    }
                )

    if bg_mode in ("realistic", "free"):
        c_inv_bg = (1.0 / PURE_SR_PPM) if bg_mode == "realistic" else 0.0
        c_eff_bg = PURE_SR_PPM if bg_mode == "realistic" else math.inf
        for me in (BG_MU_LO, BG_MU_HI):
            for re in (BG_R_LO, BG_R_HI):
                d_val = molar_mass_per_86sr(me, re)
                corners.append(
                    {
                        "comp_idx": len(components),
                        "id": "BG",
                        "c_eff": c_eff_bg,
                        "c_inv": c_inv_bg,
                        "mu": me,
                        "R": re,
                        "D": d_val,
                        "cost": c_inv_bg * d_val,
                    }
                )

    c_vec = np.array([cr["cost"] for cr in corners], dtype=float)
    d_vec = np.array([cr["D"] for cr in corners], dtype=float)
    mu_vec = np.array([cr["mu"] for cr in corners], dtype=float)
    r_vec = np.array([cr["R"] for cr in corners], dtype=float)

    a_ub_rows = []
    if mu_bounds is not None:
        a_ub_rows.append(-(mu_vec - mu_bounds[0]))
        a_ub_rows.append(-(mu_bounds[1] - mu_vec))
    if r_bounds is not None:
        a_ub_rows.append(-(r_vec - r_bounds[0]))
        a_ub_rows.append(-(r_bounds[1] - r_vec))

    a_ub = np.vstack(a_ub_rows) if a_ub_rows else None
    b_ub = np.zeros(len(a_ub_rows), dtype=float) if a_ub_rows else None
    a_eq = d_vec.reshape(1, -1)
    b_eq = np.array([s_target], dtype=float)

    res = linprog(
        c_vec,
        A_ub=a_ub,
        b_ub=b_ub,
        A_eq=a_eq,
        b_eq=b_eq,
        bounds=(0.0, None),
        method="highs",
    )
    return res, corners


def consolidate_recipe(res, corners):
    """Collapse corner weights of the same component into a single interior/boundary point."""
    grouped = {}
    for cr, nk in zip(corners, res.x):
        if nk > 1.0e-13:
            cid = cr["id"]
            if cid not in grouped:
                grouped[cid] = {
                    "id": cid,
                    "c_eff": cr["c_eff"],
                    "c_inv": cr["c_inv"],
                    "n86": 0.0,
                    "q_mu": 0.0,
                    "p_R": 0.0,
                    "Sr_ug": 0.0,
                    "solid_g": 0.0,
                }
            g = grouped[cid]
            g["n86"] += nk
            g["q_mu"] += nk * cr["mu"]
            g["p_R"] += nk * cr["R"]
            g["Sr_ug"] += nk * cr["D"]
            g["solid_g"] += nk * cr["cost"]

    recipe = []
    for cid, g in grouped.items():
        mu_eff = g["q_mu"] / g["n86"]
        r_eff = g["p_R"] / g["n86"]
        d_check = molar_mass_per_86sr(mu_eff, r_eff)
        sr_check = g["n86"] * d_check
        recipe.append(
            {
                "id": cid,
                "c_eff": g["c_eff"],
                "solid_g": g["solid_g"],
                "Sr_ug": g["Sr_ug"],
                "Sr_check_diff": abs(g["Sr_ug"] - sr_check),
                "n86_umol": g["n86"],
                "mu_chosen": mu_eff,
                "R_chosen": r_eff,
            }
        )
    return recipe


def closed_form_dual_certificate(components, target, bg_mode="realistic"):
    """
    Exact analytical dual multipliers and separating hyperplane check across all corners
    for realistic (c_B <= 1e6 ppm), free (m_B = 0), and none (pure 44 Allende fractions).
    """
    s_t = target["Sr_ppm"]
    mu_t_lo = target["mu84"] - target["mu84err"]
    r_t_lo = target["R87"] - target["R87err"]
    r_t_hi = target["R87"] + target["R87err"]

    if bg_mode in ("realistic", "free"):
        hank = next(r for r in components if r["id"] == "L5_Hank")
        c_h = hank["Sr_ppm"]
        mu_h = hank["mu84"] + hank["mu84err"]
        r_h = hank["R87"] - hank["R87err"]
        cb_inv = (1.0 / PURE_SR_PPM) if bg_mode == "realistic" else 0.0

        d_h_opt = molar_mass_per_86sr(mu_h, r_h)
        d_h_rhi = molar_mass_per_86sr(mu_h, r_t_hi)
        d_bg_rhi = molar_mass_per_86sr(BG_MU_HI, r_t_hi)

        denom = d_h_rhi + ((mu_h - mu_t_lo) / (mu_t_lo - BG_MU_HI)) * d_bg_rhi
        y_sr = cb_inv + ((1.0 / c_h - cb_inv) * d_h_opt) / denom
        u_mu_lo = (y_sr - cb_inv) * d_bg_rhi / (mu_t_lo - BG_MU_HI)
        u_r_lo = 0.0
        u_r_hi = M87 * (y_sr - cb_inv)
    else:
        basis_ids = ("L5_Hank", "L2_Peter", "L1_Raven")
        a_mat = []
        b_vec = []
        for bid in basis_ids:
            row = next(r for r in components if r["id"] == bid)
            me = row["mu84"] + row["mu84err"]
            re = row["R87"] + row["R87err"]
            dk = molar_mass_per_86sr(me, re)
            a_mat.append([dk, me - mu_t_lo, re - r_t_lo])
            b_vec.append(dk / row["Sr_ppm"])
        y_sr, u_mu_lo, u_r_lo = np.linalg.solve(
            np.array(a_mat, dtype=float), np.array(b_vec, dtype=float)
        )
        u_r_hi = 0.0

    exact_bound = y_sr * s_t
    min_rc = math.inf
    for r in components:
        for me in (r["mu84"] - r["mu84err"], r["mu84"] + r["mu84err"]):
            for re in (r["R87"] - r["R87err"], r["R87"] + r["R87err"]):
                dk = molar_mass_per_86sr(me, re)
                lhs = (
                    (y_sr * dk)
                    + (u_mu_lo * (me - mu_t_lo))
                    + (u_r_lo * (re - r_t_lo))
                    + (u_r_hi * (r_t_hi - re))
                )
                rc = (dk / r["Sr_ppm"]) - lhs
                if rc < min_rc:
                    min_rc = rc

    if bg_mode in ("realistic", "free"):
        cb_inv = (1.0 / PURE_SR_PPM) if bg_mode == "realistic" else 0.0
        for me in (BG_MU_LO, BG_MU_HI):
            for re in (BG_R_LO, BG_R_HI):
                dk = molar_mass_per_86sr(me, re)
                lhs = (
                    (y_sr * dk)
                    + (u_mu_lo * (me - mu_t_lo))
                    + (u_r_lo * (re - r_t_lo))
                    + (u_r_hi * (r_t_hi - re))
                )
                rc = (cb_inv * dk) - lhs
                if rc < min_rc:
                    min_rc = rc

    return {
        "y_Sr": float(y_sr),
        "u_mu_lo": float(u_mu_lo),
        "u_R_lo": float(u_r_lo),
        "u_R_hi": float(u_r_hi),
        "bound_g": float(exact_bound),
        "min_reduced_cost": float(min_rc),
    }


def physical_mix_then_normalize(components, target, d88_bg_limit=2.0):
    """
    Physical mixing of un-normalized Sr isotope abundances followed by
    exponential-law internal normalization to 86Sr/88Sr = 0.1194.
    """
    p84 = math.log(M84 / M86) / math.log(M88 / M86)
    p87 = math.log(M87 / M86) / math.log(M88 / M86)
    hank = next(r for r in components if r["id"] == "L5_Hank")
    c_h = hank["Sr_ppm"]

    s_t = target["Sr_ppm"]
    mu_lo = target["mu84"] - target["mu84err"]
    mu_hi = target["mu84"] + target["mu84err"]
    r_lo = target["R87"] - target["R87err"]
    r_hi = target["R87"] + target["R87err"]

    def true_state(mu_val, r_val, d88_val):
        f_val = 1.0 + (d88_val / 1000.0)
        r88 = f_val / NORM_86_88
        r87 = r_val * (f_val ** p87)
        r84 = STD_84_86 * (1.0 + (mu_val / 1.0e6)) * (f_val ** p84)
        d_true = M86 + (M88 * r88) + (M87 * r87) + (M84 * r84)
        return r88, r87, r84, d_true

    bnds = [
        (1.0e-6, 1.0),
        (1.0e-4, 5.0),
        (hank["mu84"] - hank["mu84err"], hank["mu84"] + hank["mu84err"]),
        (hank["R87"] - hank["R87err"], hank["R87"] + hank["R87err"]),
        (hank["d88"] - hank["d88err"], hank["d88"] + hank["d88err"]),
        (BG_MU_LO, BG_MU_HI),
        (BG_R_LO, BG_R_HI),
        (-d88_bg_limit, d88_bg_limit),
    ]

    def obj_fn(x):
        nh, nb, muh, rh, d88h, mub, rb, d88b = x
        _, _, _, dh = true_state(muh, rh, d88h)
        _, _, _, db = true_state(mub, rb, d88b)
        return ((nh * dh) / c_h) + ((nb * db) / PURE_SR_PPM)

    def sr_eq(x):
        nh, nb, muh, rh, d88h, mub, rb, d88b = x
        _, _, _, dh = true_state(muh, rh, d88h)
        _, _, _, db = true_state(mub, rb, d88b)
        return (nh * dh) + (nb * db) - s_t

    def norm_ratios(x):
        nh, nb, muh, rh, d88h, mub, rb, d88b = x
        r88h, r87h, r84h, _ = true_state(muh, rh, d88h)
        r88b, r87b, r84b, _ = true_state(mub, rb, d88b)
        ntot = nh + nb
        r88m = ((nh * r88h) + (nb * r88b)) / ntot
        r87m = ((nh * r87h) + (nb * r87b)) / ntot
        r84m = ((nh * r84h) + (nb * r84b)) / ntot
        fm = NORM_86_88 * r88m
        r_norm = r87m * (fm ** (-p87))
        mu_norm = (((r84m * (fm ** (-p84))) / STD_84_86) - 1.0) * 1.0e6
        return mu_norm, r_norm

    cons = [
        {"type": "eq", "fun": sr_eq},
        {"type": "ineq", "fun": lambda x: norm_ratios(x)[0] - mu_lo},
        {"type": "ineq", "fun": lambda x: mu_hi - norm_ratios(x)[0]},
        {"type": "ineq", "fun": lambda x: norm_ratios(x)[1] - r_lo},
        {"type": "ineq", "fun": lambda x: r_hi - norm_ratios(x)[1]},
    ]
    x0 = [
        0.02 if target["id"] == "S10" else 0.04,
        0.50 if target["id"] == "S10" else 1.25,
        hank["mu84"] + hank["mu84err"],
        hank["R87"] - hank["R87err"],
        hank["d88"] - hank["d88err"],
        BG_MU_HI,
        r_hi,
        d88_bg_limit,
    ]
    res = minimize(
        obj_fn,
        x0,
        method="SLSQP",
        bounds=bnds,
        constraints=cons,
        options={"ftol": 1.0e-14, "maxiter": 500},
    )
    mu_n, r_n = norm_ratios(res.x)
    return res.fun, mu_n, r_n


def main():
    n_bytes, digest, targets, leaches = load_sr04("SR04.txt")
    main_44 = select_components(leaches, use_bremen_l3=False)
    repl_44 = select_components(leaches, use_bremen_l3=True)

    print("=== 1. INPUT INTEGRITY & COMPONENT AUDIT ===")
    print(f"SR04.txt bytes: {n_bytes} | SHA256: {digest}")
    print(f"Total leachate rows: {len(leaches)} | Main VUW set: {len(main_44)} | Bremen L3 replacement set: {len(repl_44)}")
    print(f"Molar constant A0 = {A0:.7f} g/mol_86Sr | ALPHA84 = {ALPHA84:.10e} g/(mol_86Sr*ppm)")

    init_mg = {
        "Charles": 104.46,
        "Erik": 53.63,
        "Hank": 15.44,
        "Jean": 20.33,
        "Logan": 12.83,
        "Ororo": 157.85,
        "Peter": 25.52,
        "Raven": 47.17,
        "Scott": 54.88,
    }
    print()
    print("Gravimetric dissolved solid check (sum of total_ng / Sr_ppm vs Table 1 initial CAI mass):")
    for cai_name, m0 in init_mg.items():
        m_sum = sum(
            r["total_ng"] / r["Sr_ppm"]
            for r in main_44
            if r["id"].endswith("_" + cai_name)
        )
        print(f"  {cai_name:8s}: dissolved_sum = {m_sum:7.2f} mg | initial = {m0:7.2f} mg | recovery = {100.0*m_sum/m0:5.1f}%")

    print()
    print("=== 2. PRIMARY FROZEN MODEL: MINIMUM SOLID MASS PER 1 g SPHERULE ===")
    for t in targets:
        mu_b = (t["mu84"] - t["mu84err"], t["mu84"] + t["mu84err"])
        r_b = (t["R87"] - t["R87err"], t["R87"] + t["R87err"])
        print()
        print(f"Target {t['id']}: Sr = {t['Sr_ppm']:.1f} ug/g, mu84 in [{mu_b[0]:.1f}, {mu_b[1]:.1f}], R87 in [{r_b[0]:.4f}, {r_b[1]:.4f}]")
        for mode in ("realistic", "free", "none"):
            res, corners = solve_mass_lp(main_44, t["Sr_ppm"], mu_b, r_b, bg_mode=mode)
            res_rep, _ = solve_mass_lp(repl_44, t["Sr_ppm"], mu_b, r_b, bg_mode=mode)
            recipe = consolidate_recipe(res, corners)
            tot_n = sum(item["n86_umol"] for item in recipe)
            mix_mu = sum(item["n86_umol"] * item["mu_chosen"] for item in recipe) / tot_n
            mix_r = sum(item["n86_umol"] * item["R_chosen"] for item in recipe) / tot_n
            print(
                f"  Mode={mode:9s} | min_solid_mass = {res.fun:.8f} g/g "
                f"(Bremen_repl_diff = {abs(res.fun - res_rep.fun):.2e} g) "
                f"| mix_mu84 = {mix_mu:.2f}, mix_R87 = {mix_r:.6f}"
            )
            for item in recipe:
                print(
                    f"    -> {item['id']:10s}: solid = {item['solid_g']:.8f} g, "
                    f"Sr = {item['Sr_ug']:.6f} ug, n86 = {item['n86_umol']:.8f} umol, "
                    f"mu = {item['mu_chosen']:.2f}, R = {item['R_chosen']:.6f}, "
                    f"fwd_err = {item['Sr_check_diff']:.1e}"
                )

    print()
    print("=== 3. EXACT CLOSED-FORM DUAL CERTIFICATES & POCKET-CALCULATOR BOUNDS ===")
    for t in targets:
        mu_lo = t["mu84"] - t["mu84err"]
        d_t_max = molar_mass_per_86sr(t["mu84"] + t["mu84err"], t["R87"] + t["R87err"])
        max_lev = max(
            max(0.0, (r["mu84"] + r["mu84err"]) - BG_MU_HI)
            * r["Sr_ppm"]
            / molar_mass_per_86sr(r["mu84"] + r["mu84err"], r["R87"] - r["R87err"])
            for r in main_44
        )
        one_line_bound = (mu_lo - BG_MU_HI) * (t["Sr_ppm"] / d_t_max) / max_lev
        print()
        print(f"Target {t['id']}: 1-line analytical lower bound (free/realistic) = {one_line_bound:.8f} g/g")
        for mode in ("realistic", "free", "none"):
            cert = closed_form_dual_certificate(main_44, t, bg_mode=mode)
            print(
                f"  Dual ({mode:9s}): bound = {cert['bound_g']:.10f} g/g | "
                f"y_Sr = {cert['y_Sr']:.10f}, u_mu_lo = {cert['u_mu_lo']:.10f}, "
                f"u_R_lo = {cert['u_R_lo']:.6f}, u_R_hi = {cert['u_R_hi']:.10f} | "
                f"min_reduced_cost = {cert['min_reduced_cost']:.2e}"
            )

    print()
    print("=== 4. CONSTRAINT ABLATIONS & CRITICAL ENRICHMENT MULTIPLIERS ===")
    for t in targets:
        mu_b = (t["mu84"] - t["mu84err"], t["mu84"] + t["mu84err"])
        r_b = (t["R87"] - t["R87err"], t["R87"] + t["R87err"])
        print()
        print(f"Target {t['id']}:")
        for mode in ("realistic", "free", "none"):
            m_full = solve_mass_lp(main_44, t["Sr_ppm"], mu_b, r_b, bg_mode=mode)[0].fun
            m_no_mu = solve_mass_lp(main_44, t["Sr_ppm"], None, r_b, bg_mode=mode)[0].fun
            m_no_r = solve_mass_lp(main_44, t["Sr_ppm"], mu_b, None, bg_mode=mode)[0].fun
            f_crit = lambda mult: solve_mass_lp(main_44, t["Sr_ppm"], mu_b, r_b, bg_mode=mode, conc_mult=mult)[0].fun - 1.0
            m_crit = brentq(f_crit, 1.0, 100.0, xtol=1.0e-12)
            res_c, cr_c = solve_mass_lp(main_44, t["Sr_ppm"], mu_b, r_b, bg_mode=mode, conc_mult=m_crit)
            rec_c = consolidate_recipe(res_c, cr_c)
            sr_max_1g = t["Sr_ppm"] / m_full
            print(
                f"  {mode:9s} | Full={m_full:.6f} g | Drop_mu84={m_no_mu:.6f} g | "
                f"Drop_R87={m_no_r:.6f} g | M_crit={m_crit:.6f}x | Max_explainable_Sr={sr_max_1g:.4f} ppm"
            )
            if mode == "realistic":
                for item in rec_c:
                    print(
                        f"    @M_crit -> {item['id']:10s} (c_eff={item['c_eff']:.4f} ppm): "
                        f"solid={item['solid_g']:.6f} g, Sr={item['Sr_ug']:.4f} ug, "
                        f"mu={item['mu_chosen']:.2f}, R={item['R_chosen']:.6f}"
                    )

    print()
    print("=== 5. SECONDARY STRESS TESTS ===")
    for t in targets:
        mu_b = (t["mu84"] - t["mu84err"], t["mu84"] + t["mu84err"])
        r_b = (t["R87"] - t["R87err"], t["R87"] + t["R87err"])
        m_half = solve_mass_lp(main_44, 0.5 * t["Sr_ppm"], mu_b, r_b, bg_mode="realistic")[0].fun
        m_plus = solve_mass_lp(main_44, 1.5 * t["Sr_ppm"], mu_b, r_b, bg_mode="realistic")[0].fun
        f_mulo = lambda mlo: solve_mass_lp(main_44, t["Sr_ppm"], (mlo, t["mu84"] + 5000.0), r_b, bg_mode="realistic")[0].fun - 1.0
        mulo_crit = brentq(f_mulo, -299.0, 2500.0, xtol=1.0e-10)
        m_phys_2, _, _ = physical_mix_then_normalize(main_44, t, d88_bg_limit=2.0)
        m_phys_10, _, _ = physical_mix_then_normalize(main_44, t, d88_bg_limit=10.0)
        no_hank = [r for r in main_44 if r["id"] != "L5_Hank"]
        m_no_hank = solve_mass_lp(no_hank, t["Sr_ppm"], mu_b, r_b, bg_mode="realistic")[0].fun
        low_blk = [r for r in main_44 if r["blank_pct"] <= 1.0]
        m_low_blk = solve_mass_lp(low_blk, t["Sr_ppm"], mu_b, r_b, bg_mode="realistic")[0].fun
        print()
        print(f"Stress Summary for {t['id']}:")
        print(f"  Sr -50% / +50% (realistic): {m_half:.6f} g / {m_plus:.6f} g")
        print(f"  Critical target mu84_lo for <=1 g (realistic): {mulo_crit:.4f} ppm (downward shift >= {t['mu84'] - mulo_crit:.4f} ppm)")
        print(f"  Mix-first-then-normalize (d88_BG in +-2 / +-10 permil): {m_phys_2:.6f} g / {m_phys_10:.6f} g")
        print(f"  Exclude L5_Hank (blank=24.82%, 0.4 ng): {m_no_hank:.6f} g | Require blank_pct<=1%: {m_low_blk:.6f} g")

    s10_s3 = solve_mass_lp(main_44, targets[0]["Sr_ppm"], (3692.0 - 1311.0, 3692.0 + 1311.0), (0.7080, 0.7086), "realistic")[0].fun
    is_s1 = solve_mass_lp(main_44, targets[1]["Sr_ppm"], (3094.0 - 1740.0, 3094.0 + 1740.0), (0.7061, 0.7063), "realistic")[0].fun
    print()
    print(f"External 2SD checks (realistic): S10 (+-1311 ppm, Session 3) = {s10_s3:.6f} g | IS17M-15 (+-1740 ppm, Session 1) = {is_s1:.6f} g")

    w_mg_spinel = 24.305 / 142.266
    w_ti_perov = 47.867 / 135.942
    s10_max_spinel = (2907.0e-6) / w_mg_spinel
    is_max_spinel = (4126.0e-6) / w_mg_spinel
    s10_max_perov = (5005.0e-6) / w_ti_perov
    is_max_perov = (7899.0e-6) / w_ti_perov
    print(
        f"Stoichiometric mineral caps per 1 g spherule: "
        f"S10 spinel <= {s10_max_spinel:.5f} g, perovskite <= {s10_max_perov:.5f} g | "
        f"IS17M-15 spinel <= {is_max_spinel:.5f} g, perovskite <= {is_max_perov:.5f} g"
    )


if __name__ == "__main__":
    main()
