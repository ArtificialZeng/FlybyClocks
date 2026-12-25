import hashlib
import math
from pathlib import Path
import sys
import numpy as np
import scipy
from scipy.optimize import linprog, minimize

EXPECTED_BYTES = 5456
EXPECTED_SHA256 = "aa97b14828566ad65951f36cb0951be84b95b5db8cb20435379e92dc4cb53a5d"
BG_MU_MIN = -300.0
BG_MU_MAX = 300.0
BG_R_MIN = 0.6990
BG_R_MAX = 0.7300
LP_OPTS = {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}

M84 = 83.9134191
M86 = 85.9092607
M87 = 86.9088775
M88 = 87.9056123
Q84 = math.log(M84 / M86) / math.log(M88 / M86)
Q87 = math.log(M87 / M86) / math.log(M88 / M86)
R88_STD = 1.0 / 0.1194
R84_STD = 0.0564870

TARGETS = {
    "S10": {"mu0": 3692.0, "dmu": 796.0, "R0": 0.7083, "dR": 0.0003},
    "IS17M-15": {"mu0": 3094.0, "dmu": 427.0, "R0": 0.7062, "dR": 0.0001},
}


def load_and_verify_input(filepath):
    raw = Path(filepath).read_bytes()
    n_bytes = len(raw)
    digest = hashlib.sha256(raw).hexdigest()
    if n_bytes != EXPECTED_BYTES or digest != EXPECTED_SHA256:
        raise RuntimeError(f"SR03.txt integrity mismatch: bytes={n_bytes}, sha256={digest}")
    lines = raw.decode("utf-8").splitlines()
    header = lines[0].split(" ")
    rows = []
    for line in lines[1:]:
        parts = line.split(" ")
        rec = {"id": parts[0], "lab": parts[1]}
        for col, val in zip(header[2:], parts[2:]):
            rec[col] = float(val)
        step_str, inc_str = rec["id"].split("_")
        rec["step"] = step_str
        rec["inc"] = inc_str.replace("6", "")
        rows.append(rec)
    return rows, n_bytes, digest


def compute_inventory(rows, mode="frozen"):
    out = []
    for r in rows:
        item = dict(r)
        if mode == "frozen":
            denom = 1.0 + 1.0 / 0.1194 + item["R87"] + 0.056487 * (1.0 + item["mu84"] / 1e6)
            item["B"] = item["total_ng"] / denom
        elif mode == "raw_ng":
            item["B"] = item["total_ng"]
        elif mode == "molar_exact":
            f88 = 1.0 + item["d88"] / 1000.0
            r88_t = R88_STD * f88
            r87_t = item["R87"] * (f88 ** Q87)
            r84_t = R84_STD * (1.0 + item["mu84"] / 1e6) * (f88 ** Q84)
            mass_mol86 = M86 + M88 * r88_t + M87 * r87_t + M84 * r84_t
            item["B"] = item["total_ng"] / mass_mol86
        else:
            raise ValueError(mode)
        out.append(item)
    return out


def build_lp(rows, F_val, mu_box, R_box, use_errors=True, objective="feasibility", ignore_R=False):
    n = len(rows)
    incls = sorted({r["inc"] for r in rows})
    inc_map = {name: idx for idx, name in enumerate(incls)}
    m = len(incls)
    nvars = n + 1 + m

    A_eq = np.zeros((1, nvars))
    A_eq[0, : n + 1] = 1.0
    b_eq = np.array([1.0])

    A_ub = []
    b_ub = []
    labels = []

    if F_val is not None:
        for j, r in enumerate(rows):
            bj = r["B"]
            t_idx = n + 1 + inc_map[r["inc"]]
            row_lb = np.zeros(nvars)
            row_lb[j] = -1.0
            row_lb[t_idx] = bj
            A_ub.append(row_lb)
            b_ub.append(0.0)
            labels.append(f"lb_{r['id']}")

            row_ub = np.zeros(nvars)
            row_ub[j] = 1.0
            row_ub[t_idx] = -F_val * bj
            A_ub.append(row_ub)
            b_ub.append(0.0)
            labels.append(f"ub_{r['id']}")

    mu_hi = np.array([r["mu84"] + (r["mu84err"] if use_errors else 0.0) for r in rows])
    mu_lo = np.array([r["mu84"] - (r["mu84err"] if use_errors else 0.0) for r in rows])
    R_hi = np.array([r["R87"] + (r["R87err"] if use_errors else 0.0) for r in rows])
    R_lo = np.array([r["R87"] - (r["R87err"] if use_errors else 0.0) for r in rows])

    if objective == "feasibility":
        r1 = np.zeros(nvars)
        r1[:n] = -mu_hi
        r1[n] = -BG_MU_MAX
        A_ub.append(r1)
        b_ub.append(-mu_box[0])
        labels.append("mu_lo")

        r2 = np.zeros(nvars)
        r2[:n] = mu_lo
        r2[n] = BG_MU_MIN
        A_ub.append(r2)
        b_ub.append(mu_box[1])
        labels.append("mu_hi")
        c = np.zeros(nvars)
    elif objective == "max_mu":
        c = np.zeros(nvars)
        c[:n] = -mu_hi
        c[n] = -BG_MU_MAX
    else:
        raise ValueError(objective)

    if not ignore_R:
        r3 = np.zeros(nvars)
        r3[:n] = -R_hi
        r3[n] = -BG_R_MAX
        A_ub.append(r3)
        b_ub.append(-R_box[0])
        labels.append("R_lo")

        r4 = np.zeros(nvars)
        r4[:n] = R_lo
        r4[n] = BG_R_MIN
        A_ub.append(r4)
        b_ub.append(R_box[1])
        labels.append("R_hi")

    res = linprog(
        c,
        A_ub=np.array(A_ub),
        b_ub=np.array(b_ub),
        A_eq=A_eq,
        b_eq=b_eq,
        bounds=[(0.0, None)] * nvars,
        method="highs",
        options=LP_OPTS,
    )
    return res, np.array(A_ub), np.array(b_ub), A_eq, b_eq, c, labels, incls


def solve_min_F(rows, mu_box, R_box, use_errors=True, ignore_R=False):
    res_inf, *_ = build_lp(rows, None, mu_box, R_box, use_errors, "feasibility", ignore_R)
    if not res_inf.success:
        return math.inf
    lo = 1.0
    hi = 1e6
    res_hi, *_ = build_lp(rows, hi, mu_box, R_box, use_errors, "feasibility", ignore_R)
    if not res_hi.success:
        return math.inf
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        res_m, *_ = build_lp(rows, mid, mu_box, R_box, use_errors, "feasibility", ignore_R)
        if res_m.success:
            hi = mid
        else:
            lo = mid
    return hi


def closed_form_hank_Fmin(rows, mu_target_low, R_target_high):
    hank = [r for r in rows if r["inc"] == "Hank"]
    hank.sort(key=lambda x: x["step"])
    b = [r["B"] for r in hank]
    mu_p = [r["mu84"] + r["mu84err"] for r in hank]
    r_m = [r["R87"] - r["R87err"] for r in hank]

    a11 = b[3] * (r_m[3] - R_target_high)
    a12 = b[4] * (r_m[4] - R_target_high)
    rhs1 = -sum(b[j] * (r_m[j] - R_target_high) for j in range(3))

    a21 = b[3] * (mu_p[3] - mu_target_low)
    a22 = b[4] * (mu_p[4] - mu_target_low)
    rhs2 = -sum(b[j] * (mu_p[j] - mu_target_low) for j in range(3))

    det = a11 * a22 - a12 * a21
    m4 = (rhs1 * a22 - rhs2 * a12) / det
    f_exact = (a11 * rhs2 - a21 * rhs1) / det
    mults = [1.0, 1.0, 1.0, m4, f_exact]
    s_tot = sum(mults[j] * b[j] for j in range(5))
    t_hank = 1.0 / s_tot
    weights = [mults[j] * b[j] * t_hank for j in range(5)]
    mu_chk = sum(weights[j] * mu_p[j] for j in range(5))
    r_chk = sum(weights[j] * r_m[j] for j in range(5))
    return f_exact, m4, t_hank, hank, weights, mults, mu_chk, r_chk


def separating_hyperplane_certificate(rows, F_val):
    incls = sorted({r["inc"] for r in rows})
    by_inc = {inc: [r for r in rows if r["inc"] == inc] for inc in incls}

    def max_inc_delta(lam):
        worst = -1e30
        for inc in incls:
            tot = 0.0
            for r in by_inc[inc]:
                s_ij = (r["mu84"] + r["mu84err"]) - lam * ((r["R87"] - r["R87err"]) - BG_R_MIN) - BG_MU_MAX
                mult = F_val if s_ij > 0.0 else 1.0
                tot += r["B"] * mult * s_ij
            if tot > worst:
                worst = tot
        return worst

    lo = 0.0
    hi = 250000.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if max_inc_delta(mid) <= 0.0:
            hi = mid
        else:
            lo = mid
    lam_star = hi
    deltas = {}
    for inc in incls:
        tot = 0.0
        for r in by_inc[inc]:
            s_ij = (r["mu84"] + r["mu84err"]) - lam_star * ((r["R87"] - r["R87err"]) - BG_R_MIN) - BG_MU_MAX
            mult = F_val if s_ij > 0.0 else 1.0
            tot += r["B"] * mult * s_ij
        deltas[inc] = tot
    return lam_star, deltas


def solve_chebyshev_counterexample(rows, F_val, mu0, dmu, R0, dR):
    n = len(rows)
    incls = sorted({r["inc"] for r in rows})
    inc_map = {name: idx for idx, name in enumerate(incls)}
    m = len(incls)
    nvars = n + 1 + m + 1
    z_idx = n + 1 + m

    A_eq = np.zeros((1, nvars))
    A_eq[0, : n + 1] = 1.0
    b_eq = np.array([1.0])

    A_ub = []
    b_ub = []
    for j, r in enumerate(rows):
        bj = r["B"]
        t_idx = n + 1 + inc_map[r["inc"]]
        r1 = np.zeros(nvars)
        r1[j] = -1.0
        r1[t_idx] = bj
        A_ub.append(r1)
        b_ub.append(0.0)
        r2 = np.zeros(nvars)
        r2[j] = 1.0
        r2[t_idx] = -F_val * bj
        A_ub.append(r2)
        b_ub.append(0.0)

    mu_hi = np.array([r["mu84"] + r["mu84err"] for r in rows])
    mu_lo = np.array([r["mu84"] - r["mu84err"] for r in rows])
    R_hi = np.array([r["R87"] + r["R87err"] for r in rows])
    R_lo = np.array([r["R87"] - r["R87err"] for r in rows])

    q1 = np.zeros(nvars)
    q1[:n] = -mu_hi
    q1[n] = -BG_MU_MAX
    q1[z_idx] = -dmu
    A_ub.append(q1)
    b_ub.append(-mu0)

    q2 = np.zeros(nvars)
    q2[:n] = mu_lo
    q2[n] = BG_MU_MIN
    q2[z_idx] = -dmu
    A_ub.append(q2)
    b_ub.append(mu0)

    q3 = np.zeros(nvars)
    q3[:n] = -R_hi
    q3[n] = -BG_R_MAX
    q3[z_idx] = -dR
    A_ub.append(q3)
    b_ub.append(-R0)

    q4 = np.zeros(nvars)
    q4[:n] = R_lo
    q4[n] = BG_R_MIN
    q4[z_idx] = -dR
    A_ub.append(q4)
    b_ub.append(R0)

    c = np.zeros(nvars)
    c[z_idx] = 1.0
    res = linprog(
        c,
        A_ub=np.array(A_ub),
        b_ub=np.array(b_ub),
        A_eq=A_eq,
        b_eq=b_eq,
        bounds=[(0.0, None)] * nvars,
        method="highs",
        options=LP_OPTS,
    )
    return res


def eval_nonlinear_exp_norm(w_leach, w_bg, mu_vec, R_vec, d88_vec, mu_bg, R_bg, d88_bg):
    f_l = 1.0 + d88_vec / 1000.0
    f_b = 1.0 + d88_bg / 1000.0
    r88_true = float(np.sum(w_leach * R88_STD * f_l) + w_bg * R88_STD * f_b)
    r87_true = float(np.sum(w_leach * R_vec * (f_l ** Q87)) + w_bg * R_bg * (f_b ** Q87))
    r84_true = float(
        np.sum(w_leach * R84_STD * (1.0 + mu_vec / 1e6) * (f_l ** Q84))
        + w_bg * R84_STD * (1.0 + mu_bg / 1e6) * (f_b ** Q84)
    )
    norm_ratio = R88_STD / r88_true
    r87_norm = r87_true * (norm_ratio ** Q87)
    mu84_norm = ((r84_true / R84_STD) * (norm_ratio ** Q84) - 1.0) * 1e6
    return mu84_norm, r87_norm


def two_component_unconstrained_recipe(comp_row, mu_target, R_target, mu_bg_choice=0.0):
    w_comp = (mu_target - mu_bg_choice) / (comp_row["mu84"] - mu_bg_choice)
    w_bg = 1.0 - w_comp
    r_bg_req = (R_target - w_comp * comp_row["R87"]) / w_bg
    mu_chk = w_comp * comp_row["mu84"] + w_bg * mu_bg_choice
    r_chk = w_comp * comp_row["R87"] + w_bg * r_bg_req
    return w_comp, w_bg, mu_bg_choice, r_bg_req, mu_chk, r_chk


def main():
    base_dir = Path(__file__).resolve().parent if "__file__" in globals() else Path(".")
    sr_path = base_dir / "SR03.txt"
    if not sr_path.exists():
        sr_path = Path("SR03.txt")
    all_rows, n_bytes, digest = load_and_verify_input(sr_path)
    print("=== 1. ENVIRONMENT AND INPUT INTEGRITY ===")
    print(f"Python={sys.version.split()[0]} | NumPy={np.__version__} | SciPy={scipy.__version__}")
    print(f"Input={sr_path.name} | Bytes={n_bytes} | SHA256={digest}")
    print(f"Total rows={len(all_rows)} (includes Bremen remeasurements L3_Jean6, L3_Logan6; L5_Logan exhausted=0)")

    main_rows = compute_inventory(
        [r for r in all_rows if r["id"] not in ("L3_Jean6", "L3_Logan6")], "frozen"
    )
    print(f"Main VUW distinct endmembers={len(main_rows)} across {len({r['inc'] for r in main_rows})} inclusions")

    checks_passed = []
    checks_passed.append(("SR03_SHA256", n_bytes == EXPECTED_BYTES and digest == EXPECTED_SHA256))

    print("\n=== 2. SEPARATING HYPERPLANE CERTIFICATES AT F=1 AND F=10 ===")
    for f_test in (1.0, 10.0):
        lam, deltas = separating_hyperplane_certificate(main_rows, f_test)
        max_d = max(deltas.values())
        ub_s10 = BG_MU_MAX + lam * (0.7086 - BG_R_MIN)
        ub_is17 = BG_MU_MAX + lam * (0.7063 - BG_R_MIN)
        checks_passed.append((f"HYPERPLANE_F{int(f_test)}", max_d <= 1e-10 and ub_s10 < 2896.0 and ub_is17 < 2667.0))
        print(f"F={f_test:4.1f} | slope lambda={lam:.12f} | max_i Delta_i={max_d:.3e} (<=0 certifies global bound)")
        print(f"  Certified mu84 upper bound: S10 (R<=0.7086) <= {ub_s10:.6f} ppm (box >=2896.0)")
        print(f"  Certified mu84 upper bound: IS17M-15 (R<=0.7063) <= {ub_is17:.6f} ppm (box >=2667.0)")
        for inc_name, d_val in deltas.items():
            print(f"    Delta[{inc_name:7s}] = {d_val:13.6e}")

    print("\n=== 3. INDEPENDENT VERDICTS, F_MIN, DUAL CHECKS, COUNTEREXAMPLES, AND FEASIBLE RECIPES ===")
    for tname, cfg in TARGETS.items():
        mu_box = (cfg["mu0"] - cfg["dmu"], cfg["mu0"] + cfg["dmu"])
        r_box = (cfg["R0"] - cfg["dR"], cfg["R0"] + cfg["dR"])
        print(f"\n--- Target: {tname} | mu84 in [{mu_box[0]:.1f}, {mu_box[1]:.1f}] ppm | R87 in [{r_box[0]:.4f}, {r_box[1]:.4f}] ---")
        res_f1, *_ = build_lp(main_rows, 1.0, mu_box, r_box, True, "feasibility")
        res_f10, *_ = build_lp(main_rows, 10.0, mu_box, r_box, True, "feasibility")
        res_finf, *_ = build_lp(main_rows, None, mu_box, r_box, True, "feasibility")
        res_finf_max, *_ = build_lp(main_rows, None, mu_box, r_box, True, "max_mu")
        f_lp = solve_min_F(main_rows, mu_box, r_box, True, False)
        f_cen = solve_min_F(main_rows, mu_box, r_box, False, False)
        f_mu_only = solve_min_F(main_rows, mu_box, r_box, True, True)
        f_alg, m4_alg, t_alg, hank_rows, w_alg, mult_alg, mu_alg, r_alg = closed_form_hank_Fmin(
            main_rows, mu_box[0], r_box[1]
        )
        checks_passed.append((f"{tname}_LP_VS_ALG", abs(f_lp - f_alg) < 1e-8))
        checks_passed.append((f"{tname}_FMIN_RECIPE", abs(sum(w_alg) - 1.0) < 1e-12 and abs(mu_alg - mu_box[0]) < 1e-8 and abs(r_alg - r_box[1]) < 1e-12))

        verdict = "REFUTED (feasible at F<=10)" if res_f10.success else "SUPPORTED (infeasible at F<=10)"
        print(f"Feasibility: F=1 -> {res_f1.success} | F=10 -> {res_f10.success} | F->inf -> {res_finf.success} (max mu at F->inf = {-res_finf_max.fun:.4f} ppm)")
        print(f"Frozen-Model Verdict for {tname}: {verdict}")
        print(f"F_min (LP bisection, +-2SE) = {f_lp:.10f}")
        print(f"F_min (Exact 2x2 algebraic) = {f_alg:.10f} | abs diff = {abs(f_lp - f_alg):.3e}")
        print(f"F_min (Central endmembers)  = {f_cen:.10f} | F_min (mu84-only ignoring R87) = {f_mu_only:.10f}")

        for f_ce in (1.0, 10.0):
            res_mm, A_ub, b_ub, A_eq, b_eq, c_vec, _, incls = build_lp(
                main_rows, f_ce, mu_box, r_box, True, "max_mu"
            )
            u_dual = np.maximum(0.0, -res_mm.ineqlin.marginals)
            v_dual = res_mm.eqlin.marginals
            dual_lhs = np.dot(A_ub.T, u_dual) - np.dot(A_eq.T, v_dual)
            min_dual_slack = float(np.min(dual_lhs - (-c_vec)))
            dual_ub = float(np.dot(u_dual, b_ub) - np.dot(v_dual, b_eq))
            checks_passed.append((f"{tname}_DUAL_F{int(f_ce)}", min_dual_slack >= -1e-9 and dual_ub < mu_box[0]))
            x_ce = res_mm.x
            n = len(main_rows)
            mu_ce = sum(x_ce[j] * (main_rows[j]["mu84"] + main_rows[j]["mu84err"]) for j in range(n)) + BG_MU_MAX * x_ce[n]
            r_ce = sum(x_ce[j] * (main_rows[j]["R87"] - main_rows[j]["R87err"]) for j in range(n)) + BG_R_MIN * x_ce[n]
            print(
                f"Counterexample [F={f_ce:4.1f}, max-mu in R-box]: mu_mix={mu_ce:.6f} ppm (shortfall={mu_box[0]-mu_ce:.6f}), "
                f"R_mix={r_ce:.8f} | LP dual_ub={dual_ub:.6f}, min_dual_slack={min_dual_slack:.3e}"
            )
            for j in range(n):
                if x_ce[j] > 1e-10:
                    t_i = x_ce[n + 1 + incls.index(main_rows[j]["inc"])]
                    ratio = x_ce[j] / (main_rows[j]["B"] * t_i)
                    print(f"  w[{main_rows[j]['id']:10s}] = {x_ce[j]:.10f} (retention={ratio:.6f})")
            print(f"  w[Background] = {x_ce[n]:.10f} (mu_bg=300.0, R_bg=0.6990)")

        res_cheb = solve_chebyshev_counterexample(main_rows, 10.0, cfg["mu0"], cfg["dmu"], cfg["R0"], cfg["dR"])
        xc = res_cheb.x
        n = len(main_rows)
        mu_ch = sum(xc[j] * (main_rows[j]["mu84"] + main_rows[j]["mu84err"]) for j in range(n)) + BG_MU_MAX * xc[n]
        r_ch = sum(xc[j] * (main_rows[j]["R87"] - main_rows[j]["R87err"]) for j in range(n)) + BG_R_MIN * xc[n]
        print(
            f"Counterexample [F=10.0, Chebyshev minimax]: z_min={res_cheb.fun:.6f} (>1 infeasible), "
            f"mu_mix={mu_ch:.4f} ppm, R_mix={r_ch:.8f}, w_bg={xc[n]:.8f}"
        )

        print(f"Boundary Feasible Recipe [F=F_min={f_alg:.10f}, w_bg=0, t_Hank={t_alg:.12f}]:")
        for j_h, r_h in enumerate(hank_rows):
            print(
                f"  w[{r_h['id']:10s}] = {w_alg[j_h]:.12f} (retention={mult_alg[j_h]:.6f}, "
                f"mu*={r_h['mu84']+r_h['mu84err']:.1f}, R*={r_h['R87']-r_h['R87err']:.6f})"
            )
        print(f"  Check sum(w)={sum(w_alg):.12f} | mu_mix={mu_alg:.6f} ppm | R_mix={r_alg:.8f}")

        for cid in ("L5_Hank", "L4_Jean"):
            crow = next(r for r in main_rows if r["id"] == cid)
            wc, wb, mub, rb, muchk, rchk = two_component_unconstrained_recipe(crow, cfg["mu0"], cfg["R0"], 0.0)
            checks_passed.append((f"{tname}_FINF_{cid}", BG_R_MIN <= rb <= BG_R_MAX and abs(muchk - cfg["mu0"]) < 1e-9 and abs(rchk - cfg["R0"]) < 1e-12))
            print(
                f"Unconstrained Feasible Recipe [F->inf, central {cid} + bg]: "
                f"w[{cid}]={wc:.10f}, w_bg={wb:.10f} (mu_bg={mub:.1f}, R_bg={rb:.8f}) "
                f"-> mu_mix={muchk:.6f}, R_mix={rchk:.8f}"
            )

    print("\n=== 4. SENSITIVITY, BLANK, ROUNDING, LEAVE-ONE-OUT, AND NONLINEAR GEOCHEMISTRY ===")
    bremen_rows = compute_inventory(
        [r for r in all_rows if r["id"] not in ("L3_Jean", "L3_Logan")], "frozen"
    )
    no_l5hank = [r for r in main_rows if r["id"] != "L5_Hank"]

    round_src = []
    for r in [x for x in all_rows if x["id"] not in ("L3_Jean6", "L3_Logan6")]:
        rc = dict(r)
        rc["total_ng"] = rc["total_ng"] + 0.05 if rc["mu84"] > 1000.0 else max(0.0, rc["total_ng"] - 0.05)
        round_src.append(rc)
    round_rows = compute_inventory(round_src, "frozen")

    hank372_src = []
    for r in [x for x in all_rows if x["id"] not in ("L3_Jean6", "L3_Logan6")]:
        rc = dict(r)
        if rc["id"] == "L5_Hank":
            rc["total_ng"] = 0.372
        hank372_src.append(rc)
    hank372_rows = compute_inventory(hank372_src, "frozen")

    bsub_src = []
    bpre_src = []
    biso_src = []
    for r in [x for x in all_rows if x["id"] not in ("L3_Jean6", "L3_Logan6")]:
        fb = r["blank_pct"] / 100.0
        r1 = dict(r)
        r1["total_ng"] = r["total_ng"] * (1.0 - fb)
        bsub_src.append(r1)
        r2 = dict(r)
        r2["total_ng"] = r["total_ng"] / (1.0 - fb)
        bpre_src.append(r2)
        r3 = dict(r)
        dfb = (13.0 / 55.0) * fb
        r3["mu84"] = r["mu84"] * (1.0 - fb) / (1.0 - fb - dfb)
        r3["R87"] = (r["R87"] * (1.0 - fb) - 0.709866 * dfb) / (1.0 - fb - dfb)
        biso_src.append(r3)

    raw_ng_rows = compute_inventory(
        [r for r in all_rows if r["id"] not in ("L3_Jean6", "L3_Logan6")], "raw_ng"
    )
    molar_rows = compute_inventory(
        [r for r in all_rows if r["id"] not in ("L3_Jean6", "L3_Logan6")], "molar_exact"
    )

    cases = [
        ("Main VUW (44 components)", main_rows, (2896.0, 4488.0), (0.7080, 0.7086), (2667.0, 3521.0), (0.7061, 0.7063)),
        ("Bremen L3_Jean6/L3_Logan6 swap", bremen_rows, (2896.0, 4488.0), (0.7080, 0.7086), (2667.0, 3521.0), (0.7061, 0.7063)),
        ("Exclude high-blank L5_Hank (24.82%)", no_l5hank, (2896.0, 4488.0), (0.7080, 0.7086), (2667.0, 3521.0), (0.7061, 0.7063)),
        ("Favorable +-0.05 ng rounding", round_rows, (2896.0, 4488.0), (0.7080, 0.7086), (2667.0, 3521.0), (0.7061, 0.7063)),
        ("Unrounded main-text L5_Hank=0.372 ng", hank372_rows, (2896.0, 4488.0), (0.7080, 0.7086), (2667.0, 3521.0), (0.7061, 0.7063)),
        ("Blank-subtracted total_ng*(1-fb)", compute_inventory(bsub_src, "frozen"), (2896.0, 4488.0), (0.7080, 0.7086), (2667.0, 3521.0), (0.7061, 0.7063)),
        ("Pre-blank total_ng/(1-fb)", compute_inventory(bpre_src, "frozen"), (2896.0, 4488.0), (0.7080, 0.7086), (2667.0, 3521.0), (0.7061, 0.7063)),
        ("TPB 55+-13 pg isotopic shift", compute_inventory(biso_src, "frozen"), (2896.0, 4488.0), (0.7080, 0.7086), (2667.0, 3521.0), (0.7061, 0.7063)),
        ("Raw total_ng inventory weight", raw_ng_rows, (2896.0, 4488.0), (0.7080, 0.7086), (2667.0, 3521.0), (0.7061, 0.7063)),
        ("Exact molar 86Sr inventory weight", molar_rows, (2896.0, 4488.0), (0.7080, 0.7086), (2667.0, 3521.0), (0.7061, 0.7063)),
        ("HJL Fig.1 external 2SD target boxes", main_rows, (2375.0, 5009.0), (0.7080, 0.7086), (1354.0, 4834.0), (0.7058, 0.7066)),
    ]
    for label, rset, s10_mu, s10_r, is_mu, is_r in cases:
        f1 = solve_min_F(rset, s10_mu, s10_r, True, False)
        f2 = solve_min_F(rset, is_mu, is_r, True, False)
        checks_passed.append((label, f1 > 10.0 and f2 > 10.0))
        print(f"{label:38s} | S10 F_min={f1:9.4f} | IS17M-15 F_min={f2:9.4f}")

    print("\nLeave-one-inclusion-out and single-inclusion F_min:")
    for inc_name in sorted({r["inc"] for r in main_rows}):
        loo = [r for r in main_rows if r["inc"] != inc_name]
        sng = [r for r in main_rows if r["inc"] == inc_name]
        fl1 = solve_min_F(loo, (2896.0, 4488.0), (0.7080, 0.7086))
        fl2 = solve_min_F(loo, (2667.0, 3521.0), (0.7061, 0.7063))
        fs1 = solve_min_F(sng, (2896.0, 4488.0), (0.7080, 0.7086))
        fs2 = solve_min_F(sng, (2667.0, 3521.0), (0.7061, 0.7063))
        checks_passed.append((f"LOO_{inc_name}", fl1 > 10.0 and fl2 > 10.0))
        print(f"  {inc_name:8s} | Drop -> S10={fl1:8.4f}, IS17={fl2:8.4f} | Alone+bg -> S10={fs1:9.4f}, IS17={fs2:9.4f}")

    mu_hi_v = np.array([r["mu84"] + r["mu84err"] for r in molar_rows])
    r_lo_v = np.array([r["R87"] - r["R87err"] for r in molar_rows])
    d88_v = np.array([r["d88"] for r in molar_rows])
    b_mol = np.array([r["B"] for r in molar_rows])
    h_idx = [i for i, r in enumerate(molar_rows) if r["inc"] == "Hank"]

    print("\nExact 4-isotope natural d88 mixing + exponential-law (86Sr/88Sr=0.1194) internal normalization:")
    for tname, r_cap, mu_low in (("S10", 0.7086, 2896.0), ("IS17M-15", 0.7063, 2667.0)):
        w_h10 = np.array([1.0, 1.0, 1.0, 10.0, 10.0]) * b_mol[h_idx]
        w_h10 = w_h10 / np.sum(w_h10)
        lo_a, hi_a = 0.0, 1.0
        for _ in range(70):
            mid_a = 0.5 * (lo_a + hi_a)
            wf = np.zeros(len(molar_rows))
            wf[h_idx] = mid_a * w_h10
            _, r_nl = eval_nonlinear_exp_norm(wf, 1.0 - mid_a, mu_hi_v, r_lo_v, d88_v, 300.0, 0.6990, 0.3)
            if r_nl <= r_cap:
                lo_a = mid_a
            else:
                hi_a = mid_a
        wf = np.zeros(len(molar_rows))
        wf[h_idx] = lo_a * w_h10
        mu_nl10, r_nl10 = eval_nonlinear_exp_norm(wf, 1.0 - lo_a, mu_hi_v, r_lo_v, d88_v, 300.0, 0.6990, 0.3)
        mu_lin10 = float(np.sum(wf * mu_hi_v) + (1.0 - lo_a) * 300.0)

        def obj_nl(v_pair):
            m4_v, f_v = v_pair
            wh = np.array([1.0, 1.0, 1.0, m4_v, f_v]) * b_mol[h_idx]
            wh = wh / np.sum(wh)
            w_all = np.zeros(len(molar_rows))
            w_all[h_idx] = wh
            mn, rn = eval_nonlinear_exp_norm(w_all, 0.0, mu_hi_v, r_lo_v, d88_v, 300.0, 0.6990, 0.3)
            return (mn - mu_low) ** 2 + ((rn - r_cap) * 1e7) ** 2

        opt = minimize(obj_nl, [30.0, 80.0], method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-22, "maxiter": 10000})
        m4_nl, f_nl = opt.x
        checks_passed.append((f"NONLINEAR_{tname}", f_nl > 10.0))
        print(
            f"  {tname:8s} | F=10 BSE(d88=+0.3 permil): mu_NL={mu_nl10:.6f} vs mu_lin={mu_lin10:.6f} "
            f"(shift={mu_nl10-mu_lin10:+.6f} ppm) | Exact nonlinear F_min={f_nl:.10f} (m4={m4_nl:.6f})"
        )

    all_ok = all(flag for _, flag in checks_passed)
    print(f"\n=== 5. AUTOMATED SELF-CHECK SUMMARY: {sum(flag for _, flag in checks_passed)}/{len(checks_passed)} PASSED (ALL_OK={all_ok}) ===")
    if not all_ok:
        raise RuntimeError("One or more self-checks failed!")


if __name__ == "__main__":
    main()
