# Standalone verification script for FRB 20240209A activity clock stability
import hashlib
from datetime import datetime, timezone
import numpy as np
from scipy.optimize import minimize, minimize_scalar
EXPECTED_SHA256 = "31bbb44ab89f8a0e17d88495cb1d9eea8cb0add9a88514df476159d06a7ea80b"
TREF = 60712.47454
P_MIN, P_MAX = 130.0, 210.0
Q_MIN, Q_MAX = -0.30, 0.30
RAW_ROWS = [
    "59752.30110 12.8", "60349.29878 16.0", "60357.27506 9.2", "60370.11098 9.5", "60378.18724 16.8",
    "60469.43274 9.0", "60473.36883 14.4", "60473.89815 10.9", "60476.33047 11.2", "60477.95300 13.7",
    "60480.37334 10.5", "60480.37752 10.7", "60480.42432 10.3", "60481.37213 8.5", "60481.38526 8.5",
    "60482.87565 9.0", "60486.84758 12.3", "60489.92039 9.6", "60490.33236 16.2", "60490.35610 20.7",
    "60490.37355 19.5", "60490.46322 9.7", "60490.80318 16.1", "60491.42055 8.2", "60493.35841 9.3",
    "60493.86552 8.2", "60507.25991 8.6", "60511.25581 8.3", "60515.31156 8.4", "60522.76754 8.1",
    "60595.03707 9.3", "60595.08339 8.7", "60596.03567 10.8", "60596.62852 13.2", "60598.07967 16.6",
    "60599.06539 9.5", "60599.54440 11.8", "60600.57542 10.6", "60602.06475 9.3", "60603.07061 8.3",
    "60604.03069 8.6", "60605.02820 14.0", "60605.51662 13.4", "60607.59732 15.2", "60607.97031 14.1",
    "60608.51718 12.4", "60609.46890 17.4", "60609.47856 9.3", "60609.53795 16.7", "60610.01311 9.5",
    "60610.99158 8.9", "60611.06949 10.9", "60611.52817 15.4", "60612.53866 15.8", "60613.49597 15.8",
    "60613.53558 14.7", "60613.98894 16.9", "60614.00957 9.4", "60614.05788 8.4", "60614.06958 11.6",
    "60614.94965 9.2", "60615.97263 8.6", "60616.48338 9.4", "60617.06651 10.1", "60624.01366 10.9",
    "60631.01228 8.4", "60633.45407 10.5", "60636.97612 8.3", "60638.00570 10.7", "60640.95174 8.1",
    "60653.38578 13.6", "60660.92418 8.2", "60674.89779 8.2", "60684.82451 12.3", "60698.27965 10.2",
    "60700.72282 8.1", "60701.80062 10.8", "60703.78636 10.0", "60711.73458 8.8", "60711.75392 8.1",
    "60717.29961 8.8", "60725.77893 14.4", "60731.70538 8.2", "60734.69069 12.3", "60755.67248 11.8",
    "60757.12134 13.2", "60764.66931 8.5", "60765.09672 13.5", "60773.09874 8.0", "60775.61745 16.2",
    "60777.01825 15.4", "60777.50856 17.3", "60778.09841 10.9", "60780.51314 13.3", "60781.06638 11.7",
    "60791.47197 9.9", "60796.05967 8.5", "60796.53859 12.4", "60797.56447 8.0", "60798.46705 13.8",
    "60799.03698 11.2", "60799.45981 10.0", "60802.06409 12.9", "60803.04439 8.4", "60803.50714 15.2",
    "60805.53013 9.4", "60806.42566 13.8", "60806.49575 8.4", "60807.50646 8.8", "60808.45657 20.7",
    "60808.46208 10.0", "60808.50266 13.7", "60810.97946 12.1", "60813.00329 10.2", "60815.98688 17.0",
    "60817.96345 11.3", "60825.51190 10.8", "60827.43164 8.6", "60829.91870 9.2", "60830.41387 14.0",
    "60830.97249 12.3", "60833.45102 15.7", "60842.37668 9.7", "60854.86059 17.0", "60866.35446 15.7",
    "60867.81270 14.5", "60871.79783 10.6", "60879.34031 9.8", "60892.27159 9.8", "60896.24454 8.0",
    "60906.74239 11.1", "60945.09704 10.6", "60947.13154 14.4", "60949.08551 17.1", "60952.59980 10.4",
    "60953.57103 11.4", "60956.05694 9.8", "60958.54459 14.3", "60961.05698 20.9", "60961.63358 10.2",
    "60962.09928 12.4", "60962.54879 15.8", "60963.06541 22.6", "60971.60560 11.1", "60975.57843 8.6",
    "60979.50794 8.7", "60986.93720 10.0", "60996.99944 10.8", "61008.42769 11.1", "61011.96716 14.1",
    "61012.99213 9.7", "61022.89104 12.5", "61026.27752 8.2", "61028.94067 13.4", "61039.85693 16.0"
]
def utc_to_mjd(year, month, day):
    dt = datetime(year, month, day, 0, 0, 0, tzinfo=timezone.utc)
    return dt.timestamp() / 86400.0 + 40587.0
def mjd_to_utc(mjd):
    ts = (mjd - 40587.0) * 86400.0
    return datetime.fromtimestamp(ts, tz=timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
def collapse_bins(t_arr, width):
    bins = np.floor(t_arr / width).astype(int)
    return np.array([np.median(t_arr[bins == b]) for b in np.unique(bins)])
def eval_phase(x, P, q, model):
    if model == "const":
        return x / P
    if model == "quad":
        u = x / P
        return u - 0.5 * q * (u ** 2)
    if abs(q) < 1e-12:
        return x / P
    u = q * x / P
    if np.any(u <= -1.0):
        return None
    return np.log1p(u) / q
def phasor_metric(x, P, q, model, x_smin, x_smax):
    if P < P_MIN or P > P_MAX or q < Q_MIN or q > Q_MAX:
        return -1.0, 0.0
    if (P + q * x_smin <= 1e-12) or (P + q * x_smax <= 1e-12):
        return -1.0, 0.0
    phi = eval_phase(x, P, q, model)
    if phi is None:
        return -1.0, 0.0
    ang = 2.0 * np.pi * phi
    c = float(np.mean(np.cos(ang)))
    s = float(np.mean(np.sin(ang)))
    return float(np.hypot(c, s)), float(np.arctan2(s, c))
def fit_all_models(t_train, span_bounds, dP=0.2, dq=0.002):
    x_tr = t_train - TREF
    x_smin, x_smax = span_bounds
    p_grid = np.linspace(P_MIN, P_MAX, int(round((P_MAX - P_MIN) / dP)) + 1)
    q_grid = np.linspace(Q_MIN, Q_MAX, int(round((Q_MAX - Q_MIN) / dq)) + 1)
    out = {}
    r_1d = np.array([phasor_metric(x_tr, p, 0.0, "const", x_smin, x_smax)[0] for p in p_grid])
    pks_1d = [
        p_grid[i] for i in range(len(p_grid))
        if (i == 0 or r_1d[i] >= r_1d[i - 1]) and (i == len(p_grid) - 1 or r_1d[i] >= r_1d[i + 1])
    ]
    pks_1d.sort(key=lambda p: phasor_metric(x_tr, p, 0.0, "const", x_smin, x_smax)[0], reverse=True)
    ref_1d = [
        (float(r_1d[0]), P_MIN, 0.0, phasor_metric(x_tr, P_MIN, 0.0, "const", x_smin, x_smax)[1]),
        (float(r_1d[-1]), P_MAX, 0.0, phasor_metric(x_tr, P_MAX, 0.0, "const", x_smin, x_smax)[1])
    ]
    for p0 in pks_1d[:12]:
        lo = max(P_MIN, p0 - 2.0 * dP)
        hi = min(P_MAX, p0 + 2.0 * dP)
        res = minimize_scalar(
            lambda pv: -phasor_metric(x_tr, float(pv), 0.0, "const", x_smin, x_smax)[0],
            bounds=(lo, hi), method="bounded", options={"xatol": 1e-12}
        )
        po = float(np.clip(res.x, P_MIN, P_MAX))
        ro, muo = phasor_metric(x_tr, po, 0.0, "const", x_smin, x_smax)
        if not any(abs(po - rp) < 0.05 for _, rp, _, _ in ref_1d):
            ref_1d.append((ro, po, 0.0, muo))
    ref_1d.sort(reverse=True)
    out["const"] = ref_1d
    pp, qq = np.meshgrid(p_grid, q_grid, indexing="ij")
    valid = (pp + qq * x_smin > 1e-12) & (pp + qq * x_smax > 1e-12)
    for model in ("quad", "exact"):
        r_mat = np.full(pp.shape, -1.0)
        for jq, qv in enumerate(q_grid):
            vm = valid[:, jq]
            if not np.any(vm):
                continue
            ps = p_grid[vm][:, None]
            xs = x_tr[None, :]
            if model == "quad":
                u = xs / ps
                phi = u - 0.5 * qv * (u ** 2)
            else:
                phi = (xs / ps) if abs(qv) < 1e-12 else (np.log1p(qv * xs / ps) / qv)
            ang = 2.0 * np.pi * phi
            r_mat[vm, jq] = np.hypot(np.mean(np.cos(ang), axis=1), np.mean(np.sin(ang), axis=1))
        pad = np.pad(r_mat, 1, mode="constant", constant_values=-2.0)
        is_pk = r_mat > 0.0
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                if di != 0 or dj != 0:
                    is_pk &= (r_mat >= pad[1 + di:1 + di + r_mat.shape[0], 1 + dj:1 + dj + r_mat.shape[1]])
        pi_idx, qi_idx = np.where(is_pk)
        cands = sorted([(r_mat[i, j], p_grid[i], q_grid[j]) for i, j in zip(pi_idx, qi_idx)], reverse=True)
        neg_pks = sorted([(r_mat[i, j], p_grid[i], q_grid[j]) for i, j in zip(pi_idx, qi_idx) if q_grid[j] < -0.005], reverse=True)
        fb = np.unravel_index(int(np.argmax(r_mat)), r_mat.shape)
        seeds = [(r_mat[fb], p_grid[fb[0]], q_grid[fb[1]])] + cands[:25] + neg_pks[:10]
        def obj_fn(z):
            rv, _ = phasor_metric(x_tr, float(z[0]), float(z[1]), model, x_smin, x_smax)
            return -rv if rv >= 0.0 else 1.0
        ref_2d = []
        for _, p0, q0 in seeds:
            q_hi = -1e-4 if q0 < -0.005 else Q_MAX
            bnds = [(P_MIN, P_MAX), (Q_MIN, q_hi)]
            r1 = minimize(obj_fn, [p0, q0], method="L-BFGS-B", bounds=bnds, options={"ftol": 1e-15, "gtol": 1e-13})
            if q0 >= -0.005:
                r0 = minimize(obj_fn, [p0, q0], method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-14, "maxiter": 3000})
                r2 = minimize(obj_fn, np.clip(r0.x, [P_MIN, Q_MIN], [P_MAX, Q_MAX]), method="L-BFGS-B", bounds=bnds, options={"ftol": 1e-15, "gtol": 1e-13})
                zo = r2.x if r2.fun <= r1.fun else r1.x
            else:
                zo = r1.x
            po = float(np.clip(zo[0], P_MIN, P_MAX))
            qo = float(np.clip(zo[1], Q_MIN, q_hi))
            ro, muo = phasor_metric(x_tr, po, qo, model, x_smin, x_smax)
            if ro > 0.0 and not any(abs(po - rp) < 0.05 and abs(qo - rq) < 0.0005 for _, rp, rq, _ in ref_2d):
                ref_2d.append((ro, po, qo, muo))
        ref_2d.sort(reverse=True)
        out[model] = ref_2d
    return out
def run_cv_and_report(label, t_arr, folds):
    sb = (float(np.min(t_arr - TREF)), float(np.max(t_arr - TREF)))
    full_fit = fit_all_models(t_arr, sb, dP=0.2, dq=0.002)
    print(f"=== DATASET: {label} (N={len(t_arr)}) ===")
    for m in ("const", "quad", "exact"):
        ro, po, qo, muo = full_fit[m][0]
        z12 = 2.0 * len(t_arr) * (ro ** 2)
        pk_cyc = (muo / (2.0 * np.pi)) % 1.0
        sec = full_fit[m][1] if len(full_fit[m]) > 1 else (0.0, 0.0, 0.0, 0.0)
        neg_list = [item for item in full_fit[m] if item[2] < -0.001]
        neg_best = neg_list[0] if neg_list else (0.0, 0.0, 0.0, 0.0)
        print(f"  Full {m:5s}: R={ro:.6f}, Z12={z12:6.3f}, P={po:9.5f}, q={qo:+9.6f}, phi0={pk_cyc:.5f} | 2nd=(R={sec[0]:.4f},P={sec[1]:.2f},q={sec[2]:+.4f}) | best_neg_q=(R={neg_best[0]:.4f},P={neg_best[1]:.2f},q={neg_best[2]:+.4f})")
    scores = {"const": [], "quad": [], "exact": []}
    tie_opp = False
    empty_fold = False
    for fname, b0, b1 in folds:
        m_te = (t_arr >= b0) & (t_arr < b1)
        t_te = t_arr[m_te]
        t_tr = t_arr[~m_te]
        if len(t_te) == 0:
            empty_fold = True
            continue
        f_fit = fit_all_models(t_tr, sb, dP=0.2, dq=0.002)
        parts = [f"  Fold {fname} (n={len(t_te):2d}):"]
        for m in ("const", "quad", "exact"):
            ro, po, qo, muo = f_fit[m][0]
            if m != "const":
                opp = [it[0] for it in f_fit[m] if it[2] * qo < 0.0]
                if opp and abs(ro - max(opp)) < 1e-9:
                    tie_opp = True
            phi_te = eval_phase(t_te - TREF, po, qo, m)
            sc = float(np.mean(np.cos(2.0 * np.pi * phi_te - muo)))
            scores[m].append(sc)
            parts.append(f"{m}(P={po:7.3f},q={qo:+.5f},Rtr={ro:.4f},cos={sc:+.5f})")
        print(" ".join(parts))
    means = {m: float(np.mean(scores[m])) for m in ("const", "quad", "exact")}
    print(f"  4-Fold Mean Cosine: const={means['const']:+.6f}, quad={means['quad']:+.6f}, exact={means['exact']:+.6f}")
    return full_fit, means, empty_fold, tie_opp
def main():
    raw_text = "\n".join(RAW_ROWS) + "\n"
    raw_bytes = raw_text.encode("utf-8")
    digest = hashlib.sha256(raw_bytes).hexdigest()
    print(f"Input bytes={len(raw_bytes)}, lines={len(RAW_ROWS)}, SHA256={digest}")
    assert digest == EXPECTED_SHA256, "Input SHA256 mismatch"
    mjds_all = np.array([float(r.split()[0]) for r in RAW_ROWS])
    mjds_main = mjds_all[1:]
    mjds_daily = collapse_bins(mjds_main, 1.0)
    mjds_3d = collapse_bins(mjds_main, 3.0)
    mjds_15d = collapse_bins(mjds_main, 15.0)
    mjds_b1_daily = collapse_bins(mjds_all, 1.0)
    folds = [
        ("2024H1", utc_to_mjd(2024, 1, 1), utc_to_mjd(2024, 7, 1)),
        ("2024H2", utc_to_mjd(2024, 7, 1), utc_to_mjd(2025, 1, 1)),
        ("2025H1", utc_to_mjd(2025, 1, 1), utc_to_mjd(2025, 7, 1)),
        ("2025H2", utc_to_mjd(2025, 7, 1), utc_to_mjd(2026, 1, 1)),
    ]
    f_raw, m_raw, emp_r, tie_r = run_cv_and_report("Uncollapsed_B2_B155", mjds_main, folds)
    f_day, m_day, emp_d, tie_d = run_cv_and_report("Daily_Collapsed_B2_B155", mjds_daily, folds)
    sb_raw = (float(np.min(mjds_main - TREF)), float(np.max(mjds_main - TREF)))
    fine_raw = fit_all_models(mjds_main, sb_raw, dP=0.05, dq=0.0005)
    dp_chk = abs(f_raw["exact"][0][1] - fine_raw["exact"][0][1])
    dq_chk = abs(f_raw["exact"][0][2] - fine_raw["exact"][0][2])
    print(f"Grid encryption check (0.2/0.002 vs 0.05/0.0005) exact: dP={dp_chk:.2e}, dq={dq_chk:.2e}")
    run_cv_and_report("Sensitivity_3Day_Collapsed_B2_B155", mjds_3d, folds)
    run_cv_and_report("Sensitivity_With_B1_Uncollapsed", mjds_all, folds)
    run_cv_and_report("Sensitivity_With_B1_Daily", mjds_b1_daily, folds)
    run_cv_and_report("Counterexample_15Day_Collapsed_B2_B155", mjds_15d, folds)
    x_b1 = float(mjds_all[0] - TREF)
    p_b1_raw = f_raw["exact"][0][1] + f_raw["exact"][0][2] * x_b1
    p_b1_day = f_day["exact"][0][1] + f_day["exact"][0][2] * x_b1
    print(f"Extrapolated P_inst at B1 (MJD 59752.30110): raw_exact={p_b1_raw:.3f} d, daily_exact={p_b1_day:.3f} d")
    if emp_r or emp_d or tie_r or tie_d:
        verdict = "INCONCLUSIVE"
    elif (f_raw["exact"][0][2] <= 0.0) or (f_day["exact"][0][2] <= 0.0) or (m_raw["exact"] <= m_raw["const"]) or (m_day["exact"] <= m_day["const"]):
        verdict = "REFUTED"
    else:
        verdict = "NOT_REFUTED_INTERNAL_PREFROZEN_SUPPORTED"
    print(f"PRE-FROZEN HYPOTHESIS VERDICT: {verdict}")
    print("=== 2027 PREDICTED PEAKS AND DIVERGENCE WINDOWS ===")
    for tag, fit_obj in (("Uncollapsed", f_raw), ("Daily", f_day)):
        _, pc, _, muc = fit_obj["const"][0]
        _, pe, qe, mue = fit_obj["exact"][0]
        _, pq, qq, _ = fit_obj["quad"][0]
        phic = (muc / (2.0 * np.pi)) % 1.0
        phie = (mue / (2.0 * np.pi)) % 1.0
        mjd_turn = TREF + pq / qq
        print(f"  {tag} quad stationary-phase horizon (dphi/dt=0): MJD {mjd_turn:.2f} ({mjd_to_utc(mjd_turn)})")
        for n in range(2, 6):
            tc = TREF + (phic + n) * pc
            if 61406.0 <= tc < 61771.0:
                print(f"  {tag} const 2027 peak (n={n}): MJD {tc:.2f} ({mjd_to_utc(tc)})")
        for n in range(2, 5):
            te = TREF + (pe / qe) * np.expm1(qe * (phie + n))
            if 61406.0 <= te < 61771.0:
                p_inst = pe + qe * (te - TREF)
                print(f"  {tag} exact 2027 peak (n={n}): MJD {te:.2f} ({mjd_to_utc(te)}), P_inst={p_inst:.1f} d")
        tg = np.linspace(61406.0, 61771.0, 3651)
        xg = tg - TREF
        cc = np.cos(2.0 * np.pi * (xg / pc - phic))
        ce = np.cos(2.0 * np.pi * (np.log1p(qe * xg / pe) / qe - phie))
        dc = ce - cc
        for mode_lbl, mask in (("Exact>>Const (dcos>=1)", dc >= 1.0), ("Const>>Exact (dcos<=-1)", dc <= -1.0)):
            idx = np.where(mask)[0]
            if len(idx) > 0:
                splits = np.where(np.diff(idx) > 1)[0] + 1
                for run in np.split(idx, splits):
                    print(f"  {tag} 2027 window {mode_lbl}: MJD {tg[run[0]]:.1f}..{tg[run[-1]]:.1f} ({mjd_to_utc(tg[run[0]])[:10]} to {mjd_to_utc(tg[run[-1]])[:10]})")
if __name__ == "__main__":
    main()
