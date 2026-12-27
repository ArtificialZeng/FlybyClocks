#!/usr/bin/env python3
"""
Standalone offline verification program for Research PX03 / 01:
Fixed-direction apsidal clustering tests (mu = 67 deg and 126 deg from SCT25)
on four newly precovered Vera C. Rubin Observatory (X05) extreme TNOs.
Dependencies: Python 3 standard library only (math).
"""

import math


FROZEN_OBJECTS = [
    ("2025_LJ2", 186.47589, 0.80478, 36.40334, 22.2555, 148.8461, 195.7243, 358.1802, 61000.0, 60831.320839),
    ("2026_EH143", 222.19592, 0.84657, 34.09193, 18.5943, 183.6829, 77.8891, 358.0433, 61000.0, 61100.365806),
    ("2026_BT17", 236.359751907, 0.821288085, 42.24030391, 24.35217037, 204.02572045, 288.39742213, 1.60560695, 61151.09854, 61057.35048615),
    ("2026_HZ21", 484.5766096, 0.9032918, 46.8625281, 23.1079281, 223.510392, 8.829972, 0.070102, 61200.0, 61151.27135444),
]

ARCHIVAL_DT_DAYS = {
    "2025_LJ2": -1473.0,
    "2026_EH143": -2550.0,
    "2026_BT17": 57071.03381 - 61057.35048615,
    "2026_HZ21": -4381.0,
}

EXCLUDED_REPORT_OBJECT = ("2026_EV140", 45.20121)
EXCLUDED_SCT26_OBJECTS = ("2017_OF201", "2021_RR205", "2023_KQ14", "2024_FX26")

K_GAUSS = 0.01720209895
GM_SUN = K_GAUSS * K_GAUSS
GM_SSB = GM_SUN * 1.001341436


def bessel_i0(x):
    ax = abs(x)
    half_x2 = 0.25 * ax * ax
    term = 1.0
    total = 1.0
    m = 1
    while m < 250:
        term = term * half_x2 / (m * m)
        total += term
        if term <= 1e-17 * total:
            break
        m += 1
    return total


def bessel_i1(x):
    ax = abs(x)
    if ax == 0.0:
        return 0.0
    half_x = 0.5 * ax
    half_x2 = half_x * half_x
    term = half_x
    total = term
    m = 1
    while m < 250:
        term = term * half_x2 / (m * (m + 1))
        total += term
        if term <= 1e-17 * total:
            break
        m += 1
    return total if x >= 0.0 else -total


def bisect_root(fn, lo, hi, tol=1e-14, max_iter=200):
    flo = fn(lo)
    fhi = fn(hi)
    if flo == 0.0:
        return lo
    if fhi == 0.0:
        return hi
    if flo * fhi > 0.0:
        raise ValueError("Root not bracketed")
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        fmid = fn(mid)
        if abs(fmid) <= tol or 0.5 * (hi - lo) <= tol:
            return mid
        if flo * fmid <= 0.0:
            hi = mid
            fhi = fmid
        else:
            lo = mid
            flo = fmid
    return 0.5 * (lo + hi)


def simpson_integrate(fn, a, b, n=1000):
    h = (b - a) / float(n)
    total = fn(a) + fn(b)
    for idx in range(1, n):
        weight = 4.0 if (idx % 2 == 1) else 2.0
        total += weight * fn(a + idx * h)
    return total * h / 3.0


def wrap_signed_deg(angle_deg):
    return (angle_deg + 180.0) % 360.0 - 180.0


def solve_kepler_signed(m_deg, ecc):
    m_wrapped_deg = wrap_signed_deg(m_deg)
    m_rad = math.radians(m_wrapped_deg)
    ecc_anom = m_rad
    for _ in range(60):
        f_val = ecc_anom - ecc * math.sin(ecc_anom) - m_rad
        fp_val = 1.0 - ecc * math.cos(ecc_anom)
        delta = -f_val / fp_val
        ecc_anom += delta
        if abs(delta) < 1e-15:
            break
    y_val = math.sqrt(1.0 + ecc) * math.sin(0.5 * ecc_anom)
    x_val = math.sqrt(1.0 - ecc) * math.cos(0.5 * ecc_anom)
    nu_rad = 2.0 * math.atan2(y_val, x_val)
    return m_wrapped_deg, math.degrees(ecc_anom), math.degrees(nu_rad)


def unconditional_item_score(varpi_deg, mu_deg, k_val):
    return k_val * math.cos(math.radians(varpi_deg - mu_deg)) - math.log(bessel_i0(k_val))


def conditional_object_eval(obj, mu_deg, k_val, gm_val, tdb_utc_days=0.0, epoch_shift_days=0.0):
    name, a_au, ecc, q_au, inc_deg, om_node, arg_peri, m0_deg, ep_mjd, x05_mjd = obj
    dt_days = (x05_mjd + tdb_utc_days) - (ep_mjd + epoch_shift_days)
    mean_motion_deg = math.degrees(math.sqrt(gm_val / (a_au ** 3)))
    m_prop_deg = m0_deg + mean_motion_deg * dt_days
    m_wrap_deg, e_deg, nu_deg = solve_kepler_signed(m_prop_deg, ecc)
    r_au = a_au * (1.0 - ecc * math.cos(math.radians(e_deg)))
    varpi_deg = (om_node + arg_peri) % 360.0
    varpi_refl_deg = (varpi_deg + 2.0 * nu_deg) % 360.0
    f_act = math.exp(k_val * math.cos(math.radians(varpi_deg - mu_deg)))
    f_ref = math.exp(k_val * math.cos(math.radians(varpi_refl_deg - mu_deg)))
    branch_ratio = 2.0 * f_act / (f_act + f_ref)
    cond_log_score = math.log(branch_ratio)
    return {
        "name": name,
        "dt_days": dt_days,
        "n_deg_day": mean_motion_deg,
        "m_deg": m_wrap_deg,
        "nu_deg": nu_deg,
        "r_au": r_au,
        "varpi_deg": varpi_deg,
        "varpi_refl_deg": varpi_refl_deg,
        "ratio": branch_ratio,
        "log_score": cond_log_score,
    }


def sequential_martingale_step(prev_log_s, varpi_deg, mu_deg, k_val=1.0, nu_deg=None):
    if nu_deg is None:
        inc = unconditional_item_score(varpi_deg, mu_deg, k_val)
    else:
        f_act = math.exp(k_val * math.cos(math.radians(varpi_deg - mu_deg)))
        f_ref = math.exp(k_val * math.cos(math.radians(varpi_deg + 2.0 * nu_deg - mu_deg)))
        inc = math.log(2.0 * f_act / (f_act + f_ref))
    new_log_s = prev_log_s + inc
    return new_log_s, math.exp(new_log_s), inc


def main():
    print("RESEARCH PX03 / 01 - OFFLINE VERIFICATION OUTPUT")
    print("=" * 72)
    print(f"Excluded low-a object: {EXCLUDED_REPORT_OBJECT[0]} (a = {EXCLUDED_REPORT_OBJECT[1]:.5f} AU <= 160 AU)")
    print("Excluded prior SCT26 additions: " + ", ".join(EXCLUDED_SCT26_OBJECTS))
    print("")

    varpis = []
    print("1. FROZEN BARYCENTRIC INPUTS AND DERIVED VARPI")
    for obj in FROZEN_OBJECTS:
        name, a_au, ecc, q_au, inc_deg, om_node, arg_peri, m0_deg, ep_mjd, x05_mjd = obj
        varpi_deg = (om_node + arg_peri) % 360.0
        varpis.append(varpi_deg)
        q_calc = a_au * (1.0 - ecc)
        print(
            f"  {name:10s} | a={a_au:11.6f} AU | e={ecc:.7f} | q={q_au:9.6f} AU "
            f"(q-a(1-e)={q_au - q_calc:+.2e}) | varpi={varpi_deg:11.6f} deg"
        )

    subsets = [
        ("All_4 (a > 160 AU)", [0, 1, 2, 3]),
        ("High_q (q >= 40 AU)", [2, 3]),
    ]
    centers = [67.0, 126.0]
    k_main = 1.0
    log_i0_1 = math.log(bessel_i0(k_main))

    print("")
    print(f"2. PRIMARY UNCONDITIONAL SCORES (k = 1.0, log I0(1) = {log_i0_1:.12f})")
    primary_scores = {}
    for sub_label, idxs in subsets:
        for mu_deg in centers:
            total = 0.0
            print(f"  ({sub_label} | mu = {mu_deg:5.1f} deg)")
            for idx in idxs:
                name = FROZEN_OBJECTS[idx][0]
                v_deg = varpis[idx]
                diff_deg = wrap_signed_deg(v_deg - mu_deg)
                cos_val = math.cos(math.radians(diff_deg))
                item_s = unconditional_item_score(v_deg, mu_deg, k_main)
                total += item_s
                print(
                    f"    {name:10s}: varpi-mu={diff_deg:+10.5f} deg | "
                    f"cos={cos_val:+12.9f} | contrib={item_s:+12.9f}"
                )
            primary_scores[(sub_label, mu_deg)] = total
            print(f"    TOTAL SCORE = {total:+12.9f}")

    any_non_negative = any(val >= 0.0 for val in primary_scores.values())
    verdict = "REFUTED" if any_non_negative else "SUPPORTED"
    print("")
    print(f"  FROZEN HYPOTHESIS VERDICT: {verdict} (any primary score >= 0 refutes joint hypothesis)")

    print("")
    print("3. POSITIVE CONCENTRATION k > 0 SIGN-CHANGE INTERVALS")
    for sub_label, idxs in subsets:
        n_sub = len(idxs)
        for mu_deg in centers:
            sum_cos = sum(math.cos(math.radians(varpis[i] - mu_deg)) for i in idxs)
            mean_cos = sum_cos / float(n_sub)
            if mean_cos <= 0.0:
                print(
                    f"  {sub_label:20s} | mu={mu_deg:5.1f} deg: mean_cos={mean_cos:+.9f} <= 0 "
                    "-> S(k) < 0 for ALL k in (0, +inf); no sign change."
                )
            else:
                k_max = bisect_root(lambda kv: bessel_i1(kv) / bessel_i0(kv) - mean_cos, 1e-12, 50.0)
                s_max = k_max * sum_cos - n_sub * math.log(bessel_i0(k_max))
                k_zero = bisect_root(
                    lambda kv: kv * sum_cos - n_sub * math.log(bessel_i0(kv)),
                    k_max,
                    50.0,
                )
                print(
                    f"  {sub_label:20s} | mu={mu_deg:5.1f} deg: mean_cos={mean_cos:+.9f} > 0 "
                    f"-> k_max={k_max:.9f} (S_max={s_max:+.9f}); "
                    f"S(k) > 0 on (0, {k_zero:.9f}), S({k_zero:.9f}) = 0, S(k) < 0 on ({k_zero:.9f}, +inf)."
                )

    print("")
    print("4. LEAVE-ONE-OUT SENSITIVITY (k = 1.0)")
    for sub_label, idxs in subsets:
        for mu_deg in centers:
            parts = []
            for drop_idx in idxs:
                rem_score = sum(
                    unconditional_item_score(varpis[i], mu_deg, k_main)
                    for i in idxs
                    if i != drop_idx
                )
                parts.append(f"drop {FROZEN_OBJECTS[drop_idx][0]}:{rem_score:+.6f}")
            print(f"  {sub_label:20s} | mu={mu_deg:5.1f} deg -> " + ", ".join(parts))

    print("")
    print("5. INDEPENDENT VARPI PERTURBATION BOUNDS (+/-1 deg, +/-3 deg) AND CRITICAL ANGLE")
    for sub_label, idxs in subsets:
        for mu_deg in centers:
            def bounds_for_eps(eps_deg):
                lo_sum = 0.0
                hi_sum = 0.0
                for idx in idxs:
                    d_deg = wrap_signed_deg(varpis[idx] - mu_deg)
                    cands = [d_deg - eps_deg, d_deg + eps_deg]
                    for crit in (-180.0, 0.0, 180.0):
                        if d_deg - eps_deg <= crit <= d_deg + eps_deg:
                            cands.append(crit)
                    scores = [math.cos(math.radians(c)) - log_i0_1 for c in cands]
                    lo_sum += min(scores)
                    hi_sum += max(scores)
                return lo_sum, hi_sum

            b1_lo, b1_hi = bounds_for_eps(1.0)
            b3_lo, b3_hi = bounds_for_eps(3.0)
            nom_s = primary_scores[(sub_label, mu_deg)]
            if nom_s < 0.0:
                eps_crit = bisect_root(lambda e_val: bounds_for_eps(e_val)[1], 0.0, 180.0)
            else:
                eps_crit = bisect_root(lambda e_val: bounds_for_eps(e_val)[0], 0.0, 180.0)
            print(
                f"  {sub_label:20s} | mu={mu_deg:5.1f} deg | "
                f"+/-1 deg:({b1_lo:+.6f}, {b1_hi:+.6f}) | "
                f"+/-3 deg:({b3_lo:+.6f}, {b3_hi:+.6f}) | crit_shift=+/-{eps_crit:.4f} deg"
            )

    hz21_mpec_varpi = 223.524 + 7.556
    print("")
    print(f"  Parallel 1-opp MPEC 2026-U79 check for 2026_HZ21 (helio varpi = {hz21_mpec_varpi:.3f} deg):")
    for mu_deg in centers:
        delta_hz = unconditional_item_score(hz21_mpec_varpi, mu_deg, k_main) - unconditional_item_score(varpis[3], mu_deg, k_main)
        s4_alt = primary_scores[("All_4 (a > 160 AU)", mu_deg)] + delta_hz
        s2_alt = primary_scores[("High_q (q >= 40 AU)", mu_deg)] + delta_hz
        print(f"    mu={mu_deg:5.1f} deg -> All_4={s4_alt:+.9f}, High_q={s2_alt:+.9f}")

    print("")
    print("6. CONDITIONAL 2D REFLECTION TEST AT mu = 126.0 deg, k = 1.0 (EARLIEST X05)")
    cond_rows = [conditional_object_eval(obj, 126.0, 1.0, GM_SSB) for obj in FROZEN_OBJECTS]
    for row in cond_rows:
        print(
            f"  {row['name']:10s} | dt={row['dt_days']:+8.3f} d | M={row['m_deg']:+9.5f} deg | "
            f"nu={row['nu_deg']:+9.5f} deg | r={row['r_au']:7.4f} AU | "
            f"varpi'={row['varpi_refl_deg']:8.4f} deg | 2f/(f+f')={row['ratio']:.6f} | "
            f"log_score={row['log_score']:+.9f}"
        )
    cond_all4 = sum(r["log_score"] for r in cond_rows)
    cond_hq2 = cond_rows[2]["log_score"] + cond_rows[3]["log_score"]
    print(f"  CONDITIONAL TOTAL All_4  (GM_SSB, nominal) = {cond_all4:+.9f} (LR = {math.exp(cond_all4):.9f})")
    print(f"  CONDITIONAL TOTAL High_q (GM_SSB, nominal) = {cond_hq2:+.9f} (LR = {math.exp(cond_hq2):.9f})")

    cond_sun = [conditional_object_eval(obj, 126.0, 1.0, GM_SUN) for obj in FROZEN_OBJECTS]
    cond_tdb = [conditional_object_eval(obj, 126.0, 1.0, GM_SSB, 69.184 / 86400.0) for obj in FROZEN_OBJECTS]
    print(
        f"  GM_Sun comparison: All_4={sum(r['log_score'] for r in cond_sun):+.9f}, "
        f"High_q={cond_sun[2]['log_score'] + cond_sun[3]['log_score']:+.9f}"
    )
    print(
        f"  TDB-UTC (+69.184s): All_4={sum(r['log_score'] for r in cond_tdb):+.9f}, "
        f"High_q={cond_tdb[2]['log_score'] + cond_tdb[3]['log_score']:+.9f}"
    )
    for shift in (-365.0, 365.0):
        bt_shift = conditional_object_eval(FROZEN_OBJECTS[2], 126.0, 1.0, GM_SSB, 0.0, shift)
        s4_sh = cond_rows[0]["log_score"] + cond_rows[1]["log_score"] + bt_shift["log_score"] + cond_rows[3]["log_score"]
        s2_sh = bt_shift["log_score"] + cond_rows[3]["log_score"]
        print(f"  2026_BT17 epoch {shift:+6.1f} d: BT17={bt_shift['log_score']:+.9f}, All_4={s4_sh:+.9f}, High_q={s2_sh:+.9f}")

    print("")
    print("7. BACKWARD ARCHIVAL PRECOVERY FLUX ASYMMETRY (ACTUAL vs REFLECTED BRANCH)")
    for idx, obj in enumerate(FROZEN_OBJECTS):
        name, a_au, ecc = obj[0], obj[1], obj[2]
        row = cond_rows[idx]
        dt_arch = ARCHIVAL_DT_DAYS[name]
        _, e_act_arch, _ = solve_kepler_signed(row["m_deg"] + row["n_deg_day"] * dt_arch, ecc)
        _, e_ref_arch, _ = solve_kepler_signed(-row["m_deg"] + row["n_deg_day"] * dt_arch, ecc)
        r_act_arch = a_au * (1.0 - ecc * math.cos(math.radians(e_act_arch)))
        r_ref_arch = a_au * (1.0 - ecc * math.cos(math.radians(e_ref_arch)))
        dmag = 10.0 * math.log10(r_ref_arch / r_act_arch)
        print(
            f"  {name:10s} | dt_arch={dt_arch / 365.25:+6.2f} yr | "
            f"r_act={r_act_arch:6.3f} AU vs r_refl={r_ref_arch:6.3f} AU | "
            f"m_refl - m_act = {dmag:+.4f} mag"
        )

    print("")
    print("8. MINIMUM SELECTION PREFERENCE AND MISSING-OBJECT THRESHOLDS TO FLIP (k = 1.0)")
    i0_1 = bessel_i0(1.0)
    max_pos_item = 1.0 - log_i0_1
    for sub_label, idxs in subsets:
        n_sub = len(idxs)
        for mu_deg in centers:
            s_nom = primary_scores[(sub_label, mu_deg)]
            b_target = math.exp(s_nom / float(n_sub))
            alpha_cut = math.acos(math.log(b_target * i0_1))
            g_int = simpson_integrate(lambda u: math.exp(math.cos(u)) / i0_1, 0.0, alpha_cut, 1000)
            if s_nom < 0.0:
                gamma_min = (g_int - alpha_cut * b_target) / ((math.pi - alpha_cut) * b_target - (math.pi - g_int))
                ksel_min = bisect_root(lambda ks: bessel_i0(abs(1.0 - ks)) / (i0_1 * bessel_i0(ks)) - b_target, 0.0, 30.0)
                m_min = math.ceil(abs(s_nom) / max_pos_item)
                mode = f"rescue (<0 -> >=0): gamma_min={gamma_min:.4f}, k_sel_anti={ksel_min:.4f}, m_min_aligned={m_min}"
            else:
                gamma_min = ((math.pi - alpha_cut) * b_target - (math.pi - g_int)) / (g_int - alpha_cut * b_target)
                ksel_min = bisect_root(lambda ks: bessel_i0(1.0 + ks) / (i0_1 * bessel_i0(ks)) - b_target, 0.0, 30.0)
                cos_thresh = log_i0_1 - s_nom
                ang_thresh = math.degrees(math.acos(cos_thresh))
                mode = f"erase (>0 -> <=0): gamma_min={gamma_min:.4f}, k_sel_aligned={ksel_min:.4f}, m_min=1 (|varpi-mu|>={ang_thresh:.2f} deg)"
            print(f"  {sub_label:20s} | mu={mu_deg:5.1f} deg -> {mode}")

    print("")
    print("9. SEQUENTIAL ANYTIME-VALID MARTINGALE TRACE (mu = 126.0 deg, k = 1.0)")
    log_s_u = 0.0
    log_s_c = 0.0
    for idx, row in enumerate(cond_rows, 1):
        log_s_u, e_u, _ = sequential_martingale_step(log_s_u, row["varpi_deg"], 126.0, 1.0, None)
        log_s_c, e_c, _ = sequential_martingale_step(log_s_c, row["varpi_deg"], 126.0, 1.0, row["nu_deg"])
        print(
            f"  Step {idx} (+{row['name']:10s}): "
            f"S_uncond={log_s_u:+.6f} (E_u={e_u:.6f}) | "
            f"S_cond={log_s_c:+.6f} (E_c={e_c:.6f})"
        )


if __name__ == "__main__":
    main()
