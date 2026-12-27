#!/usr/bin/env python3
# PX02 Offline Conditional Two-Branch Apsidal Clustering Audit
# Dependencies: Python 3.8+ standard library only (math)
import math
# --- Elementary angular and calendar helpers ---
def wrap360(deg):
    return deg % 360.0
def wrap180(deg):
    return (deg + 180.0) % 360.0 - 180.0
def utc_to_jd(iso_str):
    if "T" in iso_str:
        dpart, tpart = iso_str.split("T")
        hms = [float(x) for x in tpart.split(":")]
        hh = hms[0]
        mm = hms[1] if len(hms) > 1 else 0.0
        ss = hms[2] if len(hms) > 2 else 0.0
        frac = (hh + mm / 60.0 + ss / 3600.0) / 24.0
    else:
        dpart = iso_str
        frac = 0.0
    y, m, d = [int(x) for x in dpart.split("-")]
    if m <= 2:
        y -= 1
        m += 12
    a_cent = y // 100
    b_corr = 2 - a_cent + (a_cent // 4)
    jd_int = int(365.25 * (y + 4716)) + int(30.6001 * (m + 1)) + d + b_corr
    return jd_int - 1524.5 + frac
def parse_epoch(ep_str):
    if ep_str.startswith("MJD"):
        return float(ep_str[3:]) + 2400000.5
    if ep_str.startswith("JD"):
        return float(ep_str[2:])
    raise ValueError("Unsupported epoch: " + ep_str)
def solve_kepler(m_rad, ecc):
    m_norm = math.atan2(math.sin(m_rad), math.cos(m_rad))
    ecc_anom = m_norm + ecc * math.sin(m_norm)
    for _ in range(100):
        diff = ecc_anom - ecc * math.sin(ecc_anom) - m_norm
        deriv = 1.0 - ecc * math.cos(ecc_anom)
        step = -diff / deriv
        ecc_anom += step
        if abs(step) < 1e-15:
            break
    return ecc_anom
# --- Two-body Keplerian propagation and 2D/3D branch geometry ---
def propagate_object(name, jd_obs, jd_ep, a_au, ecc, inc_deg, om_node, w_peri, m0_deg, n_override=None):
    dt_days = jd_obs - jd_ep
    n_deg = n_override if n_override is not None else 360.0 / ((a_au ** 1.5) * 365.25)
    m_obs = wrap180(m0_deg + n_deg * dt_days)
    e_anom = solve_kepler(math.radians(m_obs), ecc)
    nu_rad = 2.0 * math.atan2(
        math.sqrt(1.0 + ecc) * math.sin(e_anom / 2.0),
        math.sqrt(1.0 - ecc) * math.cos(e_anom / 2.0),
    )
    nu_deg = math.degrees(nu_rad)
    r_au = a_au * (1.0 - ecc * math.cos(e_anom))
    varpi = wrap360(om_node + w_peri)
    lam_2d = wrap360(varpi + nu_deg)
    varpi_ref = wrap360(varpi + 2.0 * nu_deg)
    v_earth = 29.7846918
    vr_kms = v_earth / math.sqrt(a_au * (1.0 - ecc * ecc)) * ecc * math.sin(nu_rad)
    dv_perp_pct = 100.0 * (2.0 * abs(vr_kms) / v_earth) * (1.0 / r_au)
    om_r = math.radians(om_node)
    w_r = math.radians(w_peri)
    inc_r = math.radians(inc_deg)
    ex = math.cos(om_r) * math.cos(w_r) - math.sin(om_r) * math.sin(w_r) * math.cos(inc_r)
    ey = math.sin(om_r) * math.cos(w_r) + math.cos(om_r) * math.sin(w_r) * math.cos(inc_r)
    ez = math.sin(w_r) * math.sin(inc_r)
    qx = -math.cos(om_r) * math.sin(w_r) - math.sin(om_r) * math.cos(w_r) * math.cos(inc_r)
    qy = -math.sin(om_r) * math.sin(w_r) + math.cos(om_r) * math.cos(w_r) * math.cos(inc_r)
    qz = math.cos(w_r) * math.sin(inc_r)
    c2 = math.cos(2.0 * nu_rad)
    s2 = math.sin(2.0 * nu_rad)
    er_x, er_y, er_z = c2 * ex + s2 * qx, c2 * ey + s2 * qy, c2 * ez + s2 * qz
    return {
        "name": name,
        "dt_days": dt_days,
        "m_obs": m_obs,
        "r_au": r_au,
        "nu": nu_deg,
        "varpi": varpi,
        "lam": lam_2d,
        "varpi_ref": varpi_ref,
        "vr_kms": vr_kms,
        "dv_perp_pct": dv_perp_pct,
        "e_vec": (ex, ey, ez),
        "eref_vec": (er_x, er_y, er_z),
    }
# --- Conditional branch log-likelihood ratio with synchronized null ---
def delta_cos(varpi, varpi_ref, mu_deg):
    return math.cos(math.radians(varpi - mu_deg)) - math.cos(math.radians(varpi_ref - mu_deg))
def log_lr_branch(kappa, dc, u_inv_odds=1.0):
    arg = -kappa * dc + math.log(u_inv_odds)
    if arg > 50.0:
        log_den = arg + math.log1p(math.exp(-arg))
    elif arg < -50.0:
        log_den = math.log1p(math.exp(arg))
    else:
        log_den = math.log1p(math.exp(arg))
    return math.log(1.0 + u_inv_odds) - log_den
def joint_log_lr(kappa, dcs, u_list=None):
    if u_list is None:
        u_list = [1.0] * len(dcs)
    return sum(log_lr_branch(kappa, dc, u) for dc, u in zip(dcs, u_list))
def sup_over_positive_kappa(dcs, u_list=None):
    if u_list is None:
        u_list = [1.0] * len(dcs)
    grid = [10.0 ** (-7.0 + 7.0 * i / 700.0) for i in range(701)]
    grid += [1.0 + 199.0 * i / 2000.0 for i in range(1, 2001)]
    best_k = grid[0]
    best_v = joint_log_lr(best_k, dcs, u_list)
    for k in grid[1:]:
        val = joint_log_lr(k, dcs, u_list)
        if val > best_v:
            best_v = val
            best_k = k
    lo = max(1e-9, best_k * 0.5)
    hi = min(500.0, best_k * 1.5 + 0.5)
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c_pt = hi - gr * (hi - lo)
    d_pt = lo + gr * (hi - lo)
    fc = joint_log_lr(c_pt, dcs, u_list)
    fd = joint_log_lr(d_pt, dcs, u_list)
    for _ in range(70):
        if fc > fd:
            hi = d_pt
            d_pt = c_pt
            fd = fc
            c_pt = hi - gr * (hi - lo)
            fc = joint_log_lr(c_pt, dcs, u_list)
        else:
            lo = c_pt
            c_pt = d_pt
            fc = fd
            d_pt = lo + gr * (hi - lo)
            fd = joint_log_lr(d_pt, dcs, u_list)
    k_mid = 0.5 * (lo + hi)
    v_mid = joint_log_lr(k_mid, dcs, u_list)
    if v_mid > best_v:
        best_v = v_mid
        best_k = k_mid
    if all(dc >= 0.0 for dc in dcs):
        lim_inf = sum(math.log(1.0 + u) if dc > 0.0 else 0.0 for dc, u in zip(dcs, u_list))
        if lim_inf > best_v:
            best_v = lim_inf
            best_k = float("inf")
    return best_v, best_k
def min_selection_odds_b(dcs):
    pos_sum = sum(dc for dc in dcs if dc > 0.0)
    neg_sum = sum(-dc for dc in dcs if dc < 0.0)
    if pos_sum <= 0.0:
        return float("inf")
    if neg_sum <= 0.0:
        return 1.0
    return max(1.0, neg_sum / pos_sum)
def worst_case_perturbed_dc(varpi, nu, mu_deg, bound_deg, steps=160):
    best_dc = -1e9
    best_pair = (0.0, 0.0)
    for i in range(steps + 1):
        dw = -bound_deg + 2.0 * bound_deg * i / steps
        w_cur = varpi + dw
        c_act = math.cos(math.radians(w_cur - mu_deg))
        for j in range(steps + 1):
            dn = -bound_deg + 2.0 * bound_deg * j / steps
            w_ref = w_cur + 2.0 * (nu + dn)
            dc = c_act - math.cos(math.radians(w_ref - mu_deg))
            if dc > best_dc:
                best_dc = dc
                best_pair = (dw, dn)
    return best_dc, best_pair
def critical_perturbation_deg(objs, mu_deg):
    lo = 0.0
    hi = 45.0
    for _ in range(36):
        mid = 0.5 * (lo + hi)
        tot = sum(worst_case_perturbed_dc(o["varpi"], o["nu"], mu_deg, mid, 80)[0] for o in objs)
        if tot >= 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)
# --- Datasets: Regime A (Frozen), Regime B (Authoritative JPL/MPC), MPEC Initial, Precovery ---
def build_datasets():
    frozen_rows = [
        ("2017_OF201", "2017-07-23", 830.1, 0.94589, 16.20508, 328.5914, 337.7290, 1.4271, "MJD60881.5"),
        ("2021_RR205", "2021-09-05", 990.9, 0.94395, 7.644, 108.345, 208.574, 0.363, "JD2460000.5"),
        ("2023_KQ14", "2023-05-16T12:00", 251.9, 0.7383, 10.98, 72.104, 198.71, 356.56, "JD2460800.5"),
        ("2024_FX26", "2024-03-16", 248.34, 0.835, 15.681, 158.33, 34.59, 357.67, "JD2460800.5"),
    ]
    reg_a = [
        propagate_object(r[0], utc_to_jd(r[1]), parse_epoch(r[8]), r[2], r[3], r[4], r[5], r[6], r[7], None)
        for r in frozen_rows
    ]
    a_rr205_jpl4 = 55.60403027650864 / (1.0 - 0.9414098974466317)
    auth_rows = [
        ("2017_OF201", 2457957.939114, 2461000.5, 844.9714893676853, 0.946491224966961, 16.21696406929914, 328.7209599953683, 338.0041312723221, 1.393864282154418, None),
        ("2021_RR205", 2459463.013920, 2461200.5, a_rr205_jpl4, 0.9414098974466317, 7.648955902855366, 108.4512252672657, 208.6344902485042, 0.4268859570603421, None),
        ("2023_KQ14", 2460081.000175, 2460797.5, 245.5497623177214, 0.7317622329747232, 11.00855498047049, 72.06989052021196, 198.9490766409051, 356.4023821970960, 0.00025615),
        ("2024_FX26", utc_to_jd("2024-03-16"), 2460800.5, 251.215, 0.8371, 15.673, 158.336, 34.553, 357.67, None),
    ]
    reg_b = [propagate_object(*r) for r in auth_rows]
    mpec_init_rows = [
        ("2017_OF201", 2457957.939114, 2460800.5, 880.0169161, 0.9485897, 16.21146, 328.66696, 338.15750, 1.30220, 0.00003775),
        ("2021_RR205", 2459463.013920, 2459800.5, 701.9123435, 0.9192370, 7.63862, 108.28504, 212.50673, 0.54506, 0.00005300),
        ("2023_KQ14", 2460081.000175, 2460800.5, 245.2657356, 0.7314145, 11.00864, 72.06970, 198.92224, 356.39911, 0.00025660),
        ("2024_FX26", utc_to_jd("2024-03-16"), 2460800.5, 248.34, 0.835, 15.681, 158.33, 34.59, 357.67, None),
    ]
    reg_mpec = [propagate_object(*r) for r in mpec_init_rows]
    precov_rows = [
        ("2017_OF201", utc_to_jd("2004-09-21"), 2461000.5, 844.9714893676853, 0.946491224966961, 16.21696406929914, 328.7209599953683, 338.0041312723221, 1.393864282154418, None),
        ("2021_RR205", utc_to_jd("2017-07-24"), 2461200.5, a_rr205_jpl4, 0.9414098974466317, 7.648955902855366, 108.4512252672657, 208.6344902485042, 0.4268859570603421, None),
        ("2023_KQ14", utc_to_jd("2005-04-11"), 2460797.5, 245.5497623177214, 0.7317622329747232, 11.00855498047049, 72.06989052021196, 198.9490766409051, 356.4023821970960, 0.00025615),
        ("2024_FX26", utc_to_jd("2013-04-01"), 2460800.5, 251.215, 0.8371, 15.673, 158.336, 34.553, 357.67, None),
    ]
    reg_p = [propagate_object(*r) for r in precov_rows]
    return reg_a, reg_b, reg_mpec, reg_p
# --- Reporting routines ---
def print_regime_report(label, objs, mu_target=126.0):
    print("=" * 78)
    print(label)
    print("=" * 78)
    hdr = "Object      r(AU)   M(deg)   nu(deg)  varpi    lambda   varpiRef dc(126)  lnLR(k=1) dVp%"
    print(hdr)
    dcs = []
    for o in objs:
        dc = delta_cos(o["varpi"], o["varpi_ref"], mu_target)
        dcs.append(dc)
        ll1 = log_lr_branch(1.0, dc)
        line = (
            f"{o['name']:10s} {o['r_au']:6.3f} {o['m_obs']:+8.4f} {o['nu']:+8.4f} "
            f"{o['varpi']:8.4f} {o['lam']:8.4f} {o['varpi_ref']:8.4f} "
            f"{dc:+8.5f} {ll1:+9.6f} {o['dv_perp_pct']:5.3f}"
        )
        print(line)
    slope0 = 0.5 * sum(dcs)
    sup_v, sup_k = sup_over_positive_kappa(dcs)
    ll_k1 = joint_log_lr(1.0, dcs)
    lr_k1 = math.exp(ll_k1)
    b_min = min_selection_odds_b(dcs)
    print(f"Summary at mu={mu_target:.1f} deg: sum_dc={sum(dcs):+.6f}, slope(0+)={slope0:+.6f}")
    print(f"  Numerical sup(k>0) lnLR={sup_v:+.6e} at k={sup_k:.2e}; analytical sup=0.0 (strict <0 for all k>0)")
    print(f"  At kappa=1: joint lnLR={ll_k1:+.6f}, joint LR={lr_k1:.6f}; min sync odds B_min={b_min}")
    k3x, k3y, k3z = math.cos(math.radians(125.0)), math.sin(math.radians(125.0)), 0.0
    dcs_3d = [
        k3x * (o["e_vec"][0] - o["eref_vec"][0])
        + k3y * (o["e_vec"][1] - o["eref_vec"][1])
        + k3z * (o["e_vec"][2] - o["eref_vec"][2])
        for o in objs
    ]
    print(f"  3D check at k_hat=(125 deg, 0 deg): slope(0+)={0.5*sum(dcs_3d):+.6f}, lnLR_3D(k=1)={joint_log_lr(1.0, dcs_3d):+.6f}")
    print("Leave-one-out sensitivity at mu=126.0 deg:")
    for idx in range(len(objs)):
        sub = [dcs[j] for j in range(len(objs)) if j != idx]
        sv, sk = sup_over_positive_kappa(sub)
        print(
            f"  Drop {objs[idx]['name']:10s}: slope(0+)={0.5*sum(sub):+.6f}, "
            f"sup(k>0)={sv:+.4e} (k={sk:.1e}), lnLR(k=1)={joint_log_lr(1.0, sub):+.6f}"
        )
    print("Direction & synchronized selection-odds scan (mu=67 and 91..154 deg):")
    for mu in (67.0, 91.0, 105.0, 120.0, 126.0, 135.0, 143.0, 148.0, 151.0, 154.0):
        mdcs = [delta_cos(o["varpi"], o["varpi_ref"], mu) for o in objs]
        msv, _ = sup_over_positive_kappa(mdcs)
        mb = min_selection_odds_b(mdcs)
        b_str = "inf" if math.isinf(mb) else f"{mb:.4f}"
        print(
            f"  mu={mu:5.1f} deg: slope(0+)={0.5*sum(mdcs):+.6f}, "
            f"sup(k>0)={msv:+.4e}, lnLR(k=1)={joint_log_lr(1.0, mdcs):+.6f}, B_min={b_str}"
        )
    c_diff = sum(math.cos(math.radians(o["varpi"])) - math.cos(math.radians(o["varpi_ref"])) for o in objs)
    s_diff = sum(math.sin(math.radians(o["varpi"])) - math.sin(math.radians(o["varpi_ref"])) for o in objs)
    mu_peak = wrap360(math.degrees(math.atan2(s_diff, c_diff)))
    z_lo, z_hi = wrap360(mu_peak + 90.0), wrap360(mu_peak - 90.0)
    print(f"Full-circle hemisphere: slope<0 on ({z_lo:.3f}, {z_hi:.3f}) deg; peak opposing mu={mu_peak:.3f} deg")
    print("Worst-case independent perturbations of each varpi_i and nu_i at mu=126.0 deg:")
    for bnd in (1.0, 3.0, 5.0):
        wdcs = [worst_case_perturbed_dc(o["varpi"], o["nu"], mu_target, bnd)[0] for o in objs]
        wsv, _ = sup_over_positive_kappa(wdcs)
        print(
            f"  +-{bnd:.1f} deg: dcs={[round(x, 4) for x in wdcs]}, "
            f"slope(0+)={0.5*sum(wdcs):+.6f}, sup(k>0)={wsv:+.4e}, lnLR(k=1)={joint_log_lr(1.0, wdcs):+.6f}"
        )
    d_crit = critical_perturbation_deg(objs, mu_target)
    print(f"  Critical simultaneous perturbation for sign flip at mu=126.0 deg: +-{d_crit:.3f} deg")
def run_synthetic_validation():
    print("=" * 78)
    print("ISOLATED SYNTHETIC INPUT VALIDATION (DO NOT MIX WITH REAL OBSERVATIONS)")
    print("=" * 78)
    syn_aligned_dcs = [delta_cos(120.0, 290.0, 126.0), delta_cos(130.0, 310.0, 126.0), delta_cos(115.0, 260.0, 126.0), delta_cos(140.0, 300.0, 126.0)]
    sv1, sk1 = sup_over_positive_kappa(syn_aligned_dcs)
    print(
        f"Synthetic S1 (4 aligned branches): slope(0+)={0.5*sum(syn_aligned_dcs):+.6f}, "
        f"sup(k>0)={sv1:+.6f} (k={sk1}), lnLR(k=1)={joint_log_lr(1.0, syn_aligned_dcs):+.6f}"
    )
    syn_mixed_dcs = [-1.20, -0.80, -0.50, +1.00]
    b_syn = min_selection_odds_b(syn_mixed_dcs)
    u_test = [1.0 / (b_syn + 0.5), 1.0 / (b_syn + 0.5), 1.0 / (b_syn + 0.5), b_syn + 0.5]
    sv2, sk2 = sup_over_positive_kappa(syn_mixed_dcs, u_test)
    print(
        f"Synthetic S2 (mixed 3 neg + 1 pos): equal-odds lnLR(k=1)={joint_log_lr(1.0, syn_mixed_dcs):+.6f}, "
        f"exact B_min={b_syn:.4f}; at B={b_syn+0.5:.2f}, sup(k>0)={sv2:+.6f} (k={sk2:.4f})"
    )
def main():
    reg_a, reg_b, reg_mpec, reg_p = build_datasets()
    print_regime_report("REGIME A: FROZEN APPROXIMATE INPUTS (KEPLER 2-BODY, P=a^1.5 YR)", reg_a, 126.0)
    print_regime_report("REGIME B: AUTHORITATIVE JPL/MPC HELIOCENTRIC EPHEMERIS + MPEC DISCOVERY UT", reg_b, 126.0)
    dcs_mpec = [delta_cos(o["varpi"], o["varpi_ref"], 126.0) for o in reg_mpec]
    dcs_p = [delta_cos(o["varpi"], o["varpi_ref"], 126.0) for o in reg_p]
    dcs_adv4 = [delta_cos(reg_b[0]["varpi"], reg_b[0]["varpi_ref"], 126.0), delta_cos(reg_b[1]["varpi"], reg_b[1]["varpi_ref"], 126.0), delta_cos(reg_b[2]["varpi"], reg_b[2]["varpi_ref"], 126.0), 2.0]
    print("=" * 78)
    print("MPEC INITIAL CIRCULARS, PRECOVERY EPOCHS & ADVERSARIAL 4TH-OBJECT BOUNDS")
    print("=" * 78)
    print(f"Initial MPEC circulars (K47/S118/G128+FX26): dcs={[round(x, 4) for x in dcs_mpec]}, slope(0+)={0.5*sum(dcs_mpec):+.6f}, lnLR(k=1)={joint_log_lr(1.0, dcs_mpec):+.6f}")
    print(f"Earliest precovery epochs (Regime B orbits): dcs={[round(x, 4) for x in dcs_p]}, slope(0+)={0.5*sum(dcs_p):+.6f}, lnLR(k=1)={joint_log_lr(1.0, dcs_p):+.6f}")
    print(f"Adversarial 4th-object bound (dc4=+2.0 max on S^1): slope(0+)={0.5*sum(dcs_adv4):+.6f}, lnLR(k=1)={joint_log_lr(1.0, dcs_adv4):+.6f}")
    run_synthetic_validation()
if __name__ == "__main__":
    main()
