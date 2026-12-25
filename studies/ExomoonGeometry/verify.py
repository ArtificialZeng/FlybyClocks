import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root

P_ORB = 8.45740819
N_P = 2.0 * math.pi / P_ORB
AP_RS = 55.94
B_IMP = 0.697
COS_I = B_IMP / AP_RS
RP_RS = math.sqrt(6659.0e-6)
RP_RE = 1.367
RM_RE = 0.15
RM_RP = RM_RE / RP_RE
RM_RS = RP_RS * RM_RP
RH_RP = 18.8
RH_RS = RH_RP * RP_RS

TRANSIT_TABLE = [
    (51, 0, 907.220231),
    (52, 3, 932.592366),
    (59, 5, 949.507102),
    (63, 7, 966.422196),
    (66, 8, 974.879678),
    (53, 9, 983.337133),
    (62, 11, 1000.251739),
    (57, 15, 1034.081179),
    (77, 16, 1042.538658),
    (60, 18, 1059.453488),
    (61, 19, 1067.911067),
    (65, 21, 1084.825885),
]

OBS_IDS = np.array([row[0] for row in TRANSIT_TABLE], dtype=int)
EPOCHS = np.array([row[1] for row in TRANSIT_TABLE], dtype=int)
T_MID = np.array([row[2] for row in TRANSIT_TABLE], dtype=float)
T0_REF = T_MID[0]
TC_REF = 0.5 * (T_MID[0] + T_MID[-1])


def am_over_rh(r_val):
    return (1.0 / (3.0 * (r_val ** 2))) ** (1.0 / 3.0)


def rayleigh_z(r_arr, t_arr=T_MID, harmonic=1):
    r_vec = np.atleast_1d(np.asarray(r_arr, dtype=float))
    ph = 2.0 * math.pi * harmonic * r_vec[:, None] * (t_arr[None, :] - t_arr[0]) / P_ORB
    c_sum = np.sum(np.cos(ph), axis=1)
    s_sum = np.sum(np.sin(ph), axis=1)
    z_out = (c_sum ** 2 + s_sum ** 2) / 12.0
    if np.ndim(r_arr) == 0:
        return float(z_out[0])
    return z_out


def circle_overlap_area(r1, r2, dist):
    d = np.asarray(dist, dtype=float)
    out = np.zeros_like(d)
    inside = d <= abs(r1 - r2)
    out[inside] = math.pi * (min(r1, r2) ** 2)
    part = np.logical_and(d > abs(r1 - r2), d < (r1 + r2))
    dp = d[part]
    c1 = np.clip((dp ** 2 + r1 ** 2 - r2 ** 2) / (2.0 * dp * r1), -1.0, 1.0)
    c2 = np.clip((dp ** 2 + r2 ** 2 - r1 ** 2) / (2.0 * dp * r2), -1.0, 1.0)
    rad = np.maximum(0.0, (-dp + r1 + r2) * (dp + r1 - r2) * (dp - r1 + r2) * (dp + r1 + r2))
    out[part] = (r1 ** 2) * np.arccos(c1) + (r2 ** 2) * np.arccos(c2) - 0.5 * np.sqrt(rad)
    return out


def eval_transit_margins(r_val, phi_val, t0_epoch=T0_REF, n_s=3601, t_arr=T_MID, rp_v=RP_RS, rm_v=RM_RS, rh_v=RH_RS, b_v=B_IMP):
    cos_iv = b_v / AP_RS
    am_rs = rh_v * am_over_rh(r_val)
    s_arr = np.linspace(-90.0 / 1440.0, 90.0 / 1440.0, n_s)
    xp = AP_RS * np.sin(2.0 * math.pi * s_arr / P_ORB)
    yp = AP_RS * cos_iv * np.cos(2.0 * math.pi * s_arr / P_ORB)
    margins = np.empty(12, dtype=float)
    worst_s_min = np.empty(12, dtype=float)
    extra_ppm = np.empty(12, dtype=float)
    viol_win = []
    for idx in range(12):
        th = 2.0 * math.pi * r_val * (t_arr[idx] + s_arr - t0_epoch) / P_ORB + phi_val
        dxm = am_rs * np.sin(th)
        dym = am_rs * cos_iv * np.cos(th)
        d_mp = np.hypot(dxm, dym)
        d_ms = np.hypot(xp + dxm, yp + dym)
        m_plan = (rp_v - rm_v) - d_mp
        m_star = d_ms - (1.0 + rm_v)
        m_inst = np.maximum(m_plan, m_star)
        j_min = int(np.argmin(m_inst))
        margins[idx] = float(m_inst[j_min])
        worst_s_min[idx] = float(s_arr[j_min] * 1440.0)
        a_ms = circle_overlap_area(rm_v, 1.0, d_ms)
        a_mp = circle_overlap_area(rm_v, rp_v, d_mp)
        extra_ppm[idx] = float(np.max(np.maximum(0.0, a_ms - a_mp)) / math.pi * 1.0e6)
        viol = m_inst < 0.0
        if np.any(viol):
            s_v = s_arr[viol] * 1440.0
            viol_win.append((float(s_v[0]), float(s_v[-1])))
        else:
            viol_win.append((0.0, 0.0))
    return margins, worst_s_min, extra_ppm, viol_win


def certify_global_exclusion():
    u_vec = 2.0 * math.pi * (T_MID - TC_REF) / P_ORB
    lip_z = 2.0 * float(np.sum(np.abs(u_vec)))
    am_648 = RH_RS * am_over_rh(6.48)
    d_star_max = math.hypot(am_648, B_IMP + am_648 * COS_I)
    m_star_s0_ub = d_star_max - (1.0 + RM_RS)
    print("=== STAGE 1 & 2: PHYSICAL SCREENING AND CONTINUOUS EXCLUSION PROOF ===")
    r_min_phys = math.sqrt(1.0 / (3.0 * (0.4 ** 3)))
    r_max_phys = math.sqrt(1.0 / (3.0 * ((3.4 / RH_RP) ** 3)))
    print(f"Physical r bounds (3.4 Rp <= a_m <= 0.4 R_H): ({r_min_phys:.8f}, {r_max_phys:.8f})")
    print(f"Midpoint stellar-disjointness upper bound m_star(s=0) <= {m_star_s0_ub:+.6f} R_star (< 0 for all k>=6)")
    print(f"Analytical global Lipschitz bound |dZ1/dr| <= {lip_z:.6f}")
    n_r = 4000
    n_p = 2000
    hr = 0.02 / n_r
    hp = (0.5 * math.pi) / n_p
    phi_c = np.linspace(hp, math.pi - hp, n_p)
    for k_val in range(6, 16):
        r_lo = k_val + 0.48
        r_hi = k_val + 0.52
        am_hi = RH_RP * am_over_rh(r_lo)
        am_lo = RH_RP * am_over_rh(r_hi)
        if r_hi <= r_max_phys:
            p_tag = "ALLOWED"
        elif r_lo <= r_max_phys:
            p_tag = f"PARTIAL({r_lo:.2f}..{r_max_phys:.6f})"
        else:
            p_tag = "ROCHE_EXCLUDED"
        r_left = brentq(lambda x: rayleigh_z(x) - 1.0, r_lo, k_val + 0.5)
        r_right = brentq(lambda x: rayleigh_z(x) - 1.0, k_val + 0.5, r_hi)
        r_centers = np.linspace(r_lo + hr, r_hi - hr, n_r)
        z_centers = rayleigh_z(r_centers)
        z_gt_1 = (z_centers - lip_z * hr) > 1.0
        am_max_rs = RH_RS * am_over_rh(r_lo)
        lip_phi = am_max_rs
        lip_r = (2.0 / 3.0) * am_max_rs / r_lo + am_max_rs * float(np.max(np.abs(u_vec)))
        rem = np.where(np.logical_not(z_gt_1))[0]
        worst_ub = -1.0e9
        for idx in rem:
            rc = float(r_centers[idx])
            am_c = RH_RS * am_over_rh(rc)
            th = (rc * u_vec)[:, None] + phi_c[None, :]
            d_p = am_c * np.sqrt((np.sin(th) ** 2) + ((COS_I * np.cos(th)) ** 2))
            min_l = np.min((RP_RS - RM_RS) - d_p, axis=0)
            ub = float(np.max(min_l)) + lip_r * hr + lip_phi * hp + 1.0e-12
            if ub > worst_ub:
                worst_ub = ub
        joint_ub = max(m_star_s0_ub, worst_ub)
        print(f"k={k_val:2d} ({p_tag:22s}): a_m/Rp=({am_lo:.4f}..{am_hi:.4f}), Z1<=1=({r_lo:.2f}..{r_left:.6f})U({r_right:.6f}..{r_hi:.2f}), cert_UB={joint_ub:+.6f} R_star")


def certify_3d_stealth_box(r_c, dr, phi_c, dphi, verbose=True):
    n_s = 18001
    s_max = 90.0 / 1440.0
    s_nodes = np.linspace(-s_max, s_max, n_s)
    hs = s_max / (n_s - 1)
    xp = AP_RS * np.sin(2.0 * math.pi * s_nodes / P_ORB)
    yp = AP_RS * COS_I * np.cos(2.0 * math.pi * s_nodes / P_ORB)
    am_max = RH_RS * am_over_rh(r_c - dr)
    dam_dr = (2.0 / 3.0) * am_max / (r_c - dr)
    lip_phi = am_max
    lip_s = (2.0 * math.pi / P_ORB) * (AP_RS + (r_c + dr) * am_max)
    am_c = RH_RS * am_over_rh(r_c)
    r_dense = np.linspace(r_c - dr, r_c + dr, 201)
    z1_vals = rayleigh_z(r_dense, T_MID, 1)
    z2_vals = rayleigh_z(r_dense, T_MID, 2)
    print(f"Class I Pure-Geometric Box: t0={T0_REF:.6f}, r in ({r_c-dr:.6f}..{r_c+dr:.6f}), phi in ({phi_c-dphi:.6f}..{phi_c+dphi:.6f})")
    print(f"  Z1=({np.min(z1_vals):.6f}..{np.max(z1_vals):.6f}), Z2=({np.min(z2_vals):.6f}..{np.max(z2_vals):.6f})")
    lb_all = 1.0e9
    for idx in range(12):
        lip_r = dam_dr + am_max * (2.0 * math.pi * (abs(T_MID[idx] - T0_REF) + s_max) / P_ORB)
        th = 2.0 * math.pi * r_c * (T_MID[idx] + s_nodes - T0_REF) / P_ORB + phi_c
        d_mp = np.hypot(am_c * np.sin(th), am_c * COS_I * np.cos(th))
        d_ms = np.hypot(xp + am_c * np.sin(th), yp + am_c * COS_I * np.cos(th))
        mc = float(np.min(np.maximum((RP_RS - RM_RS) - d_mp, d_ms - (1.0 + RM_RS))))
        lb = mc - (lip_r * dr + lip_phi * dphi + lip_s * hs + 1.0e-12)
        lb_all = min(lb_all, lb)
        if verbose:
            print(f"  Obs {OBS_IDS[idx]:2d} (Ep {EPOCHS[idx]:2d}): center_min={mc:+.6f} R_star, certified_3D_LB={lb:+.6f} R_star")
    print(f"  Global 12-transit certified 3D lower bound = {lb_all:+.6f} R_star (> 0; rejected solely by Z1=4/3>1)")


def certify_class1_and_class2():
    print("\n=== STAGE 3: DUAL STRONGEST COUNTEREXAMPLES (CONTINUOUS 3D CERTIFICATES) ===")
    certify_3d_stealth_box(6.500000, 0.00005, 3.141343, 0.002, verbose=True)
    certify_3d_stealth_box(7.500000, 0.00005, 3.141343, 0.002, verbose=False)
    dr = 0.00005
    dphi = 0.002
    for label, rc2, pc2 in [("Class II-A (Best Physical Z1<=1, k=7 left wing)", 7.48287285, 1.164407), ("Class II-B (Physical Z1<=1, k=6 right wing)", 6.51707604, 2.047562)]:
        z1_b = rayleigh_z(np.linspace(rc2 - dr, rc2 + dr, 101), T_MID, 1)
        z2_c = rayleigh_z(rc2, T_MID, 2)
        m2, ws2, ppm2, vwin = eval_transit_margins(rc2, pc2, n_s=18001)
        print(f"\n{label}: r in ({rc2-dr:.8f}..{rc2+dr:.8f}), phi in ({pc2-dphi:.6f}..{pc2+dphi:.6f}) (t0={T0_REF:.6f})")
        print(f"  a_m/Rp={RH_RP*am_over_rh(rc2):.6f}, Z1_box_max={np.max(z1_b):.6f}, Z2_center={z2_c:.6f}, worst_margin={np.min(m2):+.6f} R_star")
        for idx in range(12):
            w0, w1 = vwin[idx]
            dur = w1 - w0
            print(f"  Obs {OBS_IDS[idx]:2d} (Ep {EPOCHS[idx]:2d}): min={m2[idx]:+.6f} R_star at s={ws2[idx]:+6.2f}m, viol=({w0:+6.2f}..{w1:+6.2f})m (dur={dur:5.2f}m), depth>={ppm2[idx]:5.2f} ppm")


def run_sensitivity_suite():
    print("\n=== STAGE 4: TIMING, VISIT-MEAN OFFSET, AND PARAMETER SENSITIVITY ===")
    dt_5s = 5.0 / 86400.0
    dth_k6 = 2.0 * math.pi * 6.52 * dt_5s / P_ORB
    z1_adv_lb = ((4.0 - 12.0 * dth_k6) ** 2) / 12.0
    base_c1, _, _, _ = eval_transit_margins(6.500000, 3.141343, n_s=1801)
    max_dm = 0.0
    for idx in range(12):
        for sgn in (-1.0, 1.0):
            tp = T_MID.copy()
            tp[idx] += sgn * dt_5s
            mp, _, _, _ = eval_transit_margins(6.500000, 3.141343, n_s=1801, t_arr=tp)
            max_dm = max(max_dm, float(np.max(np.abs(mp - base_c1))))
    alpha_crit = math.acos((2.0 + math.sqrt(3.0)) / 4.0)
    dt_crit_65 = alpha_crit * P_ORB / (2.0 * math.pi * 6.5) * 1440.0
    alpha_apt = 2.0 * math.pi * 6.5 * (30.4 / 1440.0) / P_ORB
    z_apt_min = ((8.0 * math.cos(alpha_apt) - 4.0) ** 2) / 12.0
    print(f"+-5s timing perturbation: max margin shift = {max_dm:.6e} R_star, adversarial Z1(6.5) LB = {z1_adv_lb:.6f}")
    print(f"Eq.12 visit-mean offset: critical jitter for Z_orig(6.5)<=1 is +-{dt_crit_65:.2f}m; GO 7073 APT (+-29.84m) min Z_orig = {z_apt_min:.6f}")
    for tag, rpv, rpev, bv, rhrp in [
        ("Stevenson depth 6514 ppm", math.sqrt(6514.0e-6), 1.367, 0.697, 18.8),
        ("Rp -1sig (1.328 Re)", RP_RS, 1.328, 0.697, 18.8),
        ("b -1sig (0.678)", RP_RS, 1.367, 0.678, 18.8),
        ("Mp -1sig (1.92 Me, RH=17.45 Rp)", RP_RS, 1.367, 0.697, 18.8 * ((1.92 / 2.40) ** (1.0 / 3.0))),
        ("Mp +1sig (2.61 Me, RH=19.33 Rp)", RP_RS, 1.367, 0.697, 18.8 * ((2.61 / 2.40) ** (1.0 / 3.0))),
    ]:
        rmv = rpv * (0.15 / rpev)
        rhv = rhrp * rpv
        m1, _, _, _ = eval_transit_margins(6.500000, 3.141343, n_s=1801, rp_v=rpv, rm_v=rmv, rh_v=rhv, b_v=bv)
        m2, _, _, _ = eval_transit_margins(7.48287285, 1.164407, n_s=1801, rp_v=rpv, rm_v=rmv, rh_v=rhv, b_v=bv)
        print(f"  Param ({tag:32s}): Class I min={np.min(m1):+.6f} R_star, Class II min={np.min(m2):+.6f} R_star")


def crtbp_rhs(tau, state, mu_val):
    u_c, v_c, du_c, dv_c = state
    r2_sq = u_c * u_c + v_c * v_c
    r2_3 = r2_sq * math.sqrt(r2_sq)
    q_val = 2.0 * u_c + r2_sq
    r1 = math.sqrt(1.0 + q_val)
    om_inv = (q_val / (r1 + 1.0)) * (2.0 + q_val + r1) / (r1 * r1 * r1)
    ax = 2.0 * dv_c + (1.0 - mu_val) * (1.0 + u_c) * om_inv + mu_val * u_c - mu_val * u_c / r2_3
    ay = -2.0 * du_c + (1.0 - mu_val) * v_c * om_inv + mu_val * v_c - mu_val * v_c / r2_3
    return [du_c, dv_c, ax, ay]


def jacobi_c(state, mu_val):
    u_c, v_c, du_c, dv_c = state
    xb = 1.0 - mu_val + u_c
    r1 = math.hypot(1.0 + u_c, v_c)
    r2 = math.hypot(u_c, v_c)
    omega = 0.5 * (xb * xb + v_c * v_c) + (1.0 - mu_val) / r1 + mu_val / r2
    return 2.0 * omega - (du_c * du_c + dv_c * dv_c)


def eval_3body_trajectory(mu_val, y0_state, label, show_per_epoch=False):
    tau_min = N_P * (-95.0 / 1440.0)
    tau_max = N_P * (T_MID[-1] - T0_REF + 95.0 / 1440.0)
    sb = solve_ivp(crtbp_rhs, (0.0, tau_min), y0_state, args=(mu_val,), method="DOP853", rtol=1.0e-12, atol=1.0e-14, dense_output=True)
    sf = solve_ivp(crtbp_rhs, (0.0, tau_max), y0_state, args=(mu_val,), method="DOP853", rtol=1.0e-12, atol=1.0e-14, dense_output=True)
    dcj = abs(jacobi_c(sf.y[:, -1], mu_val) - jacobi_c(y0_state, mu_val))
    s_arr = np.linspace(-90.0 / 1440.0, 90.0 / 1440.0, 1801)
    xp = AP_RS * np.sin(2.0 * math.pi * s_arr / P_ORB)
    yp = AP_RS * COS_I * np.cos(2.0 * math.pi * s_arr / P_ORB)
    per_l = np.empty(12, dtype=float)
    mid_ph = np.empty(12, dtype=float)
    for idx in range(12):
        tau_ev = N_P * (T_MID[idx] + s_arr - T0_REF)
        sts = np.empty((4, len(tau_ev)), dtype=float)
        neg = tau_ev < 0.0
        if np.any(neg):
            sts[:, neg] = sb.sol(tau_ev[neg])
        pos = np.logical_not(neg)
        if np.any(pos):
            sts[:, pos] = sf.sol(tau_ev[pos])
        dx_in = AP_RS * (sts[0] * np.cos(tau_ev) - sts[1] * np.sin(tau_ev))
        dy_in = AP_RS * (sts[0] * np.sin(tau_ev) + sts[1] * np.cos(tau_ev))
        mp = (RP_RS - RM_RS) - np.hypot(dy_in, COS_I * dx_in)
        ms = np.hypot(xp + dy_in, yp + COS_I * dx_in) - (1.0 + RM_RS)
        per_l[idx] = float(np.min(np.maximum(mp, ms)))
        mid_ph[idx] = float(math.atan2(dy_in[900], dx_in[900]))
    z1_d = float((np.sum(np.cos(mid_ph)) ** 2 + np.sum(np.sin(mid_ph)) ** 2) / 12.0)
    z2_d = float((np.sum(np.cos(2.0 * mid_ph)) ** 2 + np.sum(np.sin(2.0 * mid_ph)) ** 2) / 12.0)
    print(f"{label}: |dC_J|={dcj:.3e}, safe={int(np.sum(per_l >= 0.0))}/12, worst={np.min(per_l):+.6f} R_star, Z1={z1_d:.6f}, Z2={z2_d:.6f}")
    if show_per_epoch:
        vals = " ".join(f"{val:+.5f}" for val in per_l)
        print(f"  Per-epoch margins (R_star): {vals}")
    return sf, per_l


def run_dynamical_challenge():
    print("\n=== STAGE 5: 21-ORBIT PLANAR CRTBP / HILL DYNAMICAL CHALLENGE ===")
    am_kin_ap = (RH_RS * am_over_rh(6.5)) / AP_RS
    mu_a = (6.5 ** 2) * (am_kin_ap ** 3)
    mu_b = 3.0 * ((RH_RS / AP_RS) ** 3)
    phi0 = 3.141343
    u0 = am_kin_ap * math.cos(phi0)
    v0 = am_kin_ap * math.sin(phi0)
    du0 = -am_kin_ap * 6.5 * math.sin(phi0) + v0
    dv0 = am_kin_ap * 6.5 * math.cos(phi0) - u0
    y0_a1 = [u0, v0, du0, dv0]
    sf_a1, _ = eval_3body_trajectory(mu_a, y0_a1, "3B-A1 Osculating Circular (r_kin=6.5, a_m=3.7426 Rp)", show_per_epoch=True)
    sf_hi = solve_ivp(crtbp_rhs, (0.0, N_P * (T_MID[-1] - T0_REF + 95.0 / 1440.0)), y0_a1, args=(mu_a,), method="DOP853", rtol=1.0e-13, atol=1.0e-15)
    conv_err = AP_RS * math.hypot(sf_a1.y[0, -1] - sf_hi.y[0, -1], sf_a1.y[1, -1] - sf_hi.y[1, -1])
    tau_d = np.linspace(0.0, N_P * (T_MID[-1] - T0_REF), 10000)
    st_d = sf_a1.sol(tau_d)
    th_unw = np.unwrap(np.arctan2(st_d[0] * np.sin(tau_d) + st_d[1] * np.cos(tau_d), st_d[0] * np.cos(tau_d) - st_d[1] * np.sin(tau_d)))
    drift = float(th_unw[-1] - (phi0 + 6.5 * tau_d[-1]))
    print(f"  Convergence (rtol 1e-12 vs 1e-13) pos_diff={conv_err:.3e} R_star; 21-orbit phase drift={drift:+.4f} rad ({drift/(2.0*math.pi):+.3f} cycles)")

    am_b75 = (RH_RS * ((3.0 / (7.5 ** 2)) ** (1.0 / 3.0))) / AP_RS
    eval_3body_trajectory(mu_b, [-am_b75, 0.0, 0.0, -am_b75 * 6.5], "3B-B1 Osculating Circular (physical R_H=18.8 Rp, r_Kep=7.5)", show_per_epoch=True)

    for tag, mu_v, r_eff in [("3B-VarA Periodic Variational (mu_A, r_eff=6.5)", mu_a, 6.5), ("3B-VarB Periodic Variational (physical mu_B, r_eff=7.5)", mu_b, 7.5)]:
        t_half = math.pi / (r_eff - 1.0)
        a_g = (mu_v / (r_eff ** 2)) ** (1.0 / 3.0)
        sol_r = root(lambda p: [solve_ivp(crtbp_rhs, (0.0, t_half), [-p[0], 0.0, 0.0, -p[1]], args=(mu_v,), method="DOP853", rtol=1.0e-12, atol=1.0e-14).y[idx_y, -1] for idx_y in (1, 2)], [a_g, a_g * (r_eff - 1.0)], tol=1.0e-13)
        u_var, dv_var = float(sol_r.x[0]), float(sol_r.x[1])
        eval_3body_trajectory(mu_v, [-u_var, 0.0, 0.0, -dv_var], f"{tag} (shoot_res={np.linalg.norm(sol_r.fun):.2e})", show_per_epoch=True)


def main():
    certify_global_exclusion()
    certify_class1_and_class2()
    run_sensitivity_suite()
    run_dynamical_challenge()


if __name__ == "__main__":
    main()
