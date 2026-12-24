#!/usr/bin/env python3
import math

# Standalone offline verification of the thin-disk H-gamma contribution bound for Hebe.
# Dependency: Python >= 3.8 standard library only (math); zero third-party packages.

G_CONST = 6.67430e-11
M_SUN = 1.988409870698051e30
GM_SUN = G_CONST * M_SUN
M_P = 1.67262192369e-27
C_LIGHT = 299792458.0
SIGMA_T = 6.6524587321e-29
SIGMA_SB = 5.670374419e-8
K_B = 1.380649e-23
H_PLANCK = 6.62607015e-34
EV_J = 1.602176634e-19

EFF_RAD = 0.057
E_H_EV = 13.6
E_HE_EV = 54.4
LAM_HE_A = 1640.0
LAM_HB_A = 4861.0
EPS_HE1640 = 0.47
EPS_HBETA = 0.12
RATIO_HG_HB = 0.468

MU_LENS = 1.42
F_HE_LENSED = 11.1
S_HE_LENSED = 1.7
F_HG_SMALL_AP = 4.1
S_HG_SMALL_AP = 0.7
F_HG_ALIGNED = 16.0
S_HG_ALIGNED = 2.7

C_TEMP4 = (M_P * (C_LIGHT ** 5)) / (144.0 * EFF_RAD * SIGMA_SB * SIGMA_T * GM_SUN)
CONV_FACTOR = (EPS_HE1640 / (RATIO_HG_HB * EPS_HBETA)) * (LAM_HB_A / LAM_HE_A)

BERN_COEFFS = (
    (1, 1.0 / 6.0 / 2.0),
    (2, -1.0 / 30.0 / 24.0),
    (3, 1.0 / 42.0 / 720.0),
    (4, -1.0 / 30.0 / 40320.0),
    (5, 5.0 / 66.0 / 3628800.0),
    (6, -691.0 / 2730.0 / 479001600.0),
    (7, 7.0 / 6.0 / 87178291200.0),
    (8, -3617.0 / 510.0 / 20922789888000.0),
)


def bose_series_bounds(u0):
    if u0 > 700.0:
        return (0.0, 1.0e-290, 1.0e-290)
    k_max = max(24, int(math.ceil(42.0 / u0)))
    total = 0.0
    em = math.exp(-u0)
    p_val = em
    u2 = u0 * u0
    tu = 2.0 * u0
    for n_idx in range(1, k_max + 1):
        inv = 1.0 / n_idx
        inv2 = inv * inv
        total += p_val * (u2 * inv + tu * inv2 + 2.0 * inv2 * inv)
        p_val *= em
    kp1 = k_max + 1.0
    rem = (u2 / kp1 + tu / (kp1 * kp1) + 2.0 / (kp1 * kp1 * kp1)) * (p_val / (-math.expm1(-u0)))
    rel_rem = rem / total if total > 0.0 else 0.0
    return (total * (1.0 - 1.0e-13), (total + rem) * (1.0 + 1.0e-13), rel_rem)


U_SPLIT = 1.5
J2_SPLIT_LOW, J2_SPLIT_HIGH, SPLIT_REL_REM = bose_series_bounds(U_SPLIT)


def bern_primitive(u_val, n_terms):
    acc = 0.5 * u_val * u_val - (u_val * u_val * u_val) / 6.0
    u2 = u_val * u_val
    u_pow = u2
    for idx in range(n_terms):
        m_ord, coeff = BERN_COEFFS[idx]
        u_pow *= u2
        acc += coeff * u_pow / (2.0 * m_ord + 2.0)
    return acc


def bose_j2_bounds(u0):
    if u0 >= U_SPLIT:
        low, high, _ = bose_series_bounds(u0)
        return (low, high)
    seg_low = (bern_primitive(U_SPLIT, 8) - bern_primitive(u0, 8)) * (1.0 - 1.0e-13)
    seg_high = (bern_primitive(U_SPLIT, 7) - bern_primitive(u0, 7)) * (1.0 + 1.0e-13)
    return ((J2_SPLIT_LOW + seg_low) * (1.0 - 1.0e-13), (J2_SPLIT_HIGH + seg_high) * (1.0 + 1.0e-13))


def build_radial_y_grids(n_cold=60, n_outer=600, n_core=2200, n_inner=900):
    y_min = 10.0 ** (-2.5)
    y_a = 0.05
    y_b = 0.22
    y_peak = 6.0 / 7.0
    seg1 = [y_min * ((y_a / y_min) ** (i / float(n_cold))) for i in range(n_cold)]
    seg2 = [y_a * ((y_b / y_a) ** (i / float(n_outer))) for i in range(n_outer)]
    seg2[0] = y_a
    seg3 = [y_b * ((y_peak / y_b) ** (i / float(n_core))) for i in range(n_core + 1)]
    seg3[0] = y_b
    seg3[-1] = y_peak
    grid_left = seg1 + seg2 + seg3
    grid_right = [y_peak + (1.0 - y_peak) * (i / float(n_inner)) for i in range(n_inner + 1)]
    grid_right[0] = y_peak
    grid_right[-1] = 1.0
    return (grid_left, grid_right)


GRID_L, GRID_R = build_radial_y_grids()
GQ_L = [((y ** 6) * (1.0 - y)) ** 0.25 for y in GRID_L]
GQ_R = [((y ** 6) * (1.0 - y)) ** 0.25 if y < 1.0 else 0.0 for y in GRID_R]


def exact_weights(grid):
    w_low = []
    w_high = []
    for j in range(len(grid) - 1):
        ya = grid[j]
        yb = grid[j + 1]
        dw = 0.5 * ((yb - ya) * (yb + ya) * (yb * yb + ya * ya)) / ((ya ** 4) * (yb ** 4))
        w_low.append(dw * (1.0 - 1.0e-13))
        w_high.append(dw * (1.0 + 1.0e-13))
    return (w_low, w_high)


DW_L_LOW, DW_L_HIGH = exact_weights(GRID_L)
DW_R_LOW, DW_R_HIGH = exact_weights(GRID_R)


def stripped_photon_bounds(s_val, e0_ev, c_t4=C_TEMP4):
    t0 = (c_t4 * s_val) ** 0.25
    e0_k = (e0_ev * EV_J) / K_B
    phi_l_low = []
    phi_l_high = []
    for gq in GQ_L:
        t_loc = t0 * gq
        u0 = e0_k / t_loc
        jl, jh = bose_j2_bounds(u0)
        t3 = t_loc * t_loc * t_loc
        phi_l_low.append(t3 * jl * (1.0 - 1.0e-13))
        phi_l_high.append(t3 * jh * (1.0 + 1.0e-13))
    phi_r_low = []
    phi_r_high = []
    for gq in GQ_R:
        t_loc = t0 * gq
        if t_loc <= 0.0:
            phi_r_low.append(0.0)
            phi_r_high.append(0.0)
        else:
            u0 = e0_k / t_loc
            jl, jh = bose_j2_bounds(u0)
            t3 = t_loc * t_loc * t_loc
            phi_r_low.append(t3 * jl * (1.0 - 1.0e-13))
            phi_r_high.append(t3 * jh * (1.0 + 1.0e-13))
    sum_low = 0.0
    sum_high = 0.0
    for j in range(len(DW_L_LOW)):
        sum_low += DW_L_LOW[j] * phi_l_low[j]
        sum_high += DW_L_HIGH[j] * phi_l_high[j + 1]
    for j in range(len(DW_R_LOW)):
        sum_low += DW_R_LOW[j] * phi_r_low[j + 1]
        sum_high += DW_R_HIGH[j] * phi_r_high[j]
    return (sum_low * (1.0 - 1.0e-12), sum_high * (1.0 + 1.0e-12))


GL8_NODES = (
    -0.9602898564975363,
    -0.7966664774136267,
    -0.5255324099163290,
    -0.1834346424956498,
    0.1834346424956498,
    0.5255324099163290,
    0.7966664774136267,
    0.9602898564975363,
)
GL8_WEIGHTS = (
    0.1012285362903763,
    0.2223810344533745,
    0.3137066458778873,
    0.3626837833783620,
    0.3626837833783620,
    0.3137066458778873,
    0.2223810344533745,
    0.1012285362903763,
)


def physical_2d_q(m_solar, m_edd, e0_ev, n_rad=80, n_freq=60):
    gm_val = m_solar * G_CONST * M_SUN
    l_edd = 4.0 * math.pi * gm_val * M_P * C_LIGHT / SIGMA_T
    mdot = m_edd * l_edd / (EFF_RAD * C_LIGHT * C_LIGHT)
    r_in = 6.0 * gm_val / (C_LIGHT * C_LIGHT)
    ln_max = math.log(1.0e5)
    d_ln = ln_max / float(n_rad)
    nu_min = (e0_ev * EV_J) / H_PLANCK
    q_tot = 0.0
    for i_r in range(n_rad):
        a_ln = i_r * d_ln
        b_ln = (i_r + 1) * d_ln
        mid_ln = 0.5 * (a_ln + b_ln)
        half_ln = 0.5 * (b_ln - a_ln)
        sub_r = 0.0
        for k_r in range(8):
            ln_x = mid_ln + half_ln * GL8_NODES[k_r]
            r_phys = r_in * math.exp(ln_x)
            t4 = 3.0 * gm_val * mdot * (1.0 - math.sqrt(r_in / r_phys)) / (8.0 * math.pi * SIGMA_SB * (r_phys ** 3))
            if t4 <= 0.0:
                continue
            t_loc = t4 ** 0.25
            u_min = (H_PLANCK * nu_min) / (K_B * t_loc)
            if u_min > 700.0:
                continue
            dt = 1.0 / float(n_freq)
            freq_sum = 0.0
            for i_f in range(n_freq):
                ta = i_f * dt
                tb = (i_f + 1) * dt
                tm = 0.5 * (ta + tb)
                th = 0.5 * (tb - ta)
                sub_f = 0.0
                for k_f in range(8):
                    t_var = tm + th * GL8_NODES[k_f]
                    om_t = 1.0 - t_var
                    u_val = u_min + t_var / om_t
                    if u_val > 700.0:
                        continue
                    nu_val = u_val * K_B * t_loc / H_PLANCK
                    dnu_dt = (K_B * t_loc / H_PLANCK) / (om_t * om_t)
                    phi_nu = (2.0 * math.pi * nu_val * nu_val / (C_LIGHT * C_LIGHT)) / math.expm1(u_val)
                    sub_f += GL8_WEIGHTS[k_f] * phi_nu * dnu_dt
                freq_sum += th * sub_f
            ring_area_jac = 4.0 * math.pi * r_phys * r_phys
            sub_r += GL8_WEIGHTS[k_r] * ring_area_jac * freq_sum
        q_tot += half_ln * sub_r
    return q_tot


def midpoint_q_ratio(s_val):
    il_he, ih_he = stripped_photon_bounds(s_val, E_HE_EV)
    il_h, ih_h = stripped_photon_bounds(s_val, E_H_EV)
    return 0.5 * ((il_he / ih_h) + (ih_he / il_h))


def main():
    print("=== HEBE THIN-DISK H-GAMMA CONTRIBUTION BOUND VERIFICATION ===")

    f_he_nom = F_HE_LENSED / MU_LENS
    s_he_nom = S_HE_LENSED / MU_LENS
    f_he_min = (F_HE_LENSED - 3.0 * S_HE_LENSED) / MU_LENS
    f_he_max = (F_HE_LENSED + 3.0 * S_HE_LENSED) / MU_LENS
    f_hg_min = F_HG_ALIGNED - 3.0 * S_HG_ALIGNED
    f_hg_max = F_HG_ALIGNED + 3.0 * S_HG_ALIGNED

    ratio_obs_nom = f_he_nom / F_HG_ALIGNED
    corners_obs = (
        (f_he_min, f_hg_min),
        (f_he_min, f_hg_max),
        (f_he_max, f_hg_min),
        (f_he_max, f_hg_max),
    )
    ratio_obs_max = max(fh / fg for (fh, fg) in corners_obs)
    assert abs(ratio_obs_max - (f_he_max / f_hg_min)) < 1.0e-15

    print(f"1. Raw & Aligned JWST/NIRSpec Fluxes (unit: 1e-20 erg s^-1 cm^-2, common mu={MU_LENS:.2f}):")
    print(f"   Maiolino+26 Table 1 total HeII 1640 (ap-corr, lensed): {F_HE_LENSED:.2f} +- {S_HE_LENSED:.2f}")
    print(f"   Ubler+26 Table 1 H-gamma 4342 small-ap (ref only):     {F_HG_SMALL_AP:.2f} +- {S_HG_SMALL_AP:.2f}")
    print(f"   Ubler+26 Table 1 H-gamma 4342 right-col (de-lensed):   {F_HG_ALIGNED:.2f} +- {S_HG_ALIGNED:.2f}")
    print(f"   Aligned de-lensed HeII 1640: {f_he_nom:.8f} +- {s_he_nom:.8f} ; +-3s: ({f_he_min:.8f}, {f_he_max:.8f})")
    print(f"   Aligned de-lensed H-gamma:   {F_HG_ALIGNED:.8f} +- {S_HG_ALIGNED:.8f} ; +-3s: ({f_hg_min:.8f}, {f_hg_max:.8f})")
    print(f"   Observed F1640/Fgamma: nominal = {ratio_obs_nom:.8f} ; +-3s max = {ratio_obs_max:.8f}")
    print(f"   Jeon+26 Eq.(12)-(13) conversion factor (L1640/Lgamma)/(QHe/QH) = {CONV_FACTOR:.8f}")

    t0_hot = (C_TEMP4 * 3.0e-5) ** 0.25
    t_max_hot = t0_hot * ((6.0 ** 6 / (7.0 ** 7)) ** 0.25)
    u_global_min = (E_H_EV * EV_J) / (K_B * t_max_hot)
    t_outer_hot = t0_hot * ((1.0 - (1.0e5 ** -0.5)) / 1.0e15) ** 0.25
    u_outer_min = (E_H_EV * EV_J) / (K_B * t_outer_hot)
    bern_gap = abs(bern_primitive(U_SPLIT, 7) - bern_primitive(U_SPLIT, 8)) / J2_SPLIT_LOW
    print("2. Quadrature & Tail Truncation Error Audit:")
    print(f"   Global min E/(k_B T) = {u_global_min:.6f} ; Bose tail rel remainder <= {SPLIT_REL_REM:.3e} ; Bern gap = {bern_gap:.3e}")
    print(f"   Outer edge r = 1e5 R (hottest disk): T = {t_outer_hot:.2f} K, E_H/(k_B T) = {u_outer_min:.2f} (exp(-u) < 1e-160)")

    s_min = 0.03 / 1.0e5
    s_max = 0.30 / 1.0e4
    n_sub = 1200
    s_grid = [s_min * ((s_max / s_min) ** (i / float(n_sub))) for i in range(n_sub + 1)]
    s_grid[0] = s_min
    s_grid[-1] = s_max

    he_bounds = [stripped_photon_bounds(s_val, E_HE_EV) for s_val in s_grid]
    h_bounds = [stripped_photon_bounds(s_val, E_H_EV) for s_val in s_grid]

    sub_enclosures = []
    q_cert_min = float("inf")
    q_cert_max = 0.0
    arg_min_idx = -1

    for i in range(n_sub):
        ql = (he_bounds[i][0] / h_bounds[i + 1][1]) * (1.0 - 1.0e-12)
        qh = (he_bounds[i + 1][1] / h_bounds[i][0]) * (1.0 + 1.0e-12)
        sub_enclosures.append((s_grid[i], s_grid[i + 1], ql, qh))
        if ql < q_cert_min:
            q_cert_min = ql
            arg_min_idx = i
        if qh > q_cert_max:
            q_cert_max = qh

    r_model_min = CONV_FACTOR * q_cert_min
    r_model_max = CONV_FACTOR * q_cert_max
    f_bh_sup_3s = min(1.0, ratio_obs_max / r_model_min)
    f_bh_sup_nom = min(1.0, ratio_obs_nom / r_model_min)

    q_cold_low = he_bounds[0][0] / h_bounds[0][1]
    q_cold_high = he_bounds[0][1] / h_bounds[0][0]
    q_hot_low = he_bounds[-1][0] / h_bounds[-1][1]
    q_hot_high = he_bounds[-1][1] / h_bounds[-1][0]

    print(f"3. Certified 1D Continuous Interval Enclosure (N_sub={n_sub}, s in (3.0e-7, 3.0e-5) M_sun^-1):")
    print(f"   Coldest endpoint s=3.0e-7 QHe/QH in ({q_cold_low:.8f}, {q_cold_high:.8f})")
    print(f"   Hottest endpoint s=3.0e-5 QHe/QH in ({q_hot_low:.8f}, {q_hot_high:.8f})")
    print(f"   Global certified QHe/QH enclosure:      ({q_cert_min:.8f}, {q_cert_max:.8f}) at subinterval #{arg_min_idx}")
    print(f"   Global certified L1640/Lgamma enclosure: ({r_model_min:.8f}, {r_model_max:.8f})")
    print(f"   Global certified BH H-gamma upper bound (nominal fluxes): <= {f_bh_sup_nom:.8f}")
    print(f"   Global certified BH H-gamma upper bound (+-3sigma box):   <= {f_bh_sup_3s:.8f}")

    check_points = (
        ("Corner-Coldest", 1.0e5, 0.03),
        ("Interior-Cool", 7.5e4, 0.045),
        ("Corner-HighM-Highm", 1.0e5, 0.30),
        ("Corner-LowM-Lowm", 1.0e4, 0.03),
        ("Interior-GeomCenter", 10.0 ** 4.5, 0.03 * (10.0 ** 0.5)),
        ("Interior-Hot", 2.0e4, 0.24),
        ("Interior-JeonFid", 1.0e4, 0.25),
        ("Corner-Hottest", 1.0e4, 0.30),
    )

    print("4. Unreduced 2D Physical Integral Cross-Checks & Multi-Disk Mixture Verification:")
    deg_ratios = []
    disk_lines = []
    for label, m_sol, m_acc in check_points:
        qh_2d = physical_2d_q(m_sol, m_acc, E_H_EV)
        qhe_2d = physical_2d_q(m_sol, m_acc, E_HE_EV)
        qr_2d = qhe_2d / qh_2d
        lr_2d = CONV_FACTOR * qr_2d
        f_3s_pt = min(1.0, ratio_obs_max / lr_2d)
        f_nom_pt = min(1.0, ratio_obs_nom / lr_2d)
        s_pt = m_acc / m_sol

        l1640_pt = EPS_HE1640 * (H_PLANCK * C_LIGHT / (LAM_HE_A * 1.0e-10)) * qhe_2d
        lgam_pt = RATIO_HG_HB * EPS_HBETA * (H_PLANCK * C_LIGHT / (LAM_HB_A * 1.0e-10)) * qh_2d
        disk_lines.append((l1640_pt, lgam_pt))

        enclosed_local = False
        for sa, sb, ql, qh in sub_enclosures:
            if sa * (1.0 - 1.0e-14) <= s_pt <= sb * (1.0 + 1.0e-14):
                if ql <= qr_2d <= qh:
                    enclosed_local = True
                break
        assert enclosed_local, f"Local enclosure failed at {label}"
        assert q_cert_min <= qr_2d <= q_cert_max, f"Global enclosure failed at {label}"
        if abs(s_pt - 3.0e-6) < 1.0e-14:
            deg_ratios.append(qr_2d)
        print(
            f"   {label:19s} M={m_sol:8.1f} m={m_acc:6.4f} | QH={qh_2d:.4e} s^-1 | "
            f"QHe/QH={qr_2d:.6f} | L1640/Lg={lr_2d:7.4f} | f_nom={f_nom_pt:.5f} | f_3s={f_3s_pt:.5f}"
        )

    max_deg_spread = max(deg_ratios) - min(deg_ratios)
    assert max_deg_spread < 1.0e-11
    print(f"   m/M scaling invariance check across s=3.0e-6 triple: max |d(QHe/QH)| = {max_deg_spread:.3e}")

    mix_weights = (
        (0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5),
        (0.7, 0.2, 0.0, 0.0, 0.1, 0.0, 0.0, 0.0),
        (0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125),
    )
    for w_vec in mix_weights:
        l_he_mix = sum(w_vec[k] * disk_lines[k][0] for k in range(len(w_vec)))
        l_hg_mix = sum(w_vec[k] * disk_lines[k][1] for k in range(len(w_vec)))
        r_mix = l_he_mix / l_hg_mix
        f_mix_3s = min(1.0, ratio_obs_max / r_mix)
        assert r_mix >= r_model_min and f_mix_3s <= f_bh_sup_3s
    print(f"   Multi-disk non-negative convex mixtures verified: all satisfy R_mix >= {r_model_min:.6f} and f_3s <= {f_bh_sup_3s:.6f}")

    c_t4_cgs = (1.6726e-24 * (2.9979e10 ** 5)) / (144.0 * EFF_RAD * 5.6704e-5 * 6.6525e-25 * 6.674e-8 * 1.989e33)
    he_cgs = stripped_photon_bounds(s_min, E_HE_EV, c_t4_cgs)
    h_cgs = stripped_photon_bounds(s_grid[1], E_H_EV, c_t4_cgs)
    conv_low_wav = (EPS_HE1640 / (RATIO_HG_HB * EPS_HBETA)) * (4861.0 / 1640.5)
    f_sens_3s = ratio_obs_max / (conv_low_wav * (he_cgs[0] / h_cgs[1]))
    assert f_sens_3s < 0.5
    print(f"   Constants/wavelength sensitivity worst-case (4-fig CGS + 4861.0/1640.5 A): f_3s <= {f_sens_3s:.8f}")

    eta_min_cert_3s = 1.0 - 2.0 * f_bh_sup_3s
    q_cold_2d = physical_2d_q(1.0e5, 0.03, E_HE_EV) / physical_2d_q(1.0e5, 0.03, E_H_EV)
    f_exact_cold_3s = ratio_obs_max / (CONV_FACTOR * q_cold_2d)
    f_exact_cold_nom = ratio_obs_nom / (CONV_FACTOR * q_cold_2d)
    eta_exact_3s = 1.0 - 2.0 * f_exact_cold_3s
    eta_exact_nom = 1.0 - 2.0 * f_exact_cold_nom

    def solve_s_crit(target_q):
        lo = -11.0
        hi = -5.0
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            if midpoint_q_ratio(10.0 ** mid) < target_q:
                lo = mid
            else:
                hi = mid
        return 10.0 ** (0.5 * (lo + hi))

    s_crit_3s = solve_s_crit((2.0 * ratio_obs_max) / CONV_FACTOR)
    s_crit_nom = solve_s_crit((2.0 * ratio_obs_nom) / CONV_FACTOR)
    tmax_fac = (6.0 ** 6 / (7.0 ** 7)) ** 0.25
    tmax_3s = ((C_TEMP4 * s_crit_3s) ** 0.25) * tmax_fac
    tmax_nom = ((C_TEMP4 * s_crit_nom) ** 0.25) * tmax_fac

    print("5. Strongest Admissible Extremum, Required HeII Attenuation & Out-of-Domain Counterexamples:")
    print(f"   Strongest admissible combination (M=1e5 M_sun, m=0.03, +3s HeII, -3s Hgamma): f_BH = {f_exact_cold_3s:.6f}")
    print(f"   Certified min relative HeII attenuation to reach f_BH=0.50 (+-3s): eta_He >= {eta_min_cert_3s:.6f} (point: {eta_exact_3s:.6f})")
    print(f"   Relative HeII attenuation to reach f_BH=0.50 (nominal, coldest):   eta_He >= {eta_exact_nom:.6f}")
    print(f"   Out-of-domain thin disk for f_BH=0.50 (+-3s): s_crit = {s_crit_3s:.6e} M_sun^-1 (T_max = {tmax_3s:.1f} K; M={0.03/s_crit_3s:.3e} M_sun at m=0.03)")
    print(f"   Out-of-domain thin disk for f_BH=0.50 (nom):  s_crit = {s_crit_nom:.6e} M_sun^-1 (T_max = {tmax_nom:.1f} K; M={0.03/s_crit_nom:.3e} M_sun at m=0.03)")

    assert f_bh_sup_3s < 0.5, "Adjudication failed: upper bound is not strictly below 0.5"
    print(f"HYPOTHESIS_VERDICT: SUPPORTED (certified global supremum {f_bh_sup_3s:.8f} < 0.50000000)")


if __name__ == "__main__":
    main()
