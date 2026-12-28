import math
import numpy as np
# UC02 Offline Verification: UCAC2 9255556 Uncalibrated Closure Phase
# Dependencies: Python 3 standard library (math) and numpy only
DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi
MAS2RAD = DEG2RAD / 3600000.0
PHI_RAD = -24.62794830 * DEG2RAD
DELTA_RAD = -(52.0 + 20.0 / 60.0 + 34.8 / 3600.0) * DEG2RAD
H_HOURS = (-2.0, 0.0, 2.0)
H_RADS = tuple(h * 15.0 * DEG2RAD for h in H_HOURS)
LAMBDAS = (2.05e-6, 2.20e-6, 2.35e-6)
F_MIN = 10.0 ** (-0.4 * 5.9)
F_MAX = 10.0 ** (-0.4 * 3.7)
DISK_R_MAS = 0.30
STATIONS_TAB = {
    1: np.array([-9.925, -20.335], dtype=np.float64),
    2: np.array([14.887, 30.502], dtype=np.float64),
    3: np.array([44.915, 66.183], dtype=np.float64),
    4: np.array([103.306, 43.999], dtype=np.float64),
}
PQ_RAW = {
    1: (-16.000, -16.000),
    2: (24.000, 24.000),
    3: (64.0013, 47.9725),
    4: (112.000, 8.000),
}
NU_RAD = -18.984 * DEG2RAD
STATIONS_PQ = {
    k: np.array([
        pq[0] * math.cos(NU_RAD) + pq[1] * math.sin(NU_RAD),
        pq[1] * math.cos(NU_RAD) - pq[0] * math.sin(NU_RAD),
    ], dtype=np.float64)
    for k, pq in PQ_RAW.items()
}
TRIANGLES = ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4))
PAIRS_12 = tuple((t, h1, h2) for t in range(4) for h1, h2 in ((0, 1), (0, 2), (1, 2)))
# ----------------------------------------------------------------------
def build_bvecs(st_map):
    bv = np.zeros((4, 3, 3, 2), dtype=np.float64)
    for t_idx, (i, j, k) in enumerate(TRIANGLES):
        for h_idx, h_rad in enumerate(H_RADS):
            ee = np.array([math.cos(h_rad), -math.sin(PHI_RAD) * math.sin(h_rad)])
            en = np.array([
                math.sin(DELTA_RAD) * math.sin(h_rad),
                math.cos(PHI_RAD) * math.cos(DELTA_RAD) + math.sin(PHI_RAD) * math.sin(DELTA_RAD) * math.cos(h_rad),
            ])
            for e_idx, (a, b) in enumerate(((i, j), (j, k), (k, i))):
                base = st_map[b] - st_map[a]
                bv[t_idx, h_idx, e_idx, 0] = float(np.dot(base, ee))
                bv[t_idx, h_idx, e_idx, 1] = float(np.dot(base, en))
    return bv
# ----------------------------------------------------------------------
def build_k_all(bv):
    ka = np.zeros((3, 4, 3, 3, 2), dtype=np.float64)
    for l_idx, lam in enumerate(LAMBDAS):
        ka[l_idx] = (2.0 * math.pi / lam) * bv * MAS2RAD
    return ka
# ----------------------------------------------------------------------
def exact_cp_deg(bv, c_mas, offs_mas, weights, f_val, lam):
    pts_rad = (c_mas[None, :] + offs_mas) * MAS2RAD
    ph = -2.0 * math.pi * np.einsum("thec,kc->thek", bv, pts_rad) / lam
    z = np.einsum("thek,k->the", np.exp(1j * ph), weights)
    cv = 1.0 + f_val * z
    return np.angle(cv[:, :, 0] * cv[:, :, 1] * cv[:, :, 2]) * RAD2DEG
# ----------------------------------------------------------------------
def make_unit_disk_samples():
    pts = [np.array([0.0, 0.0], dtype=np.float64)]
    for rr, na in ((0.5, 12), (1.0, 48)):
        for m in range(na):
            ang = 2.0 * math.pi * m / na
            pts.append(np.array([rr * math.cos(ang), rr * math.sin(ang)], dtype=np.float64))
    return np.array(pts, dtype=np.float64)
# ----------------------------------------------------------------------
UNIT_DISK_PTS = make_unit_disk_samples()
# ----------------------------------------------------------------------
def proj_simplex(v):
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(v) + 1, dtype=np.float64)
    cond = (u - cssv / ind) > 0.0
    rho = int(ind[cond][-1])
    theta = float(cssv[cond][-1]) / float(rho)
    return np.maximum(v - theta, 0.0)
# ----------------------------------------------------------------------
def solve_matrix_game_dual(b24, n_iters=160, burn_in=60):
    row_mins = np.min(b24, axis=1)
    best_row = int(np.argmax(row_mins))
    w_best = np.zeros(24, dtype=np.float64)
    w_best[best_row] = 1.0
    best_val = float(row_mins[best_row])
    step = 0.95 / (float(np.linalg.norm(b24, ord=2)) + 1e-12)
    w = w_best.copy()
    w_bar = w.copy()
    q = np.ones(b24.shape[1], dtype=np.float64) / float(b24.shape[1])
    w_avg = np.zeros(24, dtype=np.float64)
    for it in range(n_iters):
        q = proj_simplex(q - step * (b24.T @ w_bar))
        w_new = proj_simplex(w + step * (b24 @ q))
        w_bar = 2.0 * w_new - w
        w = w_new
        if it >= burn_in:
            w_avg += w
    w_avg /= float(n_iters - burn_in)
    val_cp = float(np.min(w_avg @ b24))
    if val_cp > best_val:
        w_best = w_avg
        best_val = val_cp
    mu = w_best[:12] - w_best[12:]
    l1 = float(np.sum(np.abs(mu)))
    if l1 > 0.0:
        mu = mu / (l1 * (1.0 + 1e-12))
    return mu, best_val
# ----------------------------------------------------------------------
def certify_psi_on_disk(c0_mas, r_eff, a_arr, k_arr, grid_n=30):
    if len(a_arr) == 0:
        return 0.0
    m2 = float(np.sum(np.abs(a_arr) * np.sum(k_arr ** 2, axis=1))) * (1.0 + 1e-12)
    step_half = r_eff / float(grid_n)
    delta_sq = step_half * (1.0 + 1e-12)
    idx_1d = np.arange(grid_n, dtype=np.float64)
    centers_1d = -r_eff + (2.0 * idx_1d + 1.0) * step_half
    gx, gy = np.meshgrid(centers_1d, centers_1d, indexing="ij")
    offsets = np.stack([gx.ravel(), gy.ravel()], axis=-1)
    dx_min = np.maximum(0.0, np.abs(offsets[:, 0]) - delta_sq * (1.0 + 1e-9))
    dy_min = np.maximum(0.0, np.abs(offsets[:, 1]) - delta_sq * (1.0 + 1e-9))
    keep = (dx_min ** 2 + dy_min ** 2) <= (r_eff * (1.0 + 1e-9)) ** 2
    sq_centers = c0_mas[None, :] + offsets[keep]
    ph = sq_centers @ k_arr.T
    cos_ph = np.cos(ph)
    psi_vals = np.sin(ph) @ a_arr
    grad_x = cos_ph @ (a_arr * k_arr[:, 0])
    grad_y = cos_ph @ (a_arr * k_arr[:, 1])
    sq_lbs = psi_vals - (np.abs(grad_x) + np.abs(grad_y)) * delta_sq - m2 * (delta_sq ** 2)
    fp_margin = 1e-11 * (float(np.sum(np.abs(a_arr))) + m2 + 1.0)
    return float(np.min(sq_lbs)) - fp_margin
# ----------------------------------------------------------------------
def nonlinear_lb_from_linear(l_bound, f_lo, f_hi):
    if l_bound <= 0.0:
        return 0.0
    eps_lo = 3.0 * RAD2DEG * (-math.log(1.0 - f_lo) - f_lo)
    eps_hi = 3.0 * RAD2DEG * (-math.log(1.0 - f_hi) - f_hi)
    return min(f_lo * l_bound - eps_lo, f_hi * l_bound - eps_hi) - 1e-12
# ----------------------------------------------------------------------
def build_sine_terms(k_all, coeff_lth):
    a_list = []
    k_list = []
    for l_idx in range(3):
        for t in range(4):
            for h in range(3):
                c_val = float(coeff_lth[l_idx, t, h])
                if abs(c_val) > 1e-15:
                    amp = -RAD2DEG * c_val
                    for e in range(3):
                        a_list.append(amp)
                        k_list.append(k_all[l_idx, t, h, e])
    if not a_list:
        return np.zeros(0, dtype=np.float64), np.zeros((0, 2), dtype=np.float64)
    return np.array(a_list, dtype=np.float64), np.array(k_list, dtype=np.float64)
# ----------------------------------------------------------------------
def certify_subbox(k_all, r_lo, r_hi, p_lo, p_hi, f_lo, f_hi, target_cert, mode):
    r_mid = 0.5 * (r_lo + r_hi)
    p_mid = 0.5 * (p_lo + p_hi)
    dr = max(r_hi - r_mid, r_mid - r_lo) * (1.0 + 1e-12)
    dp_rad = max(p_hi - p_mid, p_mid - p_lo) * DEG2RAD * (1.0 + 1e-12)
    r_eff = (DISK_R_MAS + dr + r_hi * dp_rad) * (1.0 + 1e-12) + 1e-11
    c0 = np.array([r_mid * math.sin(p_mid * DEG2RAD), r_mid * math.cos(p_mid * DEG2RAD)], dtype=np.float64)
    pts = c0[None, :] + r_eff * UNIT_DISK_PTS
    s_all = np.zeros((3, 4, 3, len(pts)), dtype=np.float64)
    for l_idx in range(3):
        ph = np.einsum("thec,pc->thep", k_all[l_idx], pts)
        s_all[l_idx] = -RAD2DEG * np.sum(np.sin(ph), axis=2)
    if mode == "shared_lin":
        d12 = np.zeros((12, len(pts)), dtype=np.float64)
        for l_idx in range(3):
            d12[4 * l_idx : 4 * (l_idx + 1)] = 0.25 * (s_all[l_idx, :, 0, :] - 2.0 * s_all[l_idx, :, 1, :] + s_all[l_idx, :, 2, :])
        b24 = np.vstack([d12, -d12])
        best_row = int(np.argmax(np.min(b24, axis=1)))
        if float(np.min(b24[best_row])) * f_lo > target_cert + 0.008:
            mu = np.zeros(12, dtype=np.float64)
            mu[best_row % 12] = (1.0 - 1e-12) if best_row < 12 else -(1.0 - 1e-12)
            gn = 20
        else:
            mu, _ = solve_matrix_game_dual(b24)
            gn = 26
        l1 = float(np.sum(np.abs(mu)))
        if l1 >= 1.0:
            mu = mu / (l1 * (1.0 + 1e-12))
        coeff = np.zeros((3, 4, 3), dtype=np.float64)
        for l_idx in range(3):
            for t in range(4):
                w = float(mu[4 * l_idx + t])
                coeff[l_idx, t, 0] = 0.25 * w
                coeff[l_idx, t, 1] = -0.50 * w
                coeff[l_idx, t, 2] = 0.25 * w
        a_arr, k_arr = build_sine_terms(k_all, coeff)
        return nonlinear_lb_from_linear(certify_psi_on_disk(c0, r_eff, a_arr, k_arr, grid_n=gn), f_lo, f_hi)
    best_r = 0.0
    for pass_id in (0, 1):
        for l_idx in range(3):
            d12 = np.zeros((12, len(pts)), dtype=np.float64)
            for m_idx, (t, h1, h2) in enumerate(PAIRS_12):
                d12[m_idx] = 0.5 * (s_all[l_idx, t, h1] - s_all[l_idx, t, h2])
            b24 = np.vstack([d12, -d12])
            if pass_id == 0:
                best_row = int(np.argmax(np.min(b24, axis=1)))
                if float(np.min(b24[best_row])) * f_lo <= target_cert + 0.008:
                    continue
                mu = np.zeros(12, dtype=np.float64)
                mu[best_row % 12] = (1.0 - 1e-12) if best_row < 12 else -(1.0 - 1e-12)
                gn = 20
            else:
                mu, est = solve_matrix_game_dual(b24)
                if est <= 1.0:
                    continue
                gn = 32
            l1 = float(np.sum(np.abs(mu)))
            if l1 >= 1.0:
                mu = mu / (l1 * (1.0 + 1e-12))
            coeff = np.zeros((3, 4, 3), dtype=np.float64)
            for m_idx, (t, h1, h2) in enumerate(PAIRS_12):
                coeff[l_idx, t, h1] += 0.5 * mu[m_idx]
                coeff[l_idx, t, h2] -= 0.5 * mu[m_idx]
            a_arr, k_arr = build_sine_terms(k_all, coeff)
            r_lb = nonlinear_lb_from_linear(certify_psi_on_disk(c0, r_eff, a_arr, k_arr, grid_n=gn), f_lo, f_hi)
            if r_lb > best_r:
                best_r = r_lb
            if best_r >= target_cert:
                return best_r
    return best_r
# ----------------------------------------------------------------------
def run_branch_and_bound(k_all, rho_min, rho_max, pa_min, pa_max, nr, npa, f_lo, f_hi, target_cert, max_depth, mode):
    pad = 1e-12
    r_edges = [rho_min + (rho_max - rho_min) * i / float(nr) for i in range(nr + 1)]
    r_edges[0] = rho_min - pad
    r_edges[-1] = rho_max + pad
    p_edges = [pa_min + (pa_max - pa_min) * j / float(npa) for j in range(npa + 1)]
    p_edges[0] = pa_min - pad
    p_edges[-1] = pa_max + pad
    assert r_edges[0] <= rho_min and r_edges[-1] >= rho_max
    assert p_edges[0] <= pa_min and p_edges[-1] >= pa_max
    queue = []
    for i in range(nr):
        assert r_edges[i] < r_edges[i + 1]
        for j in range(npa):
            assert p_edges[j] < p_edges[j + 1]
            queue.append((r_edges[i], r_edges[i + 1], p_edges[j], p_edges[j + 1], 0))
    global_lb = 999.0
    worst_box = None
    n_eval = 0
    n_leaves = 0
    area_covered = 0.0
    while queue:
        rl, rh, pl, ph_ang, dep = queue.pop()
        n_eval += 1
        lb = certify_subbox(k_all, rl, rh, pl, ph_ang, f_lo, f_hi, target_cert, mode)
        if lb >= target_cert or dep >= max_depth:
            n_leaves += 1
            area_covered += (rh - rl) * (ph_ang - pl)
            if lb < global_lb:
                global_lb = lb
                worst_box = (rl, rh, pl, ph_ang, dep)
        else:
            rm = 0.5 * (rl + rh)
            pm = 0.5 * (pl + ph_ang)
            assert rl < rm < rh and pl < pm < ph_ang
            queue.append((rl, rm, pl, pm, dep + 1))
            queue.append((rl, rm, pm, ph_ang, dep + 1))
            queue.append((rm, rh, pl, pm, dep + 1))
            queue.append((rm, rh, pm, ph_ang, dep + 1))
    expected_area = (r_edges[-1] - r_edges[0]) * (p_edges[-1] - p_edges[0])
    assert abs(area_covered - expected_area) < 1e-9
    return global_lb, n_eval, n_leaves, area_covered, worst_box
# ----------------------------------------------------------------------
def main():
    bv_tab = build_bvecs(STATIONS_TAB)
    bv_pq = build_bvecs(STATIONS_PQ)
    k_tab = build_k_all(bv_tab)
    k_pq = build_k_all(bv_pq)
    print("=== UC02 OFFLINE VERIFICATION REPORT: UCAC2 9255556 ===")
    max_st_diff_mm = max(float(np.max(np.abs(STATIONS_TAB[i] - STATIONS_PQ[i]))) * 1000.0 for i in range(1, 5))
    max_base_deg = math.asin(F_MAX) * RAD2DEG
    print(f"F_MIN (D=5.9) = {F_MIN:.8e}, F_MAX (D=3.7) = {F_MAX:.8e}")
    print(f"Station convention max |tabulated - PQ_derived| = {max_st_diff_mm:.3f} mm")
    print(f"No-phase-wrap check: max |arg(C_ij)| <= {max_base_deg:.6f} deg, 3-edge sum <= {3.0 * max_base_deg:.6f} deg < 180 deg")
    lb_main, ne_main, nl_main, ar_main, wb_main = run_branch_and_bound(k_tab, 8.6, 19.6, 260.0, 277.0, 44, 34, F_MIN, F_MAX, 0.203, 5, "const")
    lb_inner, ne_in, nl_in, _, _ = run_branch_and_bound(k_tab, 10.9, 16.7, 266.0, 274.0, 29, 16, F_MIN, F_MAX, 0.203, 5, "const")
    lb_pq, _, _, _, _ = run_branch_and_bound(k_pq, 8.6, 19.6, 260.0, 277.0, 44, 34, F_MIN, F_MAX, 0.203, 5, "const")
    print("--- [1] MAIN PROBLEM (UNKNOWN CONSTANT ZERO POINTS a_{t,lam}) ---")
    print(f"Full sector [8.6,19.6]x[260,277] (tabulated EN): R_const >= {lb_main:.6f} deg (evals={ne_main}, leaves={nl_main}, area={ar_main:.6f})")
    print(f"Worst certified leaf box: rho in [{wb_main[0]:.6f}, {wb_main[1]:.6f}], PA in [{wb_main[2]:.6f}, {wb_main[3]:.6f}], depth={wb_main[4]}")
    print(f"Inner 1-sigma sector [10.9,16.7]x[266,274] (Guillochon 11-17 mas): R_const >= {lb_inner:.6f} deg (evals={ne_in}, leaves={nl_in})")
    print(f"Full sector [8.6,19.6]x[260,277] (PQ-derived EN): R_const >= {lb_pq:.6f} deg")
    assert lb_main > 0.10 and lb_inner > 0.10 and lb_pq > 0.10
    c_ub = np.array([16.6950 * math.sin(272.5 * DEG2RAD), 16.6950 * math.cos(272.5 * DEG2RAD)], dtype=np.float64)
    offs_ub = [
        np.array([[0.289500, -0.077550], [0.292600, -0.064850]], dtype=np.float64),
        np.array([[0.229600, -0.192650], [0.237800, -0.182450]], dtype=np.float64),
        np.array([[-0.295200, 0.052050]], dtype=np.float64),
    ]
    wts_ub = [
        np.array([0.262225, 0.737775], dtype=np.float64),
        np.array([0.635416, 0.364584], dtype=np.float64),
        np.array([1.0], dtype=np.float64),
    ]
    max_ub_const = 0.0
    for l_idx, lam in enumerate(LAMBDAS):
        for row_o in offs_ub[l_idx]:
            assert float(np.linalg.norm(row_o)) <= DISK_R_MAS
        assert abs(float(np.sum(wts_ub[l_idx])) - 1.0) < 1e-12
        cp_u = exact_cp_deg(bv_tab, c_ub, offs_ub[l_idx], wts_ub[l_idx], F_MIN, lam)
        r_u = float(np.max(0.5 * (np.max(cp_u, axis=1) - np.min(cp_u, axis=1))))
        if r_u > max_ub_const:
            max_ub_const = r_u
    print(f"Main problem adversarial upper-bound witness (rho=16.6950, PA=272.5000): R_const <= {max_ub_const:.6f} deg")
    print(f"Main problem verdict: SUPPORTED ({lb_main:.6f} deg <= R_const <= {max_ub_const:.6f} deg, strictly > 0.10 deg)")
    print("--- [2] SECONDARY PROBLEM (INDEPENDENT LINEAR DRIFTS a_{t,lam} + b_{t,lam} H) ---")
    rho_ce = 16.5025
    pa_ce = 271.5500
    c_ce = np.array([rho_ce * math.sin(pa_ce * DEG2RAD), rho_ce * math.cos(pa_ce * DEG2RAD)], dtype=np.float64)
    offs_ce = [
        np.array([[0.27068533, 0.12911028]], dtype=np.float64),
        np.array([[0.12341316, -0.27332984]], dtype=np.float64),
        np.array([[-0.26504131, -0.14033215]], dtype=np.float64),
    ]
    wts_ce = [np.array([1.0], dtype=np.float64) for _ in range(3)]
    print(f"Counterexample center: rho={rho_ce:.6f} mas, PA={pa_ce:.6f} deg, c=({c_ce[0]:+.8f}, {c_ce[1]:+.8f}) mas")
    max_ce_tab = 0.0
    max_ce_pq = 0.0
    for l_idx, lam in enumerate(LAMBDAS):
        norm_o = float(np.linalg.norm(offs_ce[l_idx][0]))
        assert norm_o <= DISK_R_MAS
        star_xy = c_ce + offs_ce[l_idx][0]
        print(f"lam={lam * 1e6:.2f} um: star=({star_xy[0]:+.8f}, {star_xy[1]:+.8f}) mas, |x-c|={norm_o:.8f} mas, w=1.0, f={F_MIN:.8e}")
        cp_mat = exact_cp_deg(bv_tab, c_ce, offs_ce[l_idx], wts_ce[l_idx], F_MIN, lam)
        cp_pq = exact_cp_deg(bv_pq, c_ce, offs_ce[l_idx], wts_ce[l_idx], F_MIN, lam)
        for t_idx, tri in enumerate(TRIANGLES):
            ym2, y0, yp2 = float(cp_mat[t_idx, 0]), float(cp_mat[t_idx, 1]), float(cp_mat[t_idx, 2])
            a_fit = 0.25 * (ym2 + 2.0 * y0 + yp2)
            b_fit = 0.25 * (yp2 - ym2)
            rm2 = ym2 - (a_fit - 2.0 * b_fit)
            r0 = y0 - a_fit
            rp2 = yp2 - (a_fit + 2.0 * b_fit)
            cheb = 0.25 * abs(ym2 - 2.0 * y0 + yp2)
            rmax_t = max(abs(rm2), abs(r0), abs(rp2))
            assert abs(rmax_t - cheb) < 1e-13
            if rmax_t > max_ce_tab:
                max_ce_tab = rmax_t
            cheb_pq = 0.25 * abs(float(cp_pq[t_idx, 0]) - 2.0 * float(cp_pq[t_idx, 1]) + float(cp_pq[t_idx, 2]))
            if cheb_pq > max_ce_pq:
                max_ce_pq = cheb_pq
            print(f"  Tri {tri}: CP=({ym2:+.6f}, {y0:+.6f}, {yp2:+.6f}) deg | a={a_fit:+.6f}, b={b_fit:+.6f} | res=({rm2:+.6f}, {r0:+.6f}, {rp2:+.6f}) deg")
    assert max_ce_tab <= 0.10 and max_ce_pq <= 0.10
    print(f"Max over all 36 linear-drift residuals: {max_ce_tab:.6f} deg (tabulated EN), {max_ce_pq:.6f} deg (PQ EN) <= 0.10 deg")
    print("Secondary problem verdict (independent p_lam): REFUTED")
    print("--- [3] SHARED ACHROMATIC DISTRIBUTION CASE (p_1 = p_2 = p_3 = p) ---")
    lb_sh_lin, ne_sh, nl_sh, _, _ = run_branch_and_bound(k_tab, 8.6, 19.6, 260.0, 277.0, 44, 34, F_MIN, F_MAX, 0.120, 3, "shared_lin")
    c_sh = np.array([16.6300 * math.sin(272.2 * DEG2RAD), 16.6300 * math.cos(272.2 * DEG2RAD)], dtype=np.float64)
    offs_sh = np.array([[-0.034800, 0.297800], [-0.052050, 0.295300], [0.086000, -0.287250]], dtype=np.float64)
    wts_sh = np.array([0.037871, 0.535398, 0.426731], dtype=np.float64)
    for row_s in offs_sh:
        assert float(np.linalg.norm(row_s)) <= DISK_R_MAS
    assert abs(float(np.sum(wts_sh)) - 1.0) < 1e-12
    ub_sh_const = 0.0
    ub_sh_lin = 0.0
    for lam in LAMBDAS:
        cp_s = exact_cp_deg(bv_tab, c_sh, offs_sh, wts_sh, F_MIN, lam)
        ub_sh_const = max(ub_sh_const, float(np.max(0.5 * (np.max(cp_s, axis=1) - np.min(cp_s, axis=1)))))
        ub_sh_lin = max(ub_sh_lin, float(np.max(0.25 * np.abs(cp_s[:, 0] - 2.0 * cp_s[:, 1] + cp_s[:, 2]))))
    assert lb_sh_lin > 0.10
    print(f"Shared achromatic linear-drift continuous lower bound: R_lin_shared >= {lb_sh_lin:.6f} deg > 0.10 deg (evals={ne_sh}, leaves={nl_sh})")
    print(f"Shared achromatic 3-star witness (rho=16.6300, PA=272.2000): R_const_shared={ub_sh_const:.6f} deg, R_lin_shared={ub_sh_lin:.6f} deg")
    print("--- [4] INTENSITY BOUNDARY & TOLERABLE ADDITIONAL BOUNDED ERROR ---")
    f_d666 = 10.0 ** (-0.4 * 6.660)
    lb_d666, _, _, _, _ = run_branch_and_bound(k_tab, 8.6, 19.6, 260.0, 277.0, 44, 34, f_d666, F_MAX, 0.1005, 5, "const")
    f_d67105 = 10.0 ** (-0.4 * 6.7105)
    ub_d67105 = max(
        float(np.max(0.5 * (
            np.max(exact_cp_deg(bv_tab, c_ub, offs_ub[l], wts_ub[l], f_d67105, LAMBDAS[l]), axis=1)
            - np.min(exact_cp_deg(bv_tab, c_ub, offs_ub[l], wts_ub[l], f_d67105, LAMBDAS[l]), axis=1)
        )))
        for l in range(3)
    )
    assert lb_d666 > 0.10 and ub_d67105 < 0.10
    print(f"Intensity boundary bracket: R_const(D=6.660) >= {lb_d666:.6f} deg > 0.10 deg; witness at D=6.7105 gives {ub_d67105:.6f} deg < 0.10 deg")
    print("Certified D_crit in [6.6600, 6.7105] mag (point estimate 6.7101 mag, f_crit approx 2.0700e-03)")
    print(f"Tolerable per-epoch bounded additive error |e_{{t,lam}}(H)| < {lb_main - 0.10:.6f} deg (certified) [up to {max_ub_const - 0.10:.6f} deg vs witness]")
    print("--- [5] REAL GRAVITY PERTURBATION CHECKS (AT WORST SEPARATION rho=19.6 mas) ---")
    c_far = np.array([19.6 * math.sin(270.0 * DEG2RAD), 19.6 * math.cos(270.0 * DEG2RAD)], dtype=np.float64)
    gl_x, gl_w = np.polynomial.legendre.leggauss(15)
    bdx = np.einsum("thec,c->the", bv_tab, c_far * MAS2RAD)
    for r_spec in (22.0, 500.0, 4000.0):
        max_bw = 0.0
        for lam in LAMBDAS:
            cp0 = exact_cp_deg(bv_tab, c_far, np.zeros((1, 2)), np.array([1.0]), F_MIN, lam)
            z_sm = sum(0.5 * float(sw) * np.exp(-2j * math.pi * bdx / (lam * (1.0 + 0.5 * float(sx) / r_spec))) for sx, sw in zip(gl_x, gl_w))
            cv = 1.0 + F_MIN * z_sm
            cps = np.angle(cv[:, :, 0] * cv[:, :, 1] * cv[:, :, 2]) * RAD2DEG
            max_bw = max(max_bw, float(np.max(np.abs(cps - cp0))))
        print(f"Bandwidth smearing R={int(r_spec):4d} (D=5.9): max |dCP| = {max_bw:.6f} deg")
    for dt_sec in (30.0, 100.0, 900.0):
        dt_hr = dt_sec / 3600.0
        max_tm = 0.0
        for lam in LAMBDAS:
            cp0 = exact_cp_deg(bv_tab, c_far, np.zeros((1, 2)), np.array([1.0]), F_MIN, lam)
            z_tm = np.zeros((4, 3, 3), dtype=np.complex128)
            for sx, sw in zip(gl_x, gl_w):
                bv_s = np.zeros((4, 3, 3, 2), dtype=np.float64)
                for t_idx, (i, j, k) in enumerate(TRIANGLES):
                    for h_idx, h0 in enumerate(H_HOURS):
                        hs = (h0 + 0.5 * dt_hr * float(sx)) * 15.0 * DEG2RAD
                        ee = np.array([math.cos(hs), -math.sin(PHI_RAD) * math.sin(hs)])
                        en = np.array([
                            math.sin(DELTA_RAD) * math.sin(hs),
                            math.cos(PHI_RAD) * math.cos(DELTA_RAD) + math.sin(PHI_RAD) * math.sin(DELTA_RAD) * math.cos(hs),
                        ])
                        for e_idx, (a, b) in enumerate(((i, j), (j, k), (k, i))):
                            base = STATIONS_TAB[b] - STATIONS_TAB[a]
                            bv_s[t_idx, h_idx, e_idx] = (float(np.dot(base, ee)), float(np.dot(base, en)))
                z_tm += 0.5 * float(sw) * np.exp(-2j * math.pi * np.einsum("thec,c->the", bv_s, c_far * MAS2RAD) / lam)
            cv = 1.0 + F_MIN * z_tm
            cps = np.angle(cv[:, :, 0] * cv[:, :, 1] * cv[:, :, 2]) * RAD2DEG
            max_tm = max(max_tm, float(np.max(np.abs(cps - cp0))))
        print(f"Temporal integration smearing dt={int(dt_sec):3d} s (D=5.9): max |dCP| = {max_tm:.6f} deg")
    print("ALL VERIFICATION ASSERTIONS PASSED.")
# ----------------------------------------------------------------------
if __name__ == "__main__":
    main()
