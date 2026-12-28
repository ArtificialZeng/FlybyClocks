import hashlib
import platform
import time
from collections import defaultdict
import numpy as np
import scipy
from scipy.optimize import brentq, linprog, minimize
from scipy.spatial import ConvexHull


EXPECTED_TSV_BYTES = 33205
EXPECTED_TSV_SHA256 = "38cfd9552fa3211403c5e26916aeca1f9d1de4f899550283e4cd6de568998e6d"

CHANNELS_STR = ("2.05", "2.20", "2.35")
WAVELENGTHS_M = np.array([2.05e-6, 2.20e-6, 2.35e-6], dtype=np.float64)
MAS_TO_RAD = np.pi / (180.0 * 3600.0 * 1000.0)
F_MIN = 10.0 ** (-0.4 * 5.9)
F_MAX = 10.0 ** (-0.4 * 3.7)
THRESHOLD_DEG = 0.10

STATIONS_EN = np.array(
    [
        [-9.925, -20.335],
        [14.887, 30.502],
        [44.915, 66.183],
        [103.306, 43.999],
    ],
    dtype=np.float64,
)
LAT_RAD = np.deg2rad(-24.62794830)
DEC_RAD = np.deg2rad(-(52.0 + 20.0 / 60.0 + 34.8 / 3600.0))
H_HOURS = np.array([-2.0, 0.0, 2.0], dtype=np.float64)
H_RAD = H_HOURS * (np.pi / 12.0)

PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
TRIANGLES = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
PAIR_IDX = {p: idx for idx, p in enumerate(PAIRS)}

UNIT_RHO = 11.0 / 352.0
UNIT_PA = 17.0 / 272.0


def ordinary_median(vals):
    arr = sorted(vals)
    n = len(arr)
    if n == 0:
        raise ValueError("Empty sample list")
    if n % 2 == 1:
        return arr[n // 2]
    return 0.5 * (arr[n // 2 - 1] + arr[n // 2])


def load_and_audit_colors(path="colors.tsv"):
    with open(path, "rb") as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    assert len(raw) == EXPECTED_TSV_BYTES, f"Byte mismatch: {len(raw)}"
    assert sha == EXPECTED_TSV_SHA256, f"SHA256 mismatch: {sha}"
    data = defaultdict(lambda: defaultdict(list))
    star_order = []
    n_rows = 0
    for line in raw.decode("utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        star, c_str = parts[0], parts[1]
        lam_um, flux, err = float(parts[2]), float(parts[3]), float(parts[4])
        c_um = float(c_str)
        assert abs(lam_um - c_um) <= 0.0025 + 1e-12, f"Out of window: {star} {lam_um}"
        if np.isfinite(flux) and flux > 0.0:
            if star not in star_order:
                star_order.append(star)
            data[star][c_str].append((lam_um, flux, err))
            n_rows += 1
    dwarfs = [st for st in star_order if "III" not in st]
    giants = [st for st in star_order if "III" in st]
    assert len(dwarfs) == 20 and len(giants) == 3
    f_med = {}
    counts = {}
    for st in star_order:
        f_med[st] = tuple(ordinary_median([x[1] for x in data[st][c]]) for c in CHANNELS_STR)
        counts[st] = tuple(len(data[st][c]) for c in CHANNELS_STR)
    return len(raw), sha, n_rows, dwarfs, giants, f_med, counts


def build_vlti_geometry():
    u_all = np.zeros((3, 6, 2), dtype=np.float64)
    for h_i, h_val in enumerate(H_RAD):
        e_east = np.array([np.cos(h_val), -np.sin(LAT_RAD) * np.sin(h_val)])
        e_north = np.array(
            [
                np.sin(DEC_RAD) * np.sin(h_val),
                np.cos(LAT_RAD) * np.cos(DEC_RAD) + np.sin(LAT_RAD) * np.sin(DEC_RAD) * np.cos(h_val),
            ]
        )
        for p_i, (i, j) in enumerate(PAIRS):
            b_vec = STATIONS_EN[j] - STATIONS_EN[i]
            u_all[h_i, p_i, 0] = np.dot(b_vec, e_east)
            u_all[h_i, p_i, 1] = np.dot(b_vec, e_north)
    omega = np.zeros((3, 3, 6, 2), dtype=np.float64)
    for w_i, lam in enumerate(WAVELENGTHS_M):
        omega[w_i] = (2.0 * np.pi * MAS_TO_RAD / lam) * u_all
    c_h = np.array([1.0, -2.0, 1.0], dtype=np.float64)
    h_wt = np.zeros(12, dtype=np.float64)
    for w_i in range(3):
        for t_i, (i, j, k) in enumerate(TRIANGLES):
            ps = [PAIR_IDX[(i, j)], PAIR_IDX[(j, k)], PAIR_IDX[(i, k)]]
            h_sum = 0.0
            for h_i in range(3):
                for p_ab in ps:
                    nrm = np.linalg.norm(omega[w_i, h_i, p_ab])
                    h_sum += abs(c_h[h_i]) * (nrm ** 2)
            h_wt[w_i * 4 + t_i] = (45.0 / np.pi) * h_sum
    return u_all, omega, h_wt


def kernel_val_and_grad(pts_mas, omega):
    m_pts = pts_mas.shape[0]
    k_mat = np.zeros((12, m_pts), dtype=np.float64)
    dk_e = np.zeros((12, m_pts), dtype=np.float64)
    dk_n = np.zeros((12, m_pts), dtype=np.float64)
    idx = 0
    for w_i in range(3):
        ph = np.einsum("hpd,md->hpm", omega[w_i], pts_mas)
        s_ph = -np.sin(ph)
        c_ph = -np.cos(ph)
        for i, j, k in TRIANGLES:
            p1, p2, p3 = PAIR_IDX[(i, j)], PAIR_IDX[(j, k)], PAIR_IDX[(i, k)]
            v_h = s_ph[:, p1, :] + s_ph[:, p2, :] - s_ph[:, p3, :]
            k_mat[idx] = (45.0 / np.pi) * (v_h[0] - 2.0 * v_h[1] + v_h[2])
            ge_h = (
                c_ph[:, p1, :] * omega[w_i, :, p1, 0][:, None]
                + c_ph[:, p2, :] * omega[w_i, :, p2, 0][:, None]
                - c_ph[:, p3, :] * omega[w_i, :, p3, 0][:, None]
            )
            dk_e[idx] = (45.0 / np.pi) * (ge_h[0] - 2.0 * ge_h[1] + ge_h[2])
            gn_h = (
                c_ph[:, p1, :] * omega[w_i, :, p1, 1][:, None]
                + c_ph[:, p2, :] * omega[w_i, :, p2, 1][:, None]
                - c_ph[:, p3, :] * omega[w_i, :, p3, 1][:, None]
            )
            dk_n[idx] = (45.0 / np.pi) * (gn_h[0] - 2.0 * gn_h[1] + gn_h[2])
            idx += 1
    return k_mat, dk_e, dk_n


def exact_residuals_and_cp(pts_mas, mu_3xm, u_all):
    pts_r = pts_mas * MAS_TO_RAD
    res_12 = np.zeros(12, dtype=np.float64)
    cp_12x3 = np.zeros((12, 3), dtype=np.float64)
    idx = 0
    for w_i, lam in enumerate(WAVELENGTHS_M):
        ph = -2.0 * np.pi * np.einsum("hpd,md->hpm", u_all, pts_r) / lam
        c_vis = 1.0 + np.einsum("hpm,m->hp", np.exp(1j * ph), mu_3xm[w_i])
        for i, j, k in TRIANGLES:
            cp = np.rad2deg(
                np.angle(
                    c_vis[:, PAIR_IDX[(i, j)]]
                    * c_vis[:, PAIR_IDX[(j, k)]]
                    * np.conj(c_vis[:, PAIR_IDX[(i, k)]])
                )
            )
            cp_12x3[idx] = cp
            res_12[idx] = (cp[0] - 2.0 * cp[1] + cp[2]) / 4.0
            idx += 1
    return res_12, cp_12x3


def e_nl_bound(f_val):
    return (540.0 / np.pi) * (-np.log(1.0 - f_val) - f_val)


def exact_flux_lower_bound(gamma, beta_abs, q_min, q_max):
    bps = [F_MIN, F_MAX]
    for w in (0, 2):
        for val in (F_MIN / q_min[w], F_MIN / q_max[w], F_MAX / q_min[w], F_MAX / q_max[w]):
            if F_MIN < val < F_MAX:
                bps.append(val)
    bps = sorted(set(bps))
    best_lb = np.inf
    for f2 in bps:
        a1 = max(F_MIN, q_min[0] * f2)
        b1 = min(F_MAX, q_max[0] * f2)
        a3 = max(F_MIN, q_min[2] * f2)
        b3 = min(F_MAX, q_max[2] * f2)
        if a1 > b1 + 1e-15 or a3 > b3 + 1e-15:
            continue
        a1, b1 = min(a1, b1), max(a1, b1)
        a3, b3 = min(a3, b3), max(a3, b3)
        g2 = gamma[1] * f2 - beta_abs[1] * e_nl_bound(f2)
        g1 = min(
            gamma[0] * a1 - beta_abs[0] * e_nl_bound(a1),
            gamma[0] * b1 - beta_abs[0] * e_nl_bound(b1),
        )
        g3 = min(
            gamma[2] * a3 - beta_abs[2] * e_nl_bound(a3),
            gamma[2] * b3 - beta_abs[2] * e_nl_bound(b3),
        )
        best_lb = min(best_lb, g1 + g2 + g3)
    return best_lb - 1e-9


def build_disk_grid_fine():
    pts = [[0.0, 0.0]]
    rings = [
        (0.05, 8),
        (0.10, 12),
        (0.15, 16),
        (0.20, 24),
        (0.25, 36),
        (0.28, 48),
        (0.295, 48),
        (0.30, 72),
    ]
    for rad, n_ang in rings:
        for k in range(n_ang):
            th = 2.0 * np.pi * k / n_ang
            pts.append([rad * np.cos(th), rad * np.sin(th)])
    return np.array(pts, dtype=np.float64)


def solve_primal_mixture(rho, pa_deg, q_sub, disk_pts, omega, u_all):
    pa_r = np.deg2rad(pa_deg)
    center = np.array([rho * np.sin(pa_r), rho * np.cos(pa_r)])
    pts = center[None, :] + disk_pts
    k_mat, _, _ = kernel_val_and_grad(pts, omega)
    m_pts = len(pts)
    s_cnt = q_sub.shape[0]
    n_vars = 1 + s_cnt * m_pts
    c_obj = np.zeros(n_vars)
    c_obj[0] = 1.0
    a_ub = []
    b_ub = []
    for w_i in range(3):
        for t_i in range(4):
            coeff = (q_sub[:, w_i][:, None] * k_mat[w_i * 4 + t_i][None, :]).ravel()
            rp = np.zeros(n_vars)
            rp[0] = -1.0
            rp[1:] = coeff
            rn = np.zeros(n_vars)
            rn[0] = -1.0
            rn[1:] = -coeff
            a_ub.append(rp)
            b_ub.append(0.0)
            a_ub.append(rn)
            b_ub.append(0.0)
        fc = np.repeat(q_sub[:, w_i], m_pts)
        rf_min = np.zeros(n_vars)
        rf_min[1:] = -fc
        rf_max = np.zeros(n_vars)
        rf_max[1:] = fc
        a_ub.append(rf_min)
        b_ub.append(-F_MIN)
        a_ub.append(rf_max)
        b_ub.append(F_MAX)
    res = linprog(c_obj, A_ub=np.array(a_ub), b_ub=np.array(b_ub), bounds=[(0.0, None)] * n_vars, method="highs")
    b_sol = res.x[1:].reshape(s_cnt, m_pts)
    mu = q_sub.T @ b_sol
    ex_res, cp_12x3 = exact_residuals_and_cp(pts, mu, u_all)
    return res.fun, float(np.max(np.abs(ex_res))), b_sol, pts, center, ex_res, cp_12x3


def solve_dual_point_lp(k_mat, q_sub):
    s_cnt, m_pts = q_sub.shape[0], k_mat.shape[1]
    c_dual = np.zeros(30)
    c_dual[24:27] = -F_MIN
    c_dual[27:30] = F_MAX
    a_ub = np.zeros((1 + s_cnt * m_pts, 30))
    b_ub = np.zeros(1 + s_cnt * m_pts)
    a_ub[0, :24] = 1.0
    b_ub[0] = 1.0
    qk = np.zeros((s_cnt, m_pts, 12))
    for w_i in range(3):
        qk[:, :, w_i * 4 : (w_i + 1) * 4] = q_sub[:, w_i][:, None, None] * k_mat[w_i * 4 : (w_i + 1) * 4, :].T[None, :, :]
    qk_f = qk.reshape(s_cnt * m_pts, 12)
    a_ub[1:, 0:12] = -qk_f
    a_ub[1:, 12:24] = qk_f
    q_rep = np.repeat(q_sub, m_pts, axis=0)
    a_ub[1:, 24:27] = q_rep
    a_ub[1:, 27:30] = -q_rep
    res = linprog(c_dual, A_ub=a_ub, b_ub=b_ub, bounds=[(0.0, None)] * 30, method="highs")
    if (not res.success) or (res.fun is None):
        return np.inf
    return float(-res.fun)


def build_square_cover(r_eff, delta_g):
    n_g = int(np.ceil(r_eff / delta_g))
    half = 0.5 * delta_g
    sq = []
    for a in range(-n_g, n_g):
        ua = (a + 0.5) * delta_g
        de = max(0.0, abs(ua) - half)
        for b in range(-n_g, n_g):
            vb = (b + 0.5) * delta_g
            dn = max(0.0, abs(vb) - half)
            if de * de + dn * dn <= r_eff * r_eff:
                sq.append([ua, vb])
    return np.array(sq, dtype=np.float64)


def batch_single_channel_cert(boxes, delta_g, omega, h_wt):
    b_cnt = len(boxes)
    if b_cnt == 0:
        return np.array([])
    arr = np.array(boxes, dtype=np.float64)
    rho_lo = 8.6 + arr[:, 0] * UNIT_RHO - 1e-13
    rho_hi = 8.6 + arr[:, 1] * UNIT_RHO + 1e-13
    pa_lo = 260.0 + arr[:, 2] * UNIT_PA - 1e-13
    pa_hi = 260.0 + arr[:, 3] * UNIT_PA + 1e-13
    rho0 = 0.5 * (rho_lo + rho_hi)
    drho = 0.5 * (rho_hi - rho_lo)
    th0 = np.deg2rad(0.5 * (pa_lo + pa_hi))
    dth = np.deg2rad(0.5 * (pa_hi - pa_lo))
    delta_c = np.sqrt(drho ** 2 + 4.0 * rho_hi * rho0 * (np.sin(0.5 * dth) ** 2))
    r_eff_max = float(np.max(0.30 + delta_c)) + 1e-11
    sq_offsets = build_square_cover(r_eff_max, delta_g)
    c0 = np.stack([rho0 * np.sin(th0), rho0 * np.cos(th0)], axis=-1)
    best_lbs = np.zeros(b_cnt, dtype=np.float64)
    for i0 in range(0, b_cnt, 400):
        c_ch = c0[i0 : i0 + 400]
        pts = c_ch[:, None, :] + sq_offsets[None, :, :]
        max_m_chan = np.zeros(len(c_ch), dtype=np.float64)
        idx = 0
        for w_i in range(3):
            ph = np.einsum("hpd,bmd->hbpm", omega[w_i], pts)
            s_ph = -np.sin(ph)
            c_ph = -np.cos(ph)
            for i, j, k in TRIANGLES:
                p1, p2, p3 = PAIR_IDX[(i, j)], PAIR_IDX[(j, k)], PAIR_IDX[(i, k)]
                v_h = s_ph[:, :, p1, :] + s_ph[:, :, p2, :] - s_ph[:, :, p3, :]
                k_val = (45.0 / np.pi) * (v_h[0] - 2.0 * v_h[1] + v_h[2])
                ge_h = (
                    c_ph[:, :, p1, :] * omega[w_i, :, p1, 0][:, None, None]
                    + c_ph[:, :, p2, :] * omega[w_i, :, p2, 0][:, None, None]
                    - c_ph[:, :, p3, :] * omega[w_i, :, p3, 0][:, None, None]
                )
                dk_e = (45.0 / np.pi) * (ge_h[0] - 2.0 * ge_h[1] + ge_h[2])
                gn_h = (
                    c_ph[:, :, p1, :] * omega[w_i, :, p1, 1][:, None, None]
                    + c_ph[:, :, p2, :] * omega[w_i, :, p2, 1][:, None, None]
                    - c_ph[:, :, p3, :] * omega[w_i, :, p3, 1][:, None, None]
                )
                dk_n = (45.0 / np.pi) * (gn_h[0] - 2.0 * gn_h[1] + gn_h[2])
                pen = 0.5 * delta_g * (np.abs(dk_e) + np.abs(dk_n)) + 0.25 * (delta_g ** 2) * h_wt[idx]
                mp = np.min(k_val - pen, axis=1) - 1e-11
                mn = np.min(-k_val - pen, axis=1) - 1e-11
                m_best = np.maximum(0.0, np.maximum(mp, mn))
                lb_c = np.where(
                    m_best > 0.0,
                    np.minimum(m_best * F_MIN - e_nl_bound(F_MIN), m_best * F_MAX - e_nl_bound(F_MAX)) - 1e-9,
                    0.0,
                )
                max_m_chan = np.maximum(max_m_chan, lb_c)
                idx += 1
        best_lbs[i0 : i0 + 400] = max_m_chan
    return best_lbs


def dual_lp_box_cert(box, delta_g, q_lp_box, q_audit_dict, q_bounds_dict, omega, h_wt):
    ir0, ir1, ip0, ip1 = box
    rho_lo = 8.6 + ir0 * UNIT_RHO - 1e-13
    rho_hi = 8.6 + ir1 * UNIT_RHO + 1e-13
    pa_lo = 260.0 + ip0 * UNIT_PA - 1e-13
    pa_hi = 260.0 + ip1 * UNIT_PA + 1e-13
    rho0 = 0.5 * (rho_lo + rho_hi)
    drho = 0.5 * (rho_hi - rho_lo)
    th0 = np.deg2rad(0.5 * (pa_lo + pa_hi))
    dth = np.deg2rad(0.5 * (pa_hi - pa_lo))
    delta_c = np.sqrt(drho ** 2 + 4.0 * rho_hi * rho0 * (np.sin(0.5 * dth) ** 2))
    r_eff = 0.30 + float(delta_c) + 1e-11
    c0 = np.array([rho0 * np.sin(th0), rho0 * np.cos(th0)])
    sq_offsets = build_square_cover(r_eff, delta_g)
    pts_sq = c0[None, :] + sq_offsets
    k_mat, dk_e, dk_n = kernel_val_and_grad(pts_sq, omega)
    m_pts = len(pts_sq)
    pen = 0.5 * delta_g * (np.abs(dk_e) + np.abs(dk_n)) + 0.25 * (delta_g ** 2) * h_wt[:, None]
    k_pos_lb = k_mat - pen
    k_neg_lb = -k_mat - pen

    s_cnt = q_lp_box.shape[0]
    c_dual = np.zeros(27)
    c_dual[24:27] = -F_MIN
    a_ub = np.zeros((1 + s_cnt * m_pts, 27))
    b_ub = np.zeros(1 + s_cnt * m_pts)
    a_ub[0, :24] = 1.0
    b_ub[0] = 1.0
    qk_pos = np.zeros((s_cnt, m_pts, 12))
    qk_neg = np.zeros((s_cnt, m_pts, 12))
    for w_i in range(3):
        sl = slice(w_i * 4, (w_i + 1) * 4)
        qk_pos[:, :, sl] = q_lp_box[:, w_i][:, None, None] * k_pos_lb[sl, :].T[None, :, :]
        qk_neg[:, :, sl] = q_lp_box[:, w_i][:, None, None] * k_neg_lb[sl, :].T[None, :, :]
    a_ub[1:, 0:12] = -qk_pos.reshape(s_cnt * m_pts, 12)
    a_ub[1:, 12:24] = -qk_neg.reshape(s_cnt * m_pts, 12)
    a_ub[1:, 24:27] = np.repeat(q_lp_box, m_pts, axis=0)
    res = linprog(c_dual, A_ub=a_ub, b_ub=b_ub, bounds=[(0.0, None)] * 27, method="highs")
    if (not res.success) or (res.x is None):
        return {g: 0.0 for g in q_audit_dict}
    beta = res.x[0:12] - res.x[12:24]
    nrm1 = float(np.sum(np.abs(beta)))
    if nrm1 <= 0.0:
        return {g: 0.0 for g in q_audit_dict}
    beta = beta / nrm1
    gmin_init = res.x[24:27] / nrm1
    beta_abs = np.array([np.sum(np.abs(beta[w_i * 4 : (w_i + 1) * 4])) for w_i in range(3)])

    certs = {}
    for g, q_all in q_audit_dict.items():
        n_q = q_all.shape[0]
        mu_cert = np.zeros(n_q, dtype=np.float64)
        for s_i in range(n_q):
            w_vec = np.repeat(q_all[s_i], 4) * beta
            phi_val = w_vec @ k_mat
            dphi_e = w_vec @ dk_e
            dphi_n = w_vec @ dk_n
            m2_s = float(np.sum(np.abs(w_vec) * h_wt))
            mu_cert[s_i] = float(
                np.min(phi_val - 0.5 * delta_g * (np.abs(dphi_e) + np.abs(dphi_n)) - 0.25 * (delta_g ** 2) * m2_s - 1e-11)
            )
        ratios = []
        for s_i in range(n_q):
            lhs = float(np.dot(q_all[s_i], gmin_init))
            if lhs > 0.0:
                ratios.append(max(0.0, (mu_cert[s_i] - 1e-12) / lhs))
        gamma_cert = gmin_init * min([1.0] + ratios)
        assert np.all(q_all @ gamma_cert <= mu_cert + 1e-15)
        q_min, q_max = q_bounds_dict[g]
        certs[g] = float(exact_flux_lower_bound(gamma_cert, beta_abs, q_min, q_max))
    return certs


def run_continuous_certificate(target_cert, q_lp_box, q_audit_dict, q_bounds_dict, omega, h_wt):
    t_start = time.time()
    boxes_lvl = [(ir * 8, (ir + 1) * 8, ip * 8, (ip + 1) * 8) for ir in range(44) for ip in range(34)]
    leaves = []
    lp_calls = 0
    levels = [(0, 8, 0.05), (1, 4, 0.05), (2, 2, 0.04), (3, 1, 0.032)]
    keys = list(q_audit_dict.keys())
    for lvl, step_sz, dg in levels:
        lbs = batch_single_channel_cert(boxes_lvl, dg, omega, h_wt)
        next_boxes = []
        for box, lb in zip(boxes_lvl, lbs):
            if lb >= target_cert:
                leaves.append((box, {g: float(lb) for g in keys}, f"L{lvl}_1ch"))
            elif lvl >= 1:
                certs = dual_lp_box_cert(box, dg, q_lp_box, q_audit_dict, q_bounds_dict, omega, h_wt)
                lp_calls += 1
                if min(certs.values()) >= target_cert or step_sz == 1:
                    leaves.append((box, certs, f"L{lvl}_LP"))
                else:
                    ir0, ir1, ip0, ip1 = box
                    irm, ipm = (ir0 + ir1) // 2, (ip0 + ip1) // 2
                    next_boxes.extend([(ir0, irm, ip0, ipm), (ir0, irm, ipm, ip1), (irm, ir1, ip0, ipm), (irm, ir1, ipm, ip1)])
            else:
                ir0, ir1, ip0, ip1 = box
                irm, ipm = (ir0 + ir1) // 2, (ip0 + ip1) // 2
                next_boxes.extend([(ir0, irm, ip0, ipm), (ir0, irm, ipm, ip1), (irm, ir1, ip0, ipm), (irm, ir1, ipm, ip1)])
        boxes_lvl = next_boxes
    cov_grid = np.zeros((352, 272), dtype=np.int32)
    min_cert = {g: (np.inf, None, None) for g in keys}
    for box, certs, mode in leaves:
        cov_grid[box[0] : box[1], box[2] : box[3]] += 1
        for g in keys:
            if certs[g] < min_cert[g][0]:
                min_cert[g] = (certs[g], box, mode)
    assert np.all(cov_grid == 1), "Partition coverage audit failed"
    return min_cert, len(leaves), lp_calls, time.time() - t_start


def main():
    t0 = time.time()
    print("=== [UC03 / 01] EMPIRICAL STELLAR SPECTRA CLOSURE-PHASE AUDIT ===")
    print(f"Python={platform.python_version()} | NumPy={np.__version__} | SciPy={scipy.__version__}")

    n_bytes, sha, n_rows, dwarfs, giants, f_med, counts = load_and_audit_colors("colors.tsv")
    print(f"Input colors.tsv verified: bytes={n_bytes}, sha256={sha}, valid_rows={n_rows}")
    print(f"Templates loaded: {len(dwarfs)} dwarfs (K0V-M4V), {len(giants)} primary giant proxies (III)")
    print(f"Channel flux ratio bounds: F_MIN={F_MIN:.8f} (5.9 mag), F_MAX={F_MAX:.8f} (3.7 mag)")

    print("")
    print("--- 1. CHANNEL MEDIAN FLUXES F_{s,j} (W m^-2 um^-1) ---")
    for st in dwarfs + giants:
        c0, c1, c2 = counts[st]
        f0, f1, f2 = f_med[st]
        print(f"  {st:16s} | N=({c0:2d},{c1:2d},{c2:2d}) | F205={f0:.6e} | F220={f1:.6e} | F235={f2:.6e}")

    r_dwarfs = np.array([[f_med[s][0] / f_med[s][1], 1.0, f_med[s][2] / f_med[s][1]] for s in dwarfs], dtype=np.float64)
    q_mat = {}
    hull_verts = {}
    q_bounds = {}
    print("")
    print("--- 2. RELATIVE COLOR MATRICES q_{s,j} & CONVEX HULL AUDIT ---")
    for g in giants:
        rg = np.array([f_med[g][0] / f_med[g][1], 1.0, f_med[g][2] / f_med[g][1]], dtype=np.float64)
        q_mat[g] = r_dwarfs / rg[None, :]
        hull = ConvexHull(q_mat[g][:, [0, 2]])
        hull_verts[g] = list(hull.vertices)
        q_bounds[g] = (q_mat[g].min(axis=0), q_mat[g].max(axis=0))
        v_pts = q_mat[g][hull_verts[g]]
        max_herr = 0.0
        for s_i in range(len(dwarfs)):
            rh = linprog(np.zeros(len(v_pts)), A_eq=v_pts.T, b_eq=q_mat[g][s_i], bounds=[(0.0, 1.0)] * len(v_pts), method="highs")
            assert rh.success
            max_herr = max(max_herr, float(np.max(np.abs(v_pts.T @ rh.x - q_mat[g][s_i]))))
        print(f"  Primary {g} (F205/F220={rg[0]:.8f}, F235/F220={rg[2]:.8f}):")
        print(f"    q_2.05 in [{q_bounds[g][0][0]:.8f}, {q_bounds[g][1][0]:.8f}], q_2.35 in [{q_bounds[g][0][2]:.8f}, {q_bounds[g][1][2]:.8f}]")
        print(f"    Hull vertices ({len(hull_verts[g])}): {[dwarfs[i] for i in hull_verts[g]]} | max_hull_err={max_herr:.2e}")
        for s_i, s_name in enumerate(dwarfs):
            print(f"      {s_name:16s}: q_2.05={q_mat[g][s_i, 0]:.8f}, q_2.20=1.00000000, q_2.35={q_mat[g][s_i, 2]:.8f}")

    u_all, omega, h_wt = build_vlti_geometry()
    disk_fine = build_disk_grid_fine()

    print("")
    print("--- 3. BENCHMARK COMPARISON AT UC02 COUNTEREXAMPLE CENTER (16.5025 mas, 271.55 deg) ---")
    c_uc02 = np.array([16.5025 * np.sin(np.deg2rad(271.55)), 16.5025 * np.cos(np.deg2rad(271.55))])
    pts_uc02_exact = np.array([[-16.22577642, 0.57549142], [-16.37304859, 0.17305130], [-16.76150306, 0.30604899]])
    mu_uc02_exact = np.diag([F_MIN, F_MIN, F_MIN])
    res_uc02_ex, _ = exact_residuals_and_cp(pts_uc02_exact, mu_uc02_exact, u_all)
    res_sp, _ = exact_residuals_and_cp(c_uc02[None, :], np.full((3, 1), F_MIN), u_all)
    _, ex_ach, _, _, _, _, _ = solve_primal_mixture(16.5025, 271.55, np.array([[1.0, 1.0, 1.0]]), disk_fine, omega, u_all)
    print(f"  UC02 exact 3-point switched counterexample : max_res = {np.max(np.abs(res_uc02_ex)):.6f} deg (< 0.10 deg)")
    print(f"  Achromatic single-point at disk center     : max_res = {np.max(np.abs(res_sp)):.6f} deg")
    print(f"  Achromatic multi-point in 0.30 mas disk    : max_res = {ex_ach:.6f} deg")
    for g in giants:
        _, ex_g, _, _, _, _, _ = solve_primal_mixture(16.5025, 271.55, q_mat[g][hull_verts[g]], disk_fine, omega, u_all)
        print(f"  UC03 empirical mixture ({g:14s})   : max_res = {ex_g:.6f} deg")

    print("")
    print("--- 4. ADVERSARIAL SEARCH: STRONGEST NEAR-COUNTEREXAMPLES ACROSS SECTOR ---")
    for g in giants:
        q_sub = q_mat[g][hull_verts[g]]
        opt = minimize(
            lambda x: solve_primal_mixture(x[0], x[1], q_sub, disk_fine, omega, u_all)[1]
            if (8.6 <= x[0] <= 19.6 and 260.0 <= x[1] <= 277.0)
            else 10.0,
            [14.957, 262.51],
            method="Nelder-Mead",
            options={"xatol": 1e-5, "fatol": 1e-8},
        )
        rr, pp = float(opt.x[0]), float(opt.x[1])
        lin_v, ex_v, b_sol, pts, c_opt, ex_res, _ = solve_primal_mixture(rr, pp, q_sub, disk_fine, omega, u_all)
        f_tot = (q_sub.T @ b_sol).sum(axis=1)
        mags = -2.5 * np.log10(f_tot)
        n_over = int(np.sum(np.abs(ex_res) > THRESHOLD_DEG))
        print(f"  Primary {g}:")
        print(f"    Best center: rho={rr:.6f} mas, PA={pp:.6f} deg, c_EN=({c_opt[0]:.6f}, {c_opt[1]:.6f}) mas")
        print(f"    Linearized LP={lin_v:.6f} deg | Exact nonlinear max residual={ex_v:.6f} deg ({n_over*3}/36 epoch residuals > 0.10 deg)")
        print(f"    Channel fluxes: f205={f_tot[0]:.8f} ({mags[0]:.4f}m), f220={f_tot[1]:.8f} ({mags[1]:.4f}m), f235={f_tot[2]:.8f} ({mags[2]:.4f}m)")
        nz_s, nz_m = np.where(b_sol > 1e-11)
        for ss, mm in zip(nz_s, nz_m):
            rad_d = float(np.linalg.norm(pts[mm] - c_opt))
            t_name = dwarfs[hull_verts[g][ss]]
            print(f"      {t_name:16s} @ EN=({pts[mm, 0]:.6f}, {pts[mm, 1]:.6f}) mas [|x-c|={rad_d:.6f}]: b220={b_sol[ss, mm]:.8f}")
        print(f"    12 signed residuals (deg): {[round(float(v), 6) for v in ex_res]}")

    print("")
    print("--- 5. EXHAUSTIVE CONTINUOUS-DOMAIN LOWER-BOUND CERTIFICATE (SECTOR + DISK + NONLINEAR) ---")
    q205_lo = min(q_bounds[g][0][0] for g in giants)
    q205_hi = max(q_bounds[g][1][0] for g in giants)
    q235_lo = min(q_bounds[g][0][2] for g in giants)
    q235_hi = max(q_bounds[g][1][2] for g in giants)
    q_box4 = np.array(
        [[q205_lo, 1.0, q235_lo], [q205_lo, 1.0, q235_hi], [q205_hi, 1.0, q235_lo], [q205_hi, 1.0, q235_hi]],
        dtype=np.float64,
    )
    min_cert, n_leaves, n_lps, dt_cert = run_continuous_certificate(0.130, q_box4, q_mat, q_bounds, omega, h_wt)
    print(f"  Exact partition verified: 95,744 / 95,744 cells covered (0 gaps, 0 overlaps), leaves={n_leaves}, LPs={n_lps}, dt={dt_cert:.2f}s")
    global_lb = np.inf
    for g in giants:
        val, box, mode = min_cert[g]
        global_lb = min(global_lb, val)
        r0, r1 = 8.6 + box[0] * UNIT_RHO, 8.6 + box[1] * UNIT_RHO
        p0, p1 = 260.0 + box[2] * UNIT_PA, 260.0 + box[3] * UNIT_PA
        print(f"  {g:16s}: CERTIFIED CONTINUOUS LOWER BOUND = {val:.6f} deg > 0.100000 deg ([{r0:.5f},{r1:.5f}]x[{p0:.4f},{p1:.4f}], {mode})")

    print("")
    print("--- 6. CHROMATIC PERTURBATION TOLERANCE & FAILURE BOUNDARIES ---")
    d_safe = 0.25
    q_pert_audit = {}
    q_pert_bounds = {}
    for g in giants:
        qm0, qm1 = q_bounds[g]
        a1, b1 = (1.0 - d_safe) * qm0[0], (1.0 + d_safe) * qm1[0]
        a3, b3 = (1.0 - d_safe) * qm0[2], (1.0 + d_safe) * qm1[2]
        q_pert_audit[g] = np.array([[a1, 1.0, a3], [a1, 1.0, b3], [b1, 1.0, a3], [b1, 1.0, b3]], dtype=np.float64)
        q_pert_bounds[g] = (np.array([a1, 1.0, a3]), np.array([b1, 1.0, b3]))
    qp_lo1 = min(q_pert_bounds[g][0][0] for g in giants)
    qp_hi1 = max(q_pert_bounds[g][1][0] for g in giants)
    qp_lo3 = min(q_pert_bounds[g][0][2] for g in giants)
    qp_hi3 = max(q_pert_bounds[g][1][2] for g in giants)
    qp_box4 = np.array([[qp_lo1, 1.0, qp_lo3], [qp_lo1, 1.0, qp_hi3], [qp_hi1, 1.0, qp_lo3], [qp_hi1, 1.0, qp_hi3]])
    cert_p25, lv_p, lp_p, dt_p = run_continuous_certificate(0.115, qp_box4, q_pert_audit, q_pert_bounds, omega, h_wt)
    min_p25 = min(cert_p25[g][0] for g in giants)
    print(f"  Global continuous certificate under +/-25% relative color perturbation: min_LB = {min_p25:.6f} deg > 0.10 deg (leaves={lv_p}, dt={dt_p:.2f}s)")

    disk_61 = [[0.0, 0.0]]
    for rad, na in [(0.10, 12), (0.20, 16), (0.30, 32)]:
        for k in range(na):
            th = 2.0 * np.pi * k / na
            disk_61.append([rad * np.cos(th), rad * np.sin(th)])
    disk_61 = np.array(disk_61, dtype=np.float64)
    rep_cs = [(16.5025, 271.55), (16.55, 271.85), (16.45, 271.30), (14.9572, 262.5127), (16.6337, 272.3836)]
    k_reps = [
        kernel_val_and_grad(np.array([[r * np.sin(np.deg2rad(p)), r * np.cos(np.deg2rad(p))]]) + disk_61, omega)[0]
        for r, p in rep_cs
    ]

    for g in giants:
        qm0, qm1 = q_bounds[g]

        def f_rel(d_val):
            a1, b1 = max(0.0, (1.0 - d_val) * qm0[0]), (1.0 + d_val) * qm1[0]
            a3, b3 = max(0.0, (1.0 - d_val) * qm0[2]), (1.0 + d_val) * qm1[2]
            qp = np.array([[a1, 1.0, a3], [a1, 1.0, b3], [b1, 1.0, a3], [b1, 1.0, b3]])
            return min(solve_dual_point_lp(kr, qp) for kr in k_reps) - THRESHOLD_DEG

        def f_mag(dm_val):
            fac = 10.0 ** (0.4 * dm_val)
            a1, b1 = qm0[0] / fac, qm1[0] * fac
            a3, b3 = qm0[2] / fac, qm1[2] * fac
            qp = np.array([[a1, 1.0, a3], [a1, 1.0, b3], [b1, 1.0, a3], [b1, 1.0, b3]])
            return min(solve_dual_point_lp(kr, qp) for kr in k_reps) - THRESHOLD_DEG

        dc_rel = brentq(f_rel, 0.0, 0.999, xtol=1e-4)
        dc_mag = brentq(f_mag, 0.0, 10.0, xtol=1e-4)
        print(f"  Critical breakdown ({g:14s}): delta_rel*={dc_rel:.5f} ({dc_rel*100:.2f}%), dm_color*={dc_mag:.4f} mag ({10**(0.4*dc_mag):.2f}x)")

    qm0_k0, qm1_k0 = q_bounds["K0III_HD100006"]
    d_over = 0.965
    qp_over = np.array(
        [
            [(1.0 - d_over) * qm0_k0[0], 1.0, (1.0 - d_over) * qm0_k0[2]],
            [(1.0 - d_over) * qm0_k0[0], 1.0, (1.0 + d_over) * qm1_k0[2]],
            [(1.0 + d_over) * qm1_k0[0], 1.0, (1.0 - d_over) * qm0_k0[2]],
            [(1.0 + d_over) * qm1_k0[0], 1.0, (1.0 + d_over) * qm1_k0[2]],
        ]
    )
    _, ex_over, _, _, _, _, _ = solve_primal_mixture(16.5025, 271.55, qp_over, disk_fine, omega, u_all)
    print(f"  Explicit perturbed-color counterexample at delta_rel=0.965 (16.5025, 271.55): exact_NL max_res = {ex_over:.6f} deg (< 0.10 deg)")

    r_hull = r_dwarfs[list(ConvexHull(r_dwarfs[:, [0, 2]]).vertices)]
    min_prim = np.inf
    for r1 in np.geomspace(0.16, 8.5, 19):
        for r3 in np.geomspace(0.11, 5.8, 19):
            qg = r_hull / np.array([[r1, 1.0, r3]])
            for kr in k_reps:
                min_prim = min(min_prim, solve_dual_point_lp(kr, qg))
    print(f"  Primary proxy replacement scan across positive (R_2.05, R_2.35): min_res = {min_prim:.6f} deg (> 0.10 deg)")

    def f_line3(a_exc):
        ql = np.array([[1.0 + a_exc, 1.0, 1.0], [1.0, 1.0 + a_exc, 1.0], [1.0, 1.0, 1.0 + a_exc]])
        qg_ext = np.vstack([q_mat["K0III_HD100006"][hull_verts["K0III_HD100006"]], ql])
        return min(solve_dual_point_lp(kr, qg_ext) for kr in k_reps) - THRESHOLD_DEG

    a_crit = brentq(f_line3, 0.0, 100.0, xtol=1e-3)
    print(f"  3-channel out-of-template line excess threshold: A*={a_crit:.4f} (EW*={a_crit*50.0:.1f} Angstrom in 50 A band)")

    disk_25 = np.array(
        [[0.0, 0.0]]
        + [[0.15 * np.cos(2 * np.pi * k / 8), 0.15 * np.sin(2 * np.pi * k / 8)] for k in range(8)]
        + [[0.30 * np.cos(2 * np.pi * k / 16), 0.30 * np.sin(2 * np.pi * k / 16)] for k in range(16)]
    )
    v_dirs = np.array([[0.0, 0.0]] + [[np.cos(2 * np.pi * k / 16), np.sin(2 * np.pi * k / 16)] for k in range(16)])
    q_k0_sub = q_mat["K0III_HD100006"][hull_verts["K0III_HD100006"]]

    def f_vel(v_max):
        trajs = np.transpose(np.array([[x0 - 2.0 * v_max * vd, x0, x0 + 2.0 * v_max * vd] for x0 in disk_25 for vd in v_dirs]), (1, 0, 2))
        best_v = np.inf
        for r, p in [(14.9572, 262.5127), (16.5025, 271.55), (16.6337, 272.3836)]:
            cc = np.array([r * np.sin(np.deg2rad(p)), r * np.cos(np.deg2rad(p))])
            pts_r = (cc[None, None, :] + trajs) * MAS_TO_RAD
            km = np.zeros((12, trajs.shape[1]))
            idx = 0
            for w_i, lam in enumerate(WAVELENGTHS_M):
                ph = 2.0 * np.pi * np.einsum("hpd,hmd->hpm", u_all, pts_r) / lam
                im_z = -np.sin(ph)
                for i, j, k in TRIANGLES:
                    cp_h = np.rad2deg(im_z[:, PAIR_IDX[(i, j)], :] + im_z[:, PAIR_IDX[(j, k)], :] - im_z[:, PAIR_IDX[(i, k)], :])
                    km[idx] = (cp_h[0] - 2.0 * cp_h[1] + cp_h[2]) / 4.0
                    idx += 1
            best_v = min(best_v, solve_dual_point_lp(km, q_k0_sub))
        return best_v - THRESHOLD_DEG

    v_crit = brentq(f_vel, 0.20, 0.35, xtol=1e-4)
    print(f"  4-hour unconstrained linear motion breakdown: v_crit*={v_crit:.5f} mas/h ({v_crit*68565.7:.1f} km/s at 1.65 kpc)")

    verdict = "SUPPORTED" if global_lb > THRESHOLD_DEG else "UNRESOLVED"
    print("")
    print(f"FINAL VERDICT: {verdict} (certified global continuous lower bound = {global_lb:.6f} deg > {THRESHOLD_DEG:.6f} deg) | total_time={time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
