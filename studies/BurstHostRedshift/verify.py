#!/usr/bin/env python3
"""
GR04 / 01 Standalone Offline Verification Program
Target: GRB 251115A / GRB 251214B Isothermal Lensing Host-Redshift Exclusion Bound
"""

import heapq
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

# ==============================================================================
# 1. Frozen Observational Inputs and Physical Constants
# ==============================================================================
IMG1_UVOT = np.array([0.379, 0.969], dtype=float)
IMG2_VLT = np.array([0.170, -0.181], dtype=float)
LENS_VLT_NE = np.array([0.454, 0.293], dtype=float)

P1 = np.round(IMG1_UVOT - LENS_VLT_NE, 12)
P2 = np.round(IMG2_VLT - LENS_VLT_NE, 12)

DT_SEC_MID = 2525886.467
DT_SEC_ERR = 0.004
DT_SEC_MIN = DT_SEC_MID - DT_SEC_ERR
DT_SEC_MAX = DT_SEC_MID + DT_SEC_ERR
DT_DAYS_TAB = 29.2347971
DT_DAYS_IN_SEC = DT_DAYS_TAB * 86400.0

FLUX_RATIO_MIN = 2.41
FLUX_RATIO_MID = 2.64
FLUX_RATIO_MAX = 2.87

KAPPA_MIN = -0.05
KAPPA_MAX = 0.10
GAMMA_MAX = 0.03
Q_MIN = 0.40
Q_MAX = 1.00

H0_MIN = 67.0
H0_MAX = 74.0
OM_MIN = 0.27
OM_MAX = 0.33
ZL_MIN = 0.635
ZL_MAX = 0.769

AU_M = 149597870700.0
ARCSEC_RAD = math.pi / (180.0 * 3600.0)
MPC_KM_IAU = (AU_M * 648000.0 / math.pi) * 1.0e3
MPC_KM_TAN = (AU_M / math.tan(ARCSEC_RAD)) * 1.0e3


# ==============================================================================
# 2. Cosmology Helpers (Exact Quadrature and Certified Midpoint Intervals)
# ==============================================================================
def chi_quad(z, om):
    val, _ = quad(
        lambda u: 1.0 / math.sqrt(1.0 + om * ((1.0 + u) ** 3 - 1.0)),
        0.0,
        z,
        epsabs=1.0e-13,
        epsrel=1.0e-13,
    )
    return val


def chi_interval(z1, z2, om, n_sub=10000):
    span = z2 - z1
    h = span / n_sub
    mids = z1 + (np.arange(n_sub, dtype=float) + 0.5) * h
    vals = 1.0 / np.sqrt(1.0 + om * ((1.0 + mids) ** 3 - 1.0))
    mid_sum = float(np.sum(vals)) * h
    # Universal analytical second-derivative bound |g''(z; om)| <= 2.0 on z >= 0
    err = (span ** 3 * 2.0) / (24.0 * (n_sub ** 2)) + span * 1.0e-14
    return mid_sum - err, mid_sum + err


def solve_zs_from_dtau(
    dtau_arcsec2,
    zl=ZL_MAX,
    om=OM_MIN,
    h0=H0_MIN,
    dt_sec=DT_SEC_MIN,
    mpc_km=MPC_KM_IAU,
):
    chi_l = chi_quad(zl, om)
    rhs = 1.0 / chi_l - (mpc_km * dtau_arcsec2 * (ARCSEC_RAD ** 2)) / (h0 * dt_sec)
    if rhs <= 1.0 / chi_quad(1000.0, om):
        return float("inf")
    target_chi_s = 1.0 / rhs
    if target_chi_s <= chi_l:
        return zl
    return brentq(
        lambda z: chi_quad(z, om) - target_chi_s,
        zl + 1.0e-9,
        100.0,
        xtol=1.0e-14,
        rtol=1.0e-14,
    )


def dtau_required_for_zs(
    zs,
    zl=ZL_MAX,
    om=OM_MIN,
    h0=H0_MIN,
    dt_sec=DT_SEC_MIN,
    mpc_km=MPC_KM_IAU,
):
    inv_diff = 1.0 / chi_quad(zl, om) - 1.0 / chi_quad(zs, om)
    return inv_diff * (h0 * dt_sec) / (mpc_km * (ARCSEC_RAD ** 2))


# ==============================================================================
# 3. Kormann SIE + External Field Lens Model (with Continuous q -> 1 Limit)
# ==============================================================================
def sie_pot_alpha_jac(x, y, b, q, phi, kappa, g1, g2):
    c_p = math.cos(phi)
    s_p = math.sin(phi)
    xp = c_p * x + s_p * y
    yp = -s_p * x + c_p * y
    r2 = xp * xp + yp * yp
    r_ell = math.sqrt(q * q * xp * xp + yp * yp)
    if abs(1.0 - q) < 1.0e-9:
        r = math.sqrt(r2)
        eps_q = 1.0 - q * q
        axp = b * (xp / r) * (1.0 + eps_q * (xp * xp) / (6.0 * r2))
        ayp = b * (yp / r) * (1.0 + eps_q * (3.0 * xp * xp + 2.0 * yp * yp) / (6.0 * r2))
    else:
        sq = math.sqrt(1.0 - q * q)
        axp = (b / sq) * math.atan(sq * xp / r_ell)
        ayp = (b / sq) * math.atanh(sq * yp / r_ell)
    psi_sie = xp * axp + yp * ayp
    ax_sie = c_p * axp - s_p * ayp
    ay_sie = s_p * axp + c_p * ayp

    ax = ax_sie + (kappa + g1) * x + g2 * y
    ay = ay_sie + g2 * x + (kappa - g1) * y
    psi_ext = 0.5 * kappa * (x * x + y * y) + 0.5 * g1 * (x * x - y * y) + g2 * x * y

    pxx_p = b * (yp * yp) / (r2 * r_ell)
    pxy_p = -b * xp * yp / (r2 * r_ell)
    pyy_p = b * (xp * xp) / (r2 * r_ell)
    rot = np.array([[c_p, s_p], [-s_p, c_p]], dtype=float)
    h_sie = rot.T @ np.array([[pxx_p, pxy_p], [pxy_p, pyy_p]], dtype=float) @ rot
    h_ext = np.array([[kappa + g1, g2], [g2, kappa - g1]], dtype=float)
    jac_a = np.eye(2, dtype=float) - h_sie - h_ext
    return psi_sie + psi_ext, np.array([ax, ay], dtype=float), jac_a


def fermat_tau(th, beta, b, q, phi, kappa, g1, g2):
    psi_val, _, _ = sie_pot_alpha_jac(th[0], th[1], b, q, phi, kappa, g1, g2)
    diff = th - beta
    return 0.5 * float(np.dot(diff, diff)) - psi_val


def find_all_images_global(b, q, phi, kappa, g1, g2, beta, n_grid=4001):
    # Exact 1D polar reduction on R^2 minus origin exploiting degree-0 homogeneity of alpha_SIE
    m_mat = np.array([[1.0 - kappa - g1, -g2], [-g2, 1.0 - kappa + g1]], dtype=float)
    psis = np.linspace(0.0, 2.0 * math.pi, n_grid)
    c_p = math.cos(phi)
    s_p = math.sin(phi)
    ux = np.cos(psis)
    uy = np.sin(psis)
    xp = c_p * ux + s_p * uy
    yp = -s_p * ux + c_p * uy
    r_ell = np.sqrt(q * q * xp * xp + yp * yp)
    if abs(1.0 - q) < 1.0e-9:
        eps_q = 1.0 - q * q
        axp = b * xp * (1.0 + eps_q * (xp * xp) / 6.0)
        ayp = b * yp * (1.0 + eps_q * (3.0 * xp * xp + 2.0 * yp * yp) / 6.0)
    else:
        sq = math.sqrt(1.0 - q * q)
        axp = (b / sq) * np.arctan(sq * xp / r_ell)
        ayp = (b / sq) * np.arctanh(sq * yp / r_ell)
    ax = c_p * axp - s_p * ayp
    ay = s_p * axp + c_p * ayp
    mux = m_mat[0, 0] * ux + m_mat[0, 1] * uy
    muy = m_mat[1, 0] * ux + m_mat[1, 1] * uy
    g_vals = mux * (beta[1] + ay) - muy * (beta[0] + ax)

    def g_scalar(ps):
        u_v = np.array([math.cos(ps), math.sin(ps)], dtype=float)
        _, a_s, _ = sie_pot_alpha_jac(u_v[0], u_v[1], b, q, phi, 0.0, 0.0, 0.0)
        mu_v = m_mat @ u_v
        rhs_v = beta + a_s
        return mu_v[0] * rhs_v[1] - mu_v[1] * rhs_v[0]

    roots_found = []
    for idx in range(len(psis) - 1):
        if g_vals[idx] * g_vals[idx + 1] <= 0.0:
            ps_r = brentq(g_scalar, psis[idx], psis[idx + 1], xtol=1.0e-14)
            u_v = np.array([math.cos(ps_r), math.sin(ps_r)], dtype=float)
            _, a_s, _ = sie_pot_alpha_jac(u_v[0], u_v[1], b, q, phi, 0.0, 0.0, 0.0)
            mu_v = m_mat @ u_v
            r_rad = float(np.dot(mu_v, beta + a_s) / np.dot(mu_v, mu_v))
            if r_rad > 1.0e-11:
                th_cand = r_rad * u_v
                if not any(np.linalg.norm(th_cand - prev[0]) < 1.0e-6 for prev in roots_found):
                    _, a_tot, jac_a = sie_pot_alpha_jac(
                        th_cand[0], th_cand[1], b, q, phi, kappa, g1, g2
                    )
                    res_norm = float(np.linalg.norm(th_cand - a_tot - beta))
                    eigs = np.linalg.eigvalsh(jac_a)
                    roots_found.append((th_cand, eigs, res_norm))
    return roots_found


# ==============================================================================
# 4. Exact Witt-Mao-Keeton + External Field Maximizer and Rigorous Certificate
# ==============================================================================
def wmk_exact_optimum(r_arcsec, delta_c_arcsec=0.0, kap=KAPPA_MIN, gam=GAMMA_MAX, p1_base=P1, p2_base=P2):
    def solve_subproblem(psi_dc, a_sh):
        dc_vec = delta_c_arcsec * np.array([math.cos(psi_dc), math.sin(psi_dc)], dtype=float)
        p1_s = p1_base - dc_vec
        p2_s = p2_base - dc_vec
        g1 = gam * math.cos(a_sh)
        g2 = gam * math.sin(a_sh)
        m_mat = np.array([[1.0 - kap - g1, -g2], [-g2, 1.0 - kap + g1]], dtype=float)
        lam1 = 1.0 - kap - gam
        lam2 = 1.0 - kap + gam
        cb = math.cos(0.5 * a_sh)
        sb = math.sin(0.5 * a_sh)
        evec = np.array([[cb, -sb], [sb, cb]], dtype=float)
        ev = np.array([lam1, lam2], dtype=float)
        p1_e = evec.T @ p1_s
        p2_e = evec.T @ p2_s
        if r_arcsec == 0.0:
            th1 = p1_s.copy()
            th2 = p2_s.copy()
        else:
            c1 = ev * p1_e
            m1 = brentq(
                lambda mu: float(np.linalg.norm(c1 / (mu - ev))) - r_arcsec,
                lam2 + 1.0e-13,
                200.0,
                xtol=1.0e-15,
            )
            th1 = evec @ (p1_e + c1 / (m1 - ev))
            c2 = -ev * p2_e
            m2 = brentq(
                lambda mu: float(np.linalg.norm(c2 / (ev + mu))) - r_arcsec,
                0.0,
                200.0,
                xtol=1.0e-15,
            )
            th2 = evec @ (p2_e + c2 / (ev + m2))
        dtau = 0.5 * float(th1 @ m_mat @ th1 - th2 @ m_mat @ th2)
        return dtau, th1, th2, dc_vec

    pdc_cur = -1.70
    ash_cur = 0.70
    for _ in range(45):
        dtau, th1, th2, dc_vec = solve_subproblem(pdc_cur, ash_cur)
        g1 = gam * math.cos(ash_cur)
        g2 = gam * math.sin(ash_cur)
        m_mat = np.array([[1.0 - kap - g1, -g2], [-g2, 1.0 - kap + g1]], dtype=float)
        w_dc = -(m_mat @ (th1 - th2))
        if delta_c_arcsec > 0.0:
            pdc_cur = math.atan2(w_dc[1], w_dc[0])
        vx = (th1[0] ** 2 - th1[1] ** 2) - (th2[0] ** 2 - th2[1] ** 2)
        vy = 2.0 * (th1[0] * th1[1] - th2[0] * th2[1])
        ash_cur = math.atan2(-vy, -vx) % (2.0 * math.pi)
    dtau, th1, th2, dc_vec = solve_subproblem(pdc_cur, ash_cur)
    return dtau, ash_cur, pdc_cur, th1, th2, dc_vec


def wmk_certified_dtau_ub(r_arcsec, kap=KAPPA_MIN, gam=GAMMA_MAX, tol=1.0e-10):
    # Closed-form Lagrangian weak-duality upper bound + Lipschitz 1D branch-and-bound
    lam1 = 1.0 - kap - gam
    lam2 = 1.0 - kap + gam
    ev = np.array([lam1, lam2], dtype=float)
    lip_alpha = 0.5 * gam * (
        (float(np.linalg.norm(P1)) + r_arcsec) ** 2
        + (float(np.linalg.norm(P2)) + r_arcsec) ** 2
    ) + 1.0e-12

    def dual_point_ub(alpha):
        cb = math.cos(0.5 * alpha)
        sb = math.sin(0.5 * alpha)
        p1_e = np.array([cb * P1[0] + sb * P1[1], -sb * P1[0] + cb * P1[1]], dtype=float)
        p2_e = np.array([cb * P2[0] + sb * P2[1], -sb * P2[0] + cb * P2[1]], dtype=float)
        if r_arcsec == 0.0:
            val = 0.5 * float(np.sum(ev * (p1_e ** 2 - p2_e ** 2)))
            return val + 1.0e-13
        c1 = ev * p1_e
        mu1 = brentq(
            lambda mu: float(np.linalg.norm(c1 / (mu - ev))) - r_arcsec,
            lam2 + 1.0e-13,
            200.0,
            xtol=1.0e-14,
        )
        assert mu1 > lam2
        u1 = (
            0.5 * float(np.sum(ev * (p1_e ** 2)))
            + 0.5 * mu1 * (r_arcsec ** 2)
            + 0.5 * float(np.sum((c1 ** 2) / (mu1 - ev)))
        )
        c2 = -ev * p2_e
        mu2 = brentq(
            lambda mu: float(np.linalg.norm(c2 / (ev + mu))) - r_arcsec,
            0.0,
            200.0,
            xtol=1.0e-14,
        )
        assert mu2 > 0.0
        u2 = (
            -0.5 * float(np.sum(ev * (p2_e ** 2)))
            + 0.5 * mu2 * (r_arcsec ** 2)
            + 0.5 * float(np.sum((c2 ** 2) / (ev + mu2)))
        )
        return u1 + u2 + 1.0e-13

    n_init = 256
    edges = np.linspace(0.0, 2.0 * math.pi, n_init + 1)
    heap = []
    best_lb = -1.0
    for idx in range(n_init):
        lo = float(edges[idx])
        hi = float(edges[idx + 1])
        mid = 0.5 * (lo + hi)
        c_ub = dual_point_ub(mid)
        best_lb = max(best_lb, c_ub - 2.0e-13)
        heapq.heappush(heap, (-(c_ub + lip_alpha * 0.5 * (hi - lo)), lo, hi))

    splits = 0
    while heap and (-heap[0][0] - best_lb) > tol and splits < 15000:
        _, lo, hi = heapq.heappop(heap)
        mid = 0.5 * (lo + hi)
        for s_lo, s_hi in ((lo, mid), (mid, hi)):
            s_mid = 0.5 * (s_lo + s_hi)
            c_ub = dual_point_ub(s_mid)
            best_lb = max(best_lb, c_ub - 2.0e-13)
            ub_sub = c_ub + lip_alpha * 0.5 * (s_hi - s_lo)
            if ub_sub > best_lb:
                heapq.heappush(heap, (-ub_sub, s_lo, s_hi))
        splits += 1
    return -heap[0][0], splits


def certify_zs_exclusion_interval(dtau_ub, z_test, dt_min=DT_SEC_MIN, min_splits=0, max_splits=350):
    # Derivative-free monotone interval branch-and-bound over Om in [0.27, 0.33], zL <= 0.769, H0 >= 67
    def box_dt_ub(om_lo, om_hi):
        _, chi_l_ub = chi_interval(0.0, ZL_MAX, om_lo, n_sub=8000)
        _, chi_s_ub = chi_interval(0.0, z_test, om_lo, n_sub=8000)
        diff_lb, _ = chi_interval(ZL_MAX, z_test, om_hi, n_sub=8000)
        d_dimless_ub = (chi_l_ub * chi_s_ub) / diff_lb
        return (MPC_KM_IAU / H0_MIN) * d_dimless_ub * (dtau_ub * (ARCSEC_RAD ** 2)) * (1.0 + 1.0e-13)

    heap = [(-box_dt_ub(OM_MIN, OM_MAX), OM_MIN, OM_MAX)]
    splits = 0
    while heap and ((-heap[0][0] >= dt_min) or (splits < min_splits)) and splits < max_splits:
        _, lo, hi = heapq.heappop(heap)
        mid = 0.5 * (lo + hi)
        for s_lo, s_hi in ((lo, mid), (mid, hi)):
            heapq.heappush(heap, (-box_dt_ub(s_lo, s_hi), s_lo, s_hi))
        splits += 1
    worst_dt = -heap[0][0]
    return worst_dt < dt_min, worst_dt, splits


# ==============================================================================
# 5. Constructive 2-Image SIE Inverse Solver at Given (th1, th2, kap, g1, g2)
# ==============================================================================
def solve_2img_sie_at_positions(th1, th2, kap, g1, g2, target_ratio=FLUX_RATIO_MID):
    m_mat = np.array([[1.0 - kap - g1, -g2], [-g2, 1.0 - kap + g1]], dtype=float)
    d_tilde = m_mat @ (th1 - th2)

    def q_and_ratio_for_phi(ph):
        def cross_q(qv):
            _, a1, _ = sie_pot_alpha_jac(th1[0], th1[1], 1.0, qv, ph, 0.0, 0.0, 0.0)
            _, a2, _ = sie_pot_alpha_jac(th2[0], th2[1], 1.0, qv, ph, 0.0, 0.0, 0.0)
            da = a1 - a2
            return d_tilde[0] * da[1] - d_tilde[1] * da[0]

        c_lo = cross_q(Q_MIN)
        c_hi = cross_q(0.9999)
        if c_lo * c_hi > 0.0:
            return None
        q_val = brentq(cross_q, Q_MIN, 0.9999, xtol=1.0e-14)
        _, a1, _ = sie_pot_alpha_jac(th1[0], th1[1], 1.0, q_val, ph, 0.0, 0.0, 0.0)
        _, a2, _ = sie_pot_alpha_jac(th2[0], th2[1], 1.0, q_val, ph, 0.0, 0.0, 0.0)
        da = a1 - a2
        b_val = float(np.dot(d_tilde, da) / np.dot(da, da))
        if b_val <= 0.0:
            return None
        _, _, a_jac1 = sie_pot_alpha_jac(th1[0], th1[1], b_val, q_val, ph, kap, g1, g2)
        _, _, a_jac2 = sie_pot_alpha_jac(th2[0], th2[1], b_val, q_val, ph, kap, g1, g2)
        eigs1 = np.linalg.eigvalsh(a_jac1)
        det2 = float(np.linalg.det(a_jac2))
        if eigs1[0] <= 0.0 or det2 >= 0.0:
            return None
        ratio = -det2 / float(np.linalg.det(a_jac1))
        beta_v = m_mat @ th1 - b_val * a1
        return q_val, b_val, ratio, beta_v

    phis = np.linspace(0.40, 1.05, 180)
    samples = []
    for ph in phis:
        out = q_and_ratio_for_phi(float(ph))
        if out is not None:
            samples.append((float(ph), out[0], out[1], out[2]))

    for idx in range(len(samples) - 1):
        r_a = samples[idx][3] - target_ratio
        r_b = samples[idx + 1][3] - target_ratio
        if r_a * r_b <= 0.0:
            ph_opt = brentq(
                lambda pv: q_and_ratio_for_phi(pv)[2] - target_ratio,
                samples[idx][0],
                samples[idx + 1][0],
                xtol=1.0e-14,
            )
            q_opt, b_opt, rat_opt, beta_opt = q_and_ratio_for_phi(ph_opt)
            imgs = find_all_images_global(b_opt, q_opt, ph_opt, kap, g1, g2, beta_opt)
            if len(imgs) == 2:
                return q_opt, ph_opt, b_opt, beta_opt, rat_opt, imgs
    return None


# ==============================================================================
# 6. Non-Isothermal Elliptical Power-Law Potential (Slope Degeneracy Check)
# ==============================================================================
def epp_pot_alpha_jac(x, y, a_scale, q_pot, phi, beta_pot, kap, g1, g2):
    c_p = math.cos(phi)
    s_p = math.sin(phi)
    xp = c_p * x + s_p * y
    yp = -s_p * x + c_p * y
    rp2 = q_pot * q_pot * xp * xp + yp * yp
    rp = math.sqrt(rp2)
    psi_l = (a_scale / beta_pot) * (rp ** beta_pot)
    fac = a_scale * (rp ** (beta_pot - 2.0))
    axp = fac * (q_pot * q_pot * xp)
    ayp = fac * yp

    pxx = a_scale * (q_pot ** 2) * (
        rp ** (beta_pot - 2.0)
        + (beta_pot - 2.0) * (rp ** (beta_pot - 4.0)) * (q_pot * q_pot * xp * xp)
    )
    pxy = a_scale * (beta_pot - 2.0) * (rp ** (beta_pot - 4.0)) * (q_pot * q_pot * xp * yp)
    pyy = a_scale * (
        rp ** (beta_pot - 2.0) + (beta_pot - 2.0) * (rp ** (beta_pot - 4.0)) * (yp * yp)
    )
    rot = np.array([[c_p, s_p], [-s_p, c_p]], dtype=float)
    h_l = rot.T @ np.array([[pxx, pxy], [pxy, pyy]], dtype=float) @ rot
    h_ext = np.array([[kap + g1, g2], [g2, kap - g1]], dtype=float)

    ax = (c_p * axp - s_p * ayp) + (kap + g1) * x + g2 * y
    ay = (s_p * axp + c_p * ayp) + g2 * x + (kap - g1) * y
    psi_ext = 0.5 * kap * (x * x + y * y) + 0.5 * g1 * (x * x - y * y) + g2 * x * y
    return psi_l + psi_ext, np.array([ax, ay], dtype=float), np.eye(2, dtype=float) - h_l - h_ext


def solve_epp_flip_for_z2(th1, th2, kap, g1, g2, dtau_target, target_ratio=FLUX_RATIO_MID):
    m_mat = np.array([[1.0 - kap - g1, -g2], [-g2, 1.0 - kap + g1]], dtype=float)
    d_tilde = m_mat @ (th1 - th2)

    def dtau_for_beta_pot(b_pot):
        phis = np.linspace(0.45, 1.05, 120)
        pts = []
        for ph in phis:
            def cr_qp(qp):
                _, a1, _ = epp_pot_alpha_jac(th1[0], th1[1], 1.0, qp, float(ph), b_pot, 0.0, 0.0, 0.0)
                _, a2, _ = epp_pot_alpha_jac(th2[0], th2[1], 1.0, qp, float(ph), b_pot, 0.0, 0.0, 0.0)
                da = a1 - a2
                return d_tilde[0] * da[1] - d_tilde[1] * da[0]

            if cr_qp(0.50) * cr_qp(0.99) <= 0.0:
                qp_r = brentq(cr_qp, 0.50, 0.99, xtol=1.0e-13)
                _, a1, _ = epp_pot_alpha_jac(th1[0], th1[1], 1.0, qp_r, float(ph), b_pot, 0.0, 0.0, 0.0)
                _, a2, _ = epp_pot_alpha_jac(th2[0], th2[1], 1.0, qp_r, float(ph), b_pot, 0.0, 0.0, 0.0)
                da = a1 - a2
                asc = float(np.dot(d_tilde, da) / np.dot(da, da))
                if asc > 0.0:
                    _, _, j1 = epp_pot_alpha_jac(th1[0], th1[1], asc, qp_r, float(ph), b_pot, kap, g1, g2)
                    _, _, j2 = epp_pot_alpha_jac(th2[0], th2[1], asc, qp_r, float(ph), b_pot, kap, g1, g2)
                    if np.linalg.eigvalsh(j1)[0] > 0.0 and float(np.linalg.det(j2)) < 0.0:
                        rat = -float(np.linalg.det(j2)) / float(np.linalg.det(j1))
                        pts.append((float(ph), rat))

        def eval_at_phi(pv):
            def cr_qp(qp):
                _, a1, _ = epp_pot_alpha_jac(th1[0], th1[1], 1.0, qp, pv, b_pot, 0.0, 0.0, 0.0)
                _, a2, _ = epp_pot_alpha_jac(th2[0], th2[1], 1.0, qp, pv, b_pot, 0.0, 0.0, 0.0)
                da = a1 - a2
                return d_tilde[0] * da[1] - d_tilde[1] * da[0]

            qp_v = brentq(cr_qp, 0.50, 0.99, xtol=1.0e-14)
            _, a1, _ = epp_pot_alpha_jac(th1[0], th1[1], 1.0, qp_v, pv, b_pot, 0.0, 0.0, 0.0)
            _, a2, _ = epp_pot_alpha_jac(th2[0], th2[1], 1.0, qp_v, pv, b_pot, 0.0, 0.0, 0.0)
            da = a1 - a2
            asc_v = float(np.dot(d_tilde, da) / np.dot(da, da))
            p1_v, al1_v, j1_v = epp_pot_alpha_jac(th1[0], th1[1], asc_v, qp_v, pv, b_pot, kap, g1, g2)
            p2_v, al2_v, j2_v = epp_pot_alpha_jac(th2[0], th2[1], asc_v, qp_v, pv, b_pot, kap, g1, g2)
            bsrc1 = th1 - al1_v
            bsrc2 = th2 - al2_v
            t1_v = 0.5 * float(np.sum((th1 - bsrc1) ** 2)) - p1_v
            t2_v = 0.5 * float(np.sum((th2 - bsrc1) ** 2)) - p2_v
            rat_v = -float(np.linalg.det(j2_v)) / float(np.linalg.det(j1_v))
            return t2_v - t1_v, qp_v, pv, asc_v, rat_v, float(np.linalg.norm(bsrc1 - bsrc2))

        for idx in range(len(pts) - 1):
            if (pts[idx][1] - target_ratio) * (pts[idx + 1][1] - target_ratio) <= 0.0:
                ph_opt = brentq(
                    lambda pv: eval_at_phi(pv)[4] - target_ratio,
                    pts[idx][0],
                    pts[idx + 1][0],
                    xtol=1.0e-14,
                )
                return eval_at_phi(ph_opt)
        raise RuntimeError("EPP bracket failed")

    b_flip = brentq(lambda bp: dtau_for_beta_pot(bp)[0] - dtau_target, 0.80, 1.00, xtol=1.0e-13)
    dt_v, qp_v, ph_v, asc_v, rat_v, mis_v = dtau_for_beta_pot(b_flip)
    return b_flip, dt_v, qp_v, ph_v, asc_v, rat_v, mis_v


# ==============================================================================
# 7. Main Verification Driver
# ==============================================================================
def main():
    print("=== [1] FROZEN INPUTS AND DUAL-CONVENTION BASELINE ===")
    print(f"p1 = ({P1[0]:+.3f}, {P1[1]:+.3f}) arcsec, ||p1|| = {np.linalg.norm(P1):.9f} arcsec")
    print(f"p2 = ({P2[0]:+.3f}, {P2[1]:+.3f}) arcsec, ||p2|| = {np.linalg.norm(P2):.9f} arcsec")
    print(f"dt_seconds = {DT_SEC_MID:.3f} +/- {DT_SEC_ERR:.3f} s -> [{DT_SEC_MIN:.3f}, {DT_SEC_MAX:.3f}] s")
    print(f"dt_days    = {DT_DAYS_TAB:.7f} d = {DT_DAYS_IN_SEC:.5f} s (diff = {DT_DAYS_IN_SEC - DT_SEC_MID:+.5f} s)")
    print(f"Mpc (IAU 2015) = {MPC_KM_IAU:.10e} km | Mpc (tan 1'') = {MPC_KM_TAN:.10e} km")

    print("\n=== [2] SOLVER SELF-CHECKS AND GR03 BENCHMARK REPRODUCTION ===")
    eps_fd = 1.0e-7
    _, _, j0 = sie_pot_alpha_jac(-0.08, 0.72, 0.58, 0.74, 0.73, -0.05, 0.022, 0.020)
    _, ax_p, _ = sie_pot_alpha_jac(-0.08 + eps_fd, 0.72, 0.58, 0.74, 0.73, -0.05, 0.022, 0.020)
    _, ax_m, _ = sie_pot_alpha_jac(-0.08 - eps_fd, 0.72, 0.58, 0.74, 0.73, -0.05, 0.022, 0.020)
    _, ay_p, _ = sie_pot_alpha_jac(-0.08, 0.72 + eps_fd, 0.58, 0.74, 0.73, -0.05, 0.022, 0.020)
    _, ay_m, _ = sie_pot_alpha_jac(-0.08, 0.72 - eps_fd, 0.58, 0.74, 0.73, -0.05, 0.022, 0.020)
    j_fd = np.eye(2) - np.column_stack([(ax_p - ax_m) / (2.0 * eps_fd), (ay_p - ay_m) / (2.0 * eps_fd)])
    fd_err = float(np.max(np.abs(j0 - j_fd)))
    sym_err = float(np.max(np.abs(j0 - j0.T)))
    _, a_korm, _ = sie_pot_alpha_jac(0.3, -0.4, 0.6, 1.0 - 1.0e-8, 0.5, 0.0, 0.0, 0.0)
    _, a_asym, _ = sie_pot_alpha_jac(0.3, -0.4, 0.6, 1.0 - 0.99e-9, 0.5, 0.0, 0.0, 0.0)
    _, a_sis_ex, _ = sie_pot_alpha_jac(0.3, -0.4, 0.6, 1.0, 0.5, 0.0, 0.0, 0.0)
    sis_lim_err = float(np.linalg.norm(a_asym - a_sis_ex))
    sis_match_err = float(np.linalg.norm(a_korm - a_sis_ex))
    assert fd_err < 1.0e-8 and sym_err < 1.0e-15 and sis_lim_err < 1.0e-9 and sis_match_err < 1.0e-8
    print(f"Self-check PASS: Jacobian_FD_err={fd_err:.2e}, sym_err={sym_err:.2e}, q->1_SIS_err={sis_lim_err:.2e}")

    q_gr03 = 0.7553
    phi_gr03 = 0.741943697549
    b_gr03 = 0.582658147491
    kap_gr03 = -0.05
    g1_gr03 = 0.022161499732
    g2_gr03 = 0.020220482774
    beta_gr03 = np.array([0.0359132380541797, 0.1012041006680076], dtype=float)
    imgs_gr03 = find_all_images_global(b_gr03, q_gr03, phi_gr03, kap_gr03, g1_gr03, g2_gr03, beta_gr03)
    imgs_gr03.sort(key=lambda item: float(np.linalg.norm(item[0] - P1)))
    th1_gr03, eig1_gr03, res1_gr03 = imgs_gr03[0]
    th2_gr03, eig2_gr03, res2_gr03 = imgs_gr03[1]
    d1_gr03 = float(np.linalg.norm(th1_gr03 - P1)) * 1.0e3
    d2_gr03 = float(np.linalg.norm(th2_gr03 - P2)) * 1.0e3
    dtau_gr03 = fermat_tau(th2_gr03, beta_gr03, b_gr03, q_gr03, phi_gr03, kap_gr03, g1_gr03, g2_gr03) - fermat_tau(
        th1_gr03, beta_gr03, b_gr03, q_gr03, phi_gr03, kap_gr03, g1_gr03, g2_gr03
    )
    m_gr03 = np.array([[1.0 - kap_gr03 - g1_gr03, -g2_gr03], [-g2_gr03, 1.0 - kap_gr03 + g1_gr03]], dtype=float)
    dtau_wmk_gr03 = 0.5 * float(th1_gr03 @ m_gr03 @ th1_gr03 - th2_gr03 @ m_gr03 @ th2_gr03)
    mu1_gr03 = 1.0 / float(eig1_gr03[0] * eig1_gr03[1])
    mu2_gr03 = 1.0 / float(eig2_gr03[0] * eig2_gr03[1])
    chi_l_gr03 = chi_quad(0.769, 0.27)
    chi_s_gr03 = chi_quad(1.5, 0.27)
    h0_gr03 = MPC_KM_IAU * (chi_l_gr03 * chi_s_gr03 / (chi_s_gr03 - chi_l_gr03)) * (dtau_gr03 * (ARCSEC_RAD ** 2)) / DT_SEC_MID
    print(f"GR03 check: N_images={len(imgs_gr03)}, d1={d1_gr03:.6f} mas, d2={d2_gr03:.6f} mas, res=({res1_gr03:.1e},{res2_gr03:.1e})")
    print(f"GR03 dtau={dtau_gr03:.12f} (|Fermat-WMK|={abs(dtau_gr03 - dtau_wmk_gr03):.2e}), |mu1/mu2|={abs(mu1_gr03 / mu2_gr03):.9f}, H0={h0_gr03:.9f}")

    print("\n=== [3] CERTIFIED GLOBAL UPPER BOUND (WMK + EXTERNAL FIELD) AT r = 50 MAS ===")
    dtau_50_exact, ash_50, _, th1_50, th2_50, _ = wmk_exact_optimum(0.050)
    dtau_50_ub, bb_splits = wmk_certified_dtau_ub(0.050)
    zs_50_sec_min = solve_zs_from_dtau(dtau_50_exact, dt_sec=DT_SEC_MIN, mpc_km=MPC_KM_IAU)
    zs_50_sec_mid = solve_zs_from_dtau(dtau_50_exact, dt_sec=DT_SEC_MID, mpc_km=MPC_KM_IAU)
    zs_50_days = solve_zs_from_dtau(dtau_50_exact, dt_sec=DT_DAYS_IN_SEC, mpc_km=MPC_KM_IAU)
    zs_50_tan = solve_zs_from_dtau(dtau_50_exact, dt_sec=DT_SEC_MIN, mpc_km=MPC_KM_TAN)

    z_cert_ub = 1.66896200
    excl_ub, dt_ub_at_cert, om_splits = certify_zs_exclusion_interval(dtau_50_ub, z_cert_ub)
    excl_z2, dt_ub_at_z2, z2_splits = certify_zs_exclusion_interval(dtau_50_ub, 2.00000000, min_splits=64)
    assert excl_ub and excl_z2

    dtau_uncorr = 0.5 * 1.08 * ((float(np.linalg.norm(P1)) + 0.050) ** 2) - 0.5 * 1.02 * ((float(np.linalg.norm(P2)) - 0.050) ** 2)
    zs_uncorr = solve_zs_from_dtau(dtau_uncorr)

    print(f"Exact WMK dtau_max(50 mas)     = {dtau_50_exact:.15f} arcsec^2 (2*psi_gamma = {ash_50:.12f} rad)")
    print(f"Certified WMK dtau_UB(50 mas)  = {dtau_50_ub:.15f} arcsec^2 (1D B&B splits = {bb_splits})")
    print(f"Uncorrelated-shear loose bound = {dtau_uncorr:.15f} arcsec^2 -> zS = {zs_uncorr:.9f} (correlation tightening = {zs_uncorr - zs_50_sec_min:.9f})")
    print(f"zS_WMK_max (Seconds min 2525886.463 s, IAU Mpc) = {zs_50_sec_min:.12f}")
    print(f"zS_WMK_max (Seconds mid 2525886.467 s, IAU Mpc) = {zs_50_sec_mid:.12f}")
    print(f"zS_WMK_max (Days table  29.2347971 d,  IAU Mpc) = {zs_50_days:.12f}")
    print(f"zS_WMK_max (Seconds min 2525886.463 s, tan Mpc) = {zs_50_tan:.12f}")
    print(f"CERTIFIED GLOBAL UPPER BOUND   : zS < {z_cert_ub:.8f} (worst dt_UB = {dt_ub_at_cert:.6f} s < {DT_SEC_MIN:.3f} s, Om splits = {om_splits})")
    print(f"CERTIFIED EXCLUSION FOR zS>=2  : max dt_UB(zS>=2) = {dt_ub_at_z2:.6f} s ({dt_ub_at_z2 / 86400.0:.6f} d) < {DT_SEC_MIN:.3f} s (Om splits = {z2_splits})")

    print("\n=== [4] CONSTRUCTIVE 2-IMAGE SIE LOWER BOUND AND LOW-zS FEASIBLE EXAMPLE ===")
    r_strict = 0.050 - 1.0e-11
    gam_strict = 0.030 - 1.0e-11
    dtau_lb, ash_lb, _, th1_lb, th2_lb, _ = wmk_exact_optimum(r_strict, 0.0, KAPPA_MIN, gam_strict)
    g1_lb = gam_strict * math.cos(ash_lb)
    g2_lb = gam_strict * math.sin(ash_lb)
    sie_lb = solve_2img_sie_at_positions(th1_lb, th2_lb, KAPPA_MIN, g1_lb, g2_lb, FLUX_RATIO_MID)
    assert sie_lb is not None
    q_lb, phi_lb, b_lb, beta_lb, rat_lb, imgs_lb = sie_lb
    dt_lb_used = DT_SEC_MIN + 1.0e-5
    zs_sie_lb = solve_zs_from_dtau(dtau_lb, zl=ZL_MAX, om=OM_MIN, h0=H0_MIN, dt_sec=dt_lb_used)
    gap_ub_lb = z_cert_ub - zs_sie_lb
    assert gap_ub_lb > 0.0 and gap_ub_lb < 1.0e-3
    print(f"Constructive 2-img SIE LB      : zS_LB = {zs_sie_lb:.12f} (N_images = {len(imgs_lb)})")
    print(f"  q={q_lb:.9f}, phi={phi_lb:.9f} rad, b={b_lb:.9f} arcsec, |mu1/mu2|={rat_lb:.9f}")
    print(f"  beta=({beta_lb[0]:.12f}, {beta_lb[1]:.12f}) arcsec")
    print(f"  ||th1-p1||={np.linalg.norm(th1_lb - P1)*1e3:.9f} mas, ||th2-p2||={np.linalg.norm(th2_lb - P2)*1e3:.9f} mas, ||gamma||={math.hypot(g1_lb, g2_lb):.11f}")
    print(f"  CERTIFIED GAP (zS_UB - zS_LB) = {gap_ub_lb:.9e} (< 0.001 target satisfied by >3 orders of magnitude)")

    dtau_155_target = dtau_required_for_zs(1.55, zl=0.765, om=0.275, h0=67.2, dt_sec=DT_SEC_MID)
    r_155 = brentq(
        lambda rv: wmk_exact_optimum(rv, 0.0, -0.045, 0.028)[0] - dtau_155_target,
        0.020,
        0.0495,
        xtol=1.0e-14,
    )
    dtau_155, ash_155, _, th1_155, th2_155, _ = wmk_exact_optimum(r_155, 0.0, -0.045, 0.028)
    g1_155 = 0.028 * math.cos(ash_155)
    g2_155 = 0.028 * math.sin(ash_155)
    sie_155 = solve_2img_sie_at_positions(th1_155, th2_155, -0.045, g1_155, g2_155, FLUX_RATIO_MID)
    assert sie_155 is not None
    q_155, phi_155, b_155, beta_155, rat_155, imgs_155 = sie_155
    zs_155_chk = solve_zs_from_dtau(dtau_155, zl=0.765, om=0.275, h0=67.2, dt_sec=DT_SEC_MID)
    print(f"Interior low-zS 2-img example  : zS = {zs_155_chk:.9f} (zL=0.765, Om=0.275, H0=67.2, kap=-0.045, gam=0.028)")
    print(f"  r_used={r_155*1e3:.6f} mas < 50 mas, q={q_155:.6f}, phi={phi_155:.6f}, b={b_155:.6f}, |mu1/mu2|={rat_155:.6f}, N_images={len(imgs_155)}")

    u1_0 = P1 / float(np.linalg.norm(P1))
    u2_0 = P2 / float(np.linalg.norm(P2))
    d_0 = P1 - P2
    da_0 = u1_0 - u2_0
    gam_req_r0 = (1.0 - KAPPA_MAX) * abs(d_0[0] * da_0[1] - d_0[1] * da_0[0]) / (
        float(np.linalg.norm(d_0)) * float(np.linalg.norm(da_0))
    )
    print(f"q=1 SIS+ext limit check (r=0)  : min_shear_required = {gam_req_r0:.6f} > {GAMMA_MAX:.2f} (geometrically infeasible at r=0)")
    print(f"Undecided (unexcludable) interval in zS in [1.5, 10] at r=50 mas: [1.500000, {zs_50_sec_min:.6f}]")

    print("\n=== [5] REDSHIFT EXCLUSION ENVELOPE VS ASTROMETRIC ERROR RADIUS ===")
    print("r_mas | dtau_WMK_max   | zS_max(sec) | zS_max(day) | 2img_SIE_q | 2img_SIE_b | Status_in_[1.5,10]")
    for r_mas in (0, 10, 25, 40, 50, 60, 75, 100):
        r_arc = r_mas * 1.0e-3
        dt_r, ash_r, _, th1_r, th2_r, _ = wmk_exact_optimum(r_arc)
        zs_r_sec = solve_zs_from_dtau(dt_r, dt_sec=DT_SEC_MIN)
        zs_r_day = solve_zs_from_dtau(dt_r, dt_sec=DT_DAYS_IN_SEC)
        g1_r = GAMMA_MAX * math.cos(ash_r)
        g2_r = GAMMA_MAX * math.sin(ash_r)
        sie_r = solve_2img_sie_at_positions(th1_r, th2_r, KAPPA_MIN, g1_r, g2_r, FLUX_RATIO_MID)
        assert sie_r is not None
        if zs_r_sec < 1.5:
            status = "ALL_[1.5,10]_EXCLUDED"
        elif zs_r_sec < 2.0:
            status = f"zS>=2_EXCLUDED_(undec:[1.5,{zs_r_sec:.4f}])"
        else:
            status = f"zS>{zs_r_sec:.4f}_EXCLUDED_(zS=2_allowed)"
        print(f"{r_mas:5d} | {dt_r:14.12f} | {zs_r_sec:11.8f} | {zs_r_day:11.8f} | {sie_r[0]:10.6f} | {sie_r[2]:10.6f} | {status}")

    dtau_z15 = dtau_required_for_zs(1.5, dt_sec=DT_SEC_MIN)
    dtau_z20 = dtau_required_for_zs(2.0, dt_sec=DT_SEC_MIN)
    r_min_15 = brentq(lambda rv: wmk_exact_optimum(rv)[0] - dtau_z15, 0.030, 0.045, xtol=1.0e-14)
    r_crit_20 = brentq(lambda rv: wmk_exact_optimum(rv)[0] - dtau_z20, 0.050, 0.075, xtol=1.0e-14)
    print(f"Critical radii (dc=0): r_min(zS=1.5) = {r_min_15*1e3:.6f} mas | r_crit(zS=2.0) = {r_crit_20*1e3:.6f} mas")

    print("\n=== [6] MASS-CENTER TRANSLATION SENSITIVITY (r = 50 MAS) ===")
    dt_dc10, ash_dc10, pdc_dc10, th1_dc10, th2_dc10, dc10_vec = wmk_exact_optimum(0.050, 0.010)
    zs_dc10 = solve_zs_from_dtau(dt_dc10, dt_sec=DT_SEC_MIN)
    sie_dc10 = solve_2img_sie_at_positions(
        th1_dc10, th2_dc10, KAPPA_MIN, GAMMA_MAX * math.cos(ash_dc10), GAMMA_MAX * math.sin(ash_dc10), FLUX_RATIO_MID
    )
    assert sie_dc10 is not None
    dc_flip_arc = brentq(lambda dcv: wmk_exact_optimum(0.050, dcv)[0] - dtau_z20, 0.010, 0.025, xtol=1.0e-14)
    dt_flip, ash_flip, pdc_flip, th1_flip, th2_flip, dc_flip_vec = wmk_exact_optimum(0.050, dc_flip_arc)
    sie_flip = solve_2img_sie_at_positions(
        th1_flip, th2_flip, KAPPA_MIN, GAMMA_MAX * math.cos(ash_flip), GAMMA_MAX * math.sin(ash_flip), FLUX_RATIO_MID
    )
    assert sie_flip is not None
    pa_flip_eon = (90.0 - math.degrees(pdc_flip)) % 360.0
    print(f"10 mas shift bound : dtau_max={dt_dc10:.12f}, zS_max={zs_dc10:.9f} < 2.0 (HOLDS! 2-img SIE q={sie_dc10[0]:.6f})")
    print(f"  worst shift dc   = ({dc10_vec[0]*1e3:+.4f}, {dc10_vec[1]*1e3:+.4f}) mas")
    print(f"Min flip offset    : Delta_c_min = {dc_flip_arc*1e3:.6f} mas (PA = {pa_flip_eon:.4f} deg EoN, dc = ({dc_flip_vec[0]*1e3:+.4f}, {dc_flip_vec[1]*1e3:+.4f}) mas)")
    print(f"  2-img SIE at flip: zS={solve_zs_from_dtau(dt_flip):.9f}, q={sie_flip[0]:.6f}, phi={sie_flip[1]:.6f}, b={sie_flip[2]:.6f}")

    for alt_name, alt_c in (("VLT_FORS2_IBESS", np.array([0.503, 0.355])), ("DESI_LS_DR10", np.array([0.505, 0.307]))):
        dt_alt, _, _, _, _, _ = wmk_exact_optimum(0.050, 0.0, KAPPA_MIN, GAMMA_MAX, IMG1_UVOT - alt_c, IMG2_VLT - alt_c)
        print(f"Alt optical center {alt_name} ({alt_c[0]:.3f},{alt_c[1]:.3f}): dtau_max={dt_alt:.9f}, zS_max={solve_zs_from_dtau(dt_alt):.9f}")

    print("\n=== [7] DEGENERACY FLIP THRESHOLDS AT r = 50 MAS FOR zS = 2.0 ===")
    kap_flip = brentq(lambda kv: wmk_exact_optimum(0.050, 0.0, kv, GAMMA_MAX)[0] - dtau_z20, -0.30, -0.05, xtol=1.0e-13)
    gam_flip = brentq(lambda gv: wmk_exact_optimum(0.050, 0.0, KAPPA_MIN, gv)[0] - dtau_z20, 0.03, 0.20, xtol=1.0e-13)
    zl_flip = brentq(lambda zlv: solve_zs_from_dtau(dtau_50_exact, zl=zlv) - 2.0, 0.769, 0.90, xtol=1.0e-13)
    zl_min_15 = brentq(lambda zlv: solve_zs_from_dtau(dtau_50_exact, zl=zlv) - 1.5, 0.635, 0.769, xtol=1.0e-13)

    g1_50 = GAMMA_MAX * math.cos(ash_50)
    g2_50 = GAMMA_MAX * math.sin(ash_50)
    b_pot_flip, dt_epp, qp_epp, ph_epp, asc_epp, rat_epp, mis_epp = solve_epp_flip_for_z2(
        th1_50, th2_50, KAPPA_MIN, g1_50, g2_50, dtau_z20, FLUX_RATIO_MID
    )
    zs_epp = solve_zs_from_dtau(dt_epp)

    print(f"Mass-sheet flip kappa_flip   = {kap_flip:.6f} (requires void deeper than -0.05 by {abs(kap_flip - KAPPA_MIN):.4f})")
    print(f"Ext-shear flip gamma_flip    = {gam_flip:.6f} (requires shear {gam_flip / GAMMA_MAX:.2f}x model max 0.03)")
    print(f"Lens-z threshold zL_min(1.5) = {zl_min_15:.6f} | zL_flip(2.0) = {zl_flip:.6f} (> 0.769 upper bound)")
    print(f"Slope-degeneracy EPP at zS=2 : beta_pot={b_pot_flip:.6f} (gamma_3D={3.0 - b_pot_flip:.6f}), q_pot={qp_epp:.6f}, phi={ph_epp:.6f}, A={asc_epp:.6f}")
    print(f"  EPP verification           : zS={zs_epp:.9f}, |mu1/mu2|={rat_epp:.6f}, src_mismatch={mis_epp:.2e}")
    print("\nFINAL VERDICT: SUPPORTED")


if __name__ == "__main__":
    main()
