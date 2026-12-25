#!/usr/bin/env python3
# DZ02 Standalone Verification and Signal-Recovery Audit Script
# Dependencies: Python >= 3.9, numpy, scipy
import hashlib
import math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
# Constants and pre-frozen protocol parameters
C_KM_S = 299792.458
V_INJ = 369.82
D_L_DEG = 264.021
D_B_DEG = 48.253
EXPECTED_BYTES = 20458
EXPECTED_SHA256 = "10cefa23a167c2af8488554a9cc2476fc5986038f77fdbaa5e5c7e2dd918ddeb"
BETA_MAX = 0.01
# Standard IAU/Hipparcos J2000 equatorial-to-Galactic rotation matrix
R_EQ2GAL = np.array([
    [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
    [0.4941094278755837, -0.4448296299600112, 0.7469822444972189],
    [-0.8676661490190047, -0.1980763734312015, 0.4559837761750669],
], dtype=np.float64)
# Helper functions for geometry and summary-matrix reconstruction
def lb_to_unit(l_deg, b_deg):
    lr = math.radians(l_deg)
    br = math.radians(b_deg)
    return np.array([math.cos(br) * math.cos(lr), math.cos(br) * math.sin(lr), math.sin(br)], dtype=np.float64)
# Convert 3D Galactic unit vector back to (l, b) and J2000 (RA, DEC)
def vec_to_angles(vec):
    v = vec / np.linalg.norm(vec)
    l_deg = math.degrees(math.atan2(v[1], v[0])) % 360.0
    b_deg = math.degrees(math.asin(max(-1.0, min(1.0, float(v[2])))))
    eq = R_EQ2GAL.T.dot(v)
    ra_deg = math.degrees(math.atan2(eq[1], eq[0])) % 360.0
    dec_deg = math.degrees(math.asin(max(-1.0, min(1.0, float(eq[2])))))
    return l_deg, b_deg, ra_deg, dec_deg
# Build 11x11 matrix M from object arrays (z_prime, n_vecs, weights, shell_ids)
def build_summary_matrix(z_p, n_vecs, weights, shell_ids):
    u = 1.0 + z_p
    mat = np.zeros((11, 11), dtype=np.float64)
    for j in np.unique(shell_ids):
        idx = (shell_ids == j)
        uj = u[idx]
        nj = n_vecs[idx]
        wj = weights[idx]
        w_sum = float(np.sum(wj))
        a_val = float(np.sum(wj * uj)) / w_sum
        b_vec = np.sum((wj * uj)[:, None] * nj, axis=0) / w_sum
        q = (wj * wj) / float(np.sum(wj * wj))
        nx, ny, nz = nj[:, 0], nj[:, 1], nj[:, 2]
        bx, by, bz = b_vec[0], b_vec[1], b_vec[2]
        h = np.column_stack([
            uj - a_val,
            np.full_like(uj, a_val),
            bx - a_val * nx,
            by - a_val * ny,
            bz - a_val * nz,
            bx * nx,
            by * ny,
            bz * nz,
            bx * ny + by * nx,
            bx * nz + bz * nx,
            by * nz + bz * ny,
        ])
        mat += (h * q[:, None]).T.dot(h)
    return mat
# Direct per-object objective from Eqs. (1)-(2)-(4)-(5)-(8)-(9)
def direct_objective(beta, z_p, n_vecs, weights, shell_ids):
    b2 = float(np.dot(beta, beta))
    gamma = 1.0 / math.sqrt(1.0 - b2)
    u = 1.0 + z_p
    delta = gamma * (1.0 + n_vecs.dot(beta))
    total = 0.0
    for j in np.unique(shell_ids):
        idx = (shell_ids == j)
        wj = weights[idx]
        zj = float(np.sum(wj * (u[idx] * delta[idx] - 1.0))) / float(np.sum(wj))
        res = z_p[idx] - (zj - (1.0 + zj) * n_vecs[idx].dot(beta))
        q = (wj * wj) / float(np.sum(wj * wj))
        total += float(np.sum(q * res * res))
    return total
# 11-element coefficient vector c(beta) and 11x3 Jacobian J(beta)
def coeff_and_jac(beta, variant="exact"):
    bx, by, bz = float(beta[0]), float(beta[1]), float(beta[2])
    b2 = bx * bx + by * by + bz * bz
    if variant in ("exact", "gamma_noquad"):
        inv_1mb2 = 1.0 / (1.0 - b2)
        gamma = math.sqrt(inv_1mb2)
        dg = (gamma * inv_1mb2) * np.array([bx, by, bz], dtype=np.float64)
    else:
        gamma = 1.0
        dg = np.zeros(3, dtype=np.float64)
    qscale = 1.0 if variant in ("exact", "gamma1_quad") else 0.0
    cv = np.array([
        1.0,
        1.0 - gamma,
        -gamma * bx,
        -gamma * by,
        -gamma * bz,
        qscale * gamma * bx * bx,
        qscale * gamma * by * by,
        qscale * gamma * bz * bz,
        qscale * gamma * bx * by,
        qscale * gamma * bx * bz,
        qscale * gamma * by * bz,
    ], dtype=np.float64)
    jac = np.zeros((11, 3), dtype=np.float64)
    jac[1, :] = -dg
    jac[2, :] = -dg * bx
    jac[2, 0] -= gamma
    jac[3, :] = -dg * by
    jac[3, 1] -= gamma
    jac[4, :] = -dg * bz
    jac[4, 2] -= gamma
    if qscale != 0.0:
        jac[5, :] = qscale * dg * (bx * bx)
        jac[5, 0] += 2.0 * qscale * gamma * bx
        jac[6, :] = qscale * dg * (by * by)
        jac[6, 1] += 2.0 * qscale * gamma * by
        jac[7, :] = qscale * dg * (bz * bz)
        jac[7, 2] += 2.0 * qscale * gamma * bz
        jac[8, :] = qscale * dg * (bx * by)
        jac[8, 0] += qscale * gamma * by
        jac[8, 1] += qscale * gamma * bx
        jac[9, :] = qscale * dg * (bx * bz)
        jac[9, 0] += qscale * gamma * bz
        jac[9, 2] += qscale * gamma * bx
        jac[10, :] = qscale * dg * (by * bz)
        jac[10, 1] += qscale * gamma * bz
        jac[10, 2] += qscale * gamma * by
    return cv, jac
# Optimize S(beta) = c(beta)^T M c(beta) over |beta| <= 0.01
def fit_matrix(mat, variant="exact"):
    if variant == "linear":
        beta = np.linalg.solve(mat[2:5, 2:5], mat[0, 2:5])
        hit_lin = False
        if np.linalg.norm(beta) > BETA_MAX:
            beta = beta * (BETA_MAX / np.linalg.norm(beta))
            hit_lin = True
        cv, jac = coeff_and_jac(beta, variant)
        s_val = float(cv.dot(mat.dot(cv)))
        grad = 2.0 * jac.T.dot(mat.dot(cv))
        hess = 2.0 * mat[2:5, 2:5]
        eigs = np.linalg.eigvalsh(hess)
        return beta, s_val, float(np.linalg.norm(grad)), float(eigs[-1] / eigs[0]), hess, hit_lin
    def fun_and_grad(b_vec):
        if float(np.dot(b_vec, b_vec)) >= 0.04:
            return 1.0e10, np.zeros(3, dtype=np.float64)
        cv, jac = coeff_and_jac(b_vec, variant)
        mc = mat.dot(cv)
        return float(cv.dot(mc)), 2.0 * jac.T.dot(mc)
    beta0 = np.linalg.solve(mat[2:5, 2:5], mat[0, 2:5])
    if np.linalg.norm(beta0) > 0.9 * BETA_MAX:
        beta0 = beta0 * (0.5 * BETA_MAX / np.linalg.norm(beta0))
    res = minimize(lambda x: fun_and_grad(x)[0], beta0, jac=lambda x: fun_and_grad(x)[1], method="BFGS", options={"gtol": 1.0e-15, "maxiter": 500})
    beta = res.x.copy()
    eps = 1.0e-8
    hess = np.zeros((3, 3), dtype=np.float64)
    for _ in range(12):
        s_val, grad = fun_and_grad(beta)
        for k in range(3):
            dp = np.zeros(3, dtype=np.float64)
            dp[k] = eps
            hess[:, k] = (fun_and_grad(beta + dp)[1] - fun_and_grad(beta - dp)[1]) / (2.0 * eps)
        hess = 0.5 * (hess + hess.T)
        if float(np.linalg.norm(grad)) < 1.0e-15:
            break
        step = np.linalg.solve(hess, grad)
        if np.linalg.norm(beta - step) >= 0.05:
            break
        beta = beta - step
    hit_boundary = False
    if float(np.linalg.norm(beta)) > BETA_MAX:
        hit_boundary = True
        b_init = beta0 if np.linalg.norm(beta0) <= BETA_MAX else np.zeros(3, dtype=np.float64)
        con = {"type": "ineq", "fun": lambda x: BETA_MAX * BETA_MAX - float(np.dot(x, x)), "jac": lambda x: -2.0 * x}
        res_c = minimize(lambda x: fun_and_grad(x)[0], b_init, jac=lambda x: fun_and_grad(x)[1], method="SLSQP", constraints=[con], options={"ftol": 1.0e-15, "maxiter": 500})
        beta = res_c.x.copy()
        for k in range(3):
            dp = np.zeros(3, dtype=np.float64)
            dp[k] = eps
            hess[:, k] = (fun_and_grad(beta + dp)[1] - fun_and_grad(beta - dp)[1]) / (2.0 * eps)
        hess = 0.5 * (hess + hess.T)
    s_val, grad = fun_and_grad(beta)
    eigs = np.linalg.eigvalsh(hess)
    cond = float(eigs[-1] / eigs[0]) if eigs[0] > 0.0 else float("inf")
    return beta, s_val, float(np.linalg.norm(grad)), cond, hess, hit_boundary
# Load and hash-verify DZ02.txt from same directory without echoing input matrices
def load_frozen_input():
    here = Path(__file__).resolve().parent if "__file__" in globals() else Path(".")
    path = here / "DZ02.txt"
    if not path.exists():
        path = Path("DZ02.txt")
    raw = path.read_bytes()
    n_bytes = len(raw)
    sha = hashlib.sha256(raw).hexdigest()
    if n_bytes != EXPECTED_BYTES or sha != EXPECTED_SHA256:
        raise RuntimeError(f"DZ02.txt integrity mismatch: bytes={n_bytes}, sha256={sha}")
    rows = {}
    order = []
    for line in raw.decode("ascii").splitlines():
        parts = line.split(" ")
        if len(parts) != 69:
            raise RuntimeError(f"Unexpected column count {len(parts)} on row {parts[0]}")
        label = parts[0]
        n_obj = int(parts[1])
        n_shells = int(parts[2])
        vals = [float(x) for x in parts[3:]]
        mat = np.zeros((11, 11), dtype=np.float64)
        ulp = np.zeros((11, 11), dtype=np.float64)
        idx = 0
        for r in range(11):
            for col in range(r, 11):
                v = vals[idx]
                mat[r, col] = v
                mat[col, r] = v
                u14 = 0.5 * (10.0 ** (math.floor(math.log10(abs(v))) - 13)) if v != 0.0 else 0.0
                ulp[r, col] = u14
                ulp[col, r] = u14
                idx += 1
        rows[label] = (n_obj, n_shells, mat, ulp)
        order.append(label)
    return path, n_bytes, sha, order, rows
# Synthetic mini-catalog check of 66-entry unpacking, signs, and weights
def run_synthetic_verification(d_vec):
    rng = np.random.default_rng(42)
    n_syn = 600
    ra = rng.uniform(0.0, 360.0, size=n_syn)
    dec = np.degrees(np.arcsin(rng.uniform(-0.4, 0.9, size=n_syn)))
    ra_r = np.radians(ra)
    dec_r = np.radians(dec)
    eq_vecs = np.column_stack([np.cos(dec_r) * np.cos(ra_r), np.cos(dec_r) * np.sin(ra_r), np.sin(dec_r)])
    n_vecs = eq_vecs.dot(R_EQ2GAL.T)
    z_base = rng.uniform(0.4, 1.1, size=n_syn)
    w_syn = rng.uniform(0.4, 2.8, size=n_syn)
    shells = np.floor((z_base - 0.4) * 6.0 / 0.7).astype(int)
    zp_pos = (1.0 + z_base) * (1.0 - (V_INJ / C_KM_S) * n_vecs.dot(d_vec)) - 1.0
    zp_neg = (1.0 + z_base) * (1.0 + (V_INJ / C_KM_S) * n_vecs.dot(d_vec)) - 1.0
    m_pos = build_summary_matrix(zp_pos, n_vecs, w_syn, shells)
    m_neg = build_summary_matrix(zp_neg, n_vecs, w_syn, shells)
    tri = [m_pos[r, c] for r in range(11) for c in range(r, 11)]
    assert len(tri) == 66
    m_unpacked = np.zeros((11, 11), dtype=np.float64)
    k = 0
    for r in range(11):
        for c in range(r, 11):
            m_unpacked[r, c] = tri[k]
            m_unpacked[c, r] = tri[k]
            k += 1
    max_unpack_err = float(np.max(np.abs(m_pos - m_unpacked)))
    max_rel_err = 0.0
    for b_test in [np.zeros(3), np.array([0.0012, -0.0008, 0.0015]), (V_INJ / C_KM_S) * d_vec]:
        s_dir = direct_objective(b_test, zp_pos, n_vecs, w_syn, shells)
        cv, _ = coeff_and_jac(b_test, "exact")
        s_mat = float(cv.dot(m_unpacked.dot(cv)))
        rel = abs(s_dir - s_mat) / max(s_dir, 1.0e-30)
        max_rel_err = max(max_rel_err, rel)
    b_p, _, _, _, _, _ = fit_matrix(m_pos, "exact")
    b_m, _, _, _, _, _ = fit_matrix(m_neg, "exact")
    vp = C_KM_S * b_p
    vm = C_KM_S * b_m
    g_syn = float(np.dot(vp - vm, d_vec)) / (2.0 * V_INJ)
    return max_unpack_err, max_rel_err, float(np.dot(vp, d_vec)), float(np.dot(vm, d_vec)), g_syn
# Helper for synthetic binning experiments and counterexamples
def synthetic_catalog_fit(z_cat, n_cat, w_cat, lo, hi, b_bins, mode_name, inj_axis):
    vel_pair = []
    hit_any = False
    cond_max = 0.0
    for sgn in (1.0, -1.0):
        zp = (1.0 + z_cat) * (1.0 - sgn * (V_INJ / C_KM_S) * n_cat.dot(inj_axis)) - 1.0
        key = z_cat if mode_name == "FIX" else zp
        j = np.floor((key - lo) * b_bins / (hi - lo)).astype(int)
        keep = np.ones(len(z_cat), dtype=bool) if mode_name == "ALL" else ((j >= 3) & (j < b_bins - 3))
        mat = build_summary_matrix(zp[keep], n_cat[keep], w_cat[keep], j[keep])
        b_hat, _, _, cond, _, hit = fit_matrix(mat, "exact")
        vel_pair.append(C_KM_S * b_hat)
        hit_any = hit_any or hit
        cond_max = max(cond_max, cond)
    return vel_pair[0], vel_pair[1], hit_any, cond_max
# Main execution entry point
def main():
    d_vec = lb_to_unit(D_L_DEG, D_B_DEG)
    z_hat = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    e_p1 = np.cross(z_hat, d_vec)
    e_p1 /= np.linalg.norm(e_p1)
    e_p2 = np.cross(d_vec, e_p1)
    e_p2 /= np.linalg.norm(e_p2)
    path, n_bytes, sha, order, rows = load_frozen_input()
    print("=== [1] INPUT INTEGRITY & SYNTHETIC MINI-CATALOG VERIFICATION ===")
    print(f"Input file: {path.name} | bytes={n_bytes} (expected {EXPECTED_BYTES}) | sha256={sha}")
    u_err, r_err, vp_proj, vm_proj, g_syn = run_synthetic_verification(d_vec)
    print(f"Synthetic 66-entry unpack max_abs_err={u_err:.3e} | direct_vs_matrix max_rel_err={r_err:.3e}")
    print(f"Synthetic sign/weight check: vP.d={vp_proj:+.4f} km/s, vM.d={vm_proj:+.4f} km/s, g_syn={g_syn:+.8f}")
    print("=== [2] ALL 18 EXACT FITS ON DESI DR1 FROZEN SUMMARY MATRICES ===")
    hdr = f"{'Label':6s} {'N_obj':>8s} {'Bins':>4s} {'vx(km/s)':>10s} {'vy(km/s)':>10s} {'vz(km/s)':>10s} {'|v|':>9s} {'|beta|':>9s} {'S(0)':>12s} {'S_min':>12s} {'|grad|':>9s} {'cond(H)':>8s} {'min_eigM':>10s}"
    print(hdr)
    fits = {}
    for lbl in order:
        n_obj, n_sh, mat, ulp = rows[lbl]
        eigs_m = np.linalg.eigvalsh(mat)
        beta, s_min, gnorm, cond, hess, hit = fit_matrix(mat, "exact")
        vel = C_KM_S * beta
        fits[lbl] = (n_obj, n_sh, mat, ulp, beta, vel, s_min, gnorm, cond, hess, hit)
        print(f"{lbl:6s} {n_obj:8d} {n_sh:4d} {vel[0]:10.4f} {vel[1]:10.4f} {vel[2]:10.4f} {np.linalg.norm(vel):9.4f} {np.linalg.norm(beta):9.6f} {mat[0,0]:12.9f} {s_min:12.9f} {gnorm:9.2e} {cond:8.4f} {eigs_m[0]:10.3e}")
    print("=== [3] NINE ALONG-AXIS RESPONSES, TRANSVERSE LEAKAGE & HYPOTHESIS VERDICT ===")
    all_pass = True
    failed_criteria = []
    for cat, cname in (("L", "LRG"), ("E", "ELG_LOPnotqso"), ("Q", "QSO")):
        for mode in ("FIX", "OBS", "ALL"):
            _, _, mp, up, bp, vp, sp, _, _, hp, _ = fits[f"{cat}P{mode}"]
            _, _, mm, um, bm, vm, sm, _, _, hm, _ = fits[f"{cat}M{mode}"]
            dv = 0.5 * (vp - vm)
            vbg = 0.5 * (vp + vm)
            g_par = float(np.dot(dv, d_vec)) / V_INJ
            g_p1 = float(np.dot(dv, e_p1)) / V_INJ
            g_p2 = float(np.dot(dv, e_p2)) / V_INJ
            g_perp = math.hypot(g_p1, g_p2)
            if mode == "FIX":
                ok = (0.90 <= g_par <= 1.10)
                margin = min(g_par - 0.90, 1.10 - g_par)
            else:
                ok = (abs(g_par) < 0.10)
                margin = 0.10 - abs(g_par)
            if not ok:
                all_pass = False
                failed_criteria.append(f"{cat}-{mode}")
            wp = (C_KM_S / (2.0 * V_INJ)) * np.linalg.solve(hp, d_vec)
            wm = -(C_KM_S / (2.0 * V_INJ)) * np.linalg.solve(hm, d_vec)
            cp, jp = coeff_and_jac(bp, "exact")
            cm, jm = coeff_and_jac(bm, "exact")
            uv_p = 2.0 * jp.dot(wp)
            uv_m = 2.0 * jm.dot(wm)
            dg_bound = 0.0
            for r in range(11):
                for c in range(r, 11):
                    kp = abs(uv_p[r] * cp[c] + (0.0 if r == c else uv_p[c] * cp[r]))
                    km = abs(uv_m[r] * cm[c] + (0.0 if r == c else uv_m[c] * cm[r]))
                    dg_bound += kp * up[r, c] + km * um[r, c]
            status = "PASS" if ok else "FAIL"
            print(f"{cat}-{mode:3s} ({cname:13s}): g_along={g_par:+.8f} [{status}, margin={margin:+.6f}] | g_perp={g_perp:.8f} (p1={g_p1:+.6f}, p2={g_p2:+.6f}) | |v_bg|={np.linalg.norm(vbg):.3f} km/s | 14dig_bound=+-{dg_bound:.2e}")
    verdict = "CONFIRMED (9/9 criteria satisfied)" if all_pass else f"REFUTED (failed: {failed_criteria})"
    print(f"PRE-FROZEN HYPOTHESIS VERDICT: {verdict}")
    print("=== [4] APPROXIMATION SENSITIVITY, BOUNDARY MARGIN & 3D HESSIAN GEOMETRY ===")
    for var in ("gamma1_quad", "gamma_noquad", "linear"):
        max_dv = 0.0
        max_dg = 0.0
        v_var = {}
        for lbl in order:
            b_v, _, _, _, _, _ = fit_matrix(rows[lbl][2], var)
            v_var[lbl] = C_KM_S * b_v
            max_dv = max(max_dv, float(np.linalg.norm(v_var[lbl] - fits[lbl][5])))
        for cat in ("L", "E", "Q"):
            for mode in ("FIX", "OBS", "ALL"):
                g_v = float(np.dot(v_var[f"{cat}P{mode}"] - v_var[f"{cat}M{mode}"], d_vec)) / (2.0 * V_INJ)
                g_0 = float(np.dot(fits[f"{cat}P{mode}"][5] - fits[f"{cat}M{mode}"][5], d_vec)) / (2.0 * V_INJ)
                max_dg = max(max_dg, abs(g_v - g_0))
        print(f"Variant {var:12s} vs exact: max_|dv|={max_dv:.6f} km/s | max_|dg|={max_dg:.3e}")
    idx_f = np.arange(1000, dtype=np.float64) + 0.5
    phi_f = np.arccos(1.0 - 2.0 * idx_f / 1000.0)
    th_f = math.pi * (1.0 + math.sqrt(5.0)) * idx_f
    u_sph = np.column_stack([np.sin(phi_f) * np.cos(th_f), np.sin(phi_f) * np.sin(th_f), np.cos(phi_f)])
    min_ratio = float("inf")
    max_beta_norm = 0.0
    for lbl in order:
        mat = rows[lbl][2]
        b_opt = fits[lbl][4]
        s_opt = fits[lbl][6]
        max_beta_norm = max(max_beta_norm, float(np.linalg.norm(b_opt)))
        s_bd = min(float(coeff_and_jac(BETA_MAX * u, "exact")[0].dot(mat.dot(coeff_and_jac(BETA_MAX * u, "exact")[0]))) for u in u_sph)
        min_ratio = min(min_ratio, s_bd / s_opt)
    print(f"Domain |beta|<=0.01 check: max_|beta_opt|={max_beta_norm:.6f} (margin {BETA_MAX - max_beta_norm:.6f}) | min S(|beta|=0.01)/S_min = {min_ratio:.2f}x")
    for lbl in ("LPFIX", "EPFIX", "QPFIX"):
        hess = fits[lbl][9]
        evals, evecs = np.linalg.eigh(hess)
        v_weak = evecs[:, 0] if evecs[2, 0] >= 0.0 else -evecs[:, 0]
        v_str = evecs[:, 2] if evecs[2, 2] >= 0.0 else -evecs[:, 2]
        lw, bw, raw, decw = vec_to_angles(v_weak)
        ls, bs, ras, decs = vec_to_angles(v_str)
        print(f"{lbl} Hessian axes: weak eig={evals[0]:.1f} at Gal({lw:.1f},{bw:+.1f})/Eq({raw:.1f},{decw:+.1f}), strong eig={evals[2]:.1f} at Gal({ls:.1f},{bs:+.1f})/Eq({ras:.1f},{decs:+.1f})")
    print("=== [5] EDGE-SHELL ISOLATION (M_ALL - M_OBS), COUNTEREXAMPLES & FAILURE SAMPLES ===")
    print(f"Pre-registered DESI DR1 failed criteria count: {len(failed_criteria)} / 9")
    for cat, lo, hi, b_bins in (("L", 0.4, 1.1, 280), ("E", 0.8, 1.6, 240), ("Q", 0.8, 2.1, 390)):
        dz = (hi - lo) / b_bins
        d_lo = (1.0 + lo) * (V_INJ / C_KM_S)
        d_hi = (1.0 + hi) * (V_INJ / C_KM_S)
        np_all, shp_all, mp_all, _ = rows[f"{cat}PALL"]
        np_obs, shp_obs, mp_obs, _ = rows[f"{cat}POBS"]
        nm_all, shm_all, mm_all, _ = rows[f"{cat}MALL"]
        nm_obs, shm_obs, mm_obs, _ = rows[f"{cat}MOBS"]
        mp_edge = mp_all - mp_obs
        mm_edge = mm_all - mm_obs
        bp_e, _, _, cp_e, _, _ = fit_matrix(mp_edge, "exact")
        bm_e, _, _, cm_e, _, _ = fit_matrix(mm_edge, "exact")
        g_edge = float(np.dot(C_KM_S * (bp_e - bm_e), d_vec)) / (2.0 * V_INJ)
        min_eig_e = min(float(np.linalg.eigvalsh(mp_edge)[0]), float(np.linalg.eigvalsh(mm_edge)[0]))
        print(f"{cat}-EDGE_ONLY (M_ALL-M_OBS): dN_P={np_all-np_obs}, dN_M={nm_all-nm_obs}, edge_shells={shp_all-shp_obs}, dz={dz:.5f}, max_shift=[{d_lo:.5f},{d_hi:.5f}], min_eig={min_eig_e:.2e}, g_edge={g_edge:+.6f}")
    rng = np.random.default_rng(20261225)
    u_r = rng.normal(size=(120000, 3))
    u_r /= np.linalg.norm(u_r, axis=1, keepdims=True)
    mask = (np.abs(u_r[:, 2]) > math.sin(math.radians(20.0))) & (u_r[:, 0] > -0.85)
    n_cat = u_r[mask][:50000]
    z_cat = 0.4 + 0.7 * rng.beta(2.2, 2.2, size=50000)
    w_cat = rng.lognormal(0.0, 0.25, size=50000)
    for b_coarse in (280, 20, 8, 1):
        vp_c, vm_c, _, _ = synthetic_catalog_fit(z_cat, n_cat, w_cat, 0.4, 1.1, b_coarse, "ALL", d_vec)
        g_c = float(np.dot(vp_c - vm_c, d_vec)) / (2.0 * V_INJ)
        print(f"Counterexample-A (coarse B={b_coarse:3d} ALL): g_along={g_c:+.6f} (erasure_holds={abs(g_c) < 0.10})")
    c280 = 0.4 + (np.arange(10, 270) + 0.5) * (0.7 / 280.0)
    z_sp280 = rng.choice(c280, size=50000) + rng.normal(0.0, 5.0e-5, size=50000)
    vp_s1, vm_s1, _, _ = synthetic_catalog_fit(z_sp280, n_cat, w_cat, 0.4, 1.1, 280, "OBS", d_vec)
    g_sp280 = float(np.dot(vp_s1 - vm_s1, d_vec)) / (2.0 * V_INJ)
    c70 = 0.4 + (np.arange(5, 65) + 0.5) * (0.7 / 70.0)
    z_sp70 = rng.choice(c70, size=50000) + rng.normal(0.0, 5.0e-5, size=50000)
    vp_s2, vm_s2, _, _ = synthetic_catalog_fit(z_sp70, n_cat, w_cat, 0.4, 1.1, 70, "OBS", d_vec)
    g_sp70 = float(np.dot(vp_s2 - vm_s2, d_vec)) / (2.0 * V_INJ)
    print(f"Counterexample-B (z-comb spikes OBS): B=280 g={g_sp280:+.6f} (sign-reversed aliasing), B=70 g={g_sp70:+.6f} (zero crossing -> full recovery)")
    n_cap = np.tile(d_vec, (400, 1)) + rng.normal(0.0, math.radians(0.20), size=(400, 3))
    n_cap /= np.linalg.norm(n_cap, axis=1, keepdims=True)
    z_cap = rng.uniform(0.4, 1.1, size=400)
    w_cap = np.ones(400, dtype=np.float64)
    vp_f, vm_f, hit_f, cond_f = synthetic_catalog_fit(z_cap, n_cap, w_cap, 0.4, 1.1, 140, "OBS", d_vec)
    print(f"Failure-Sample-C (0.20-deg cap + sparse shells): cond(H)={cond_f:.2e}, hit_beta_0.01_boundary={hit_f}, |vP|={np.linalg.norm(vp_f):.1f} km/s")
    m_single = build_summary_matrix(np.array([1.10255]), np.array([d_vec]), np.array([1.7]), np.array([281]))
    print(f"Failure-Sample-D (1-object edge shell): M00={m_single[0,0]:.1e}, norm(M_2..4)={np.linalg.norm(m_single[2:5,2:5]):.1e}, M11={m_single[1,1]:.6f} (zero linear dipole rank)")
    for m_name in ("FIX", "OBS", "ALL"):
        rmat = np.zeros((3, 3), dtype=np.float64)
        for ax in range(3):
            eax = np.zeros(3, dtype=np.float64)
            eax[ax] = 1.0
            vp_a, vm_a, _, _ = synthetic_catalog_fit(z_cat, n_cat, w_cat, 0.4, 1.1, 280, m_name, eax)
            rmat[:, ax] = (vp_a - vm_a) / (2.0 * V_INJ)
        svals = np.linalg.svd(rmat, compute_uv=False)
        print(f"Synthetic 3x3 R ({m_name:3s}, B=280): diag=({rmat[0,0]:+.5f},{rmat[1,1]:+.5f},{rmat[2,2]:+.5f}), svd=({svals[0]:.5f},{svals[1]:.5f},{svals[2]:.5f})")
if __name__ == "__main__":
    main()
