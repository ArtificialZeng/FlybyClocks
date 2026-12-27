import math
import numpy as np

C_LIGHT = 299792458.0
AU_M = 149597870700.0
ARCSEC_RAD = math.pi / 648000.0
MPC_KM = (AU_M * (648000.0 / math.pi)) * 1000.0
MPC_M = MPC_KM * 1000.0

C_LENS = np.array([0.454, 0.293], dtype=float)
IMG1_SKY = np.array([0.379, 0.969], dtype=float)
IMG2_SKY = np.array([0.170, -0.181], dtype=float)
P1 = IMG1_SKY - C_LENS
P2 = IMG2_SKY - C_LENS

DT_TARGET = 2525886.467
DT_TOL = 0.004
DT_LO = DT_TARGET - DT_TOL
DT_HI = DT_TARGET + DT_TOL
RATIO_LO = 2.41
RATIO_HI = 2.87

GL_X, GL_W = np.polynomial.legendre.leggauss(64)

def chi_comoving(z, om):
    mid = 0.5 * z
    zp = mid * (GL_X + 1.0)
    inv_e = 1.0 / np.sqrt(om * ((1.0 + zp) ** 3) + (1.0 - om))
    return float(mid * np.dot(GL_W, inv_e))

def angular_distances_m(h0, om, zl, zs):
    d_h_m = C_LIGHT / ((h0 * 1000.0) / MPC_M)
    cl = chi_comoving(zl, om)
    cs = chi_comoving(zs, om)
    dl = d_h_m * cl / (1.0 + zl)
    ds = d_h_m * cs / (1.0 + zs)
    dls = d_h_m * (cs - cl) / (1.0 + zs)
    return dl, ds, dls

def time_delay_scale(h0, om, zl, zs):
    cl = chi_comoving(zl, om)
    cs = chi_comoving(zs, om)
    return (MPC_KM / h0) * (cl * cs / (cs - cl)) * (ARCSEC_RAD ** 2)

def bisect_root(fn, lo, hi, n_iter=64):
    flo = fn(lo)
    fhi = fn(hi)
    assert flo * fhi <= 0.0
    a, b = lo, hi
    for _ in range(n_iter):
        m = 0.5 * (a + b)
        fm = fn(m)
        if fm == 0.0:
            return m
        if flo * fm <= 0.0:
            b = m
            fhi = fm
        else:
            a = m
            flo = fm
    return 0.5 * (a + b)

def sie_unit_pot_alpha_hess(theta, q, phi):
    c = math.cos(phi)
    sn = math.sin(phi)
    xp = c * theta[0] + sn * theta[1]
    yp = -sn * theta[0] + c * theta[1]
    r2 = xp * xp + yp * yp
    rell = math.sqrt(q * q * xp * xp + yp * yp)
    if q == 1.0:
        axp = xp / rell
        ayp = yp / rell
    elif 1.0 - q < 1.0e-9:
        s2 = 1.0 - q * q
        u = xp / rell
        v = yp / rell
        axp = u * (1.0 - s2 * u * u / 3.0 + (s2 ** 2) * (u ** 4) / 5.0)
        ayp = v * (1.0 + s2 * v * v / 3.0 + (s2 ** 2) * (v ** 4) / 5.0)
    else:
        s = math.sqrt(1.0 - q * q)
        axp = math.atan(s * xp / rell) / s
        ayp = math.atanh(s * yp / rell) / s
    psi_u = xp * axp + yp * ayp
    ax = c * axp - sn * ayp
    ay = sn * axp + c * ayp
    hxx_p = (yp * yp) / (r2 * rell)
    hyy_p = (xp * xp) / (r2 * rell)
    hxy_p = -(xp * yp) / (r2 * rell)
    hxx = c * c * hxx_p - 2.0 * c * sn * hxy_p + sn * sn * hyy_p
    hyy = sn * sn * hxx_p + 2.0 * c * sn * hxy_p + c * c * hyy_p
    hxy = c * sn * (hxx_p - hyy_p) + (c * c - sn * sn) * hxy_p
    return psi_u, np.array([ax, ay]), np.array([[hxx, hxy], [hxy, hyy]])

def psi_total(theta, b, q, phi, kap, g1, g2):
    psi_u, _, _ = sie_unit_pot_alpha_hess(theta, q, phi)
    x, y = theta[0], theta[1]
    psi_ext = 0.5 * kap * (x * x + y * y) + 0.5 * g1 * (x * x - y * y) + g2 * x * y
    return b * psi_u + psi_ext

def newton_image(guess, beta, b, q, phi, kap, g1, g2):
    th = np.array(guess, dtype=float)
    m_mat = np.array([[kap + g1, g2], [g2, kap - g1]])
    im_mat = np.eye(2) - m_mat
    for _ in range(30):
        if float(np.linalg.norm(th)) < 1.0e-12:
            break
        _, u, h_mat = sie_unit_pot_alpha_hess(th, q, phi)
        f_val = np.dot(im_mat, th) - b * u - beta
        if float(np.linalg.norm(f_val)) < 1.0e-16:
            break
        j_mat = im_mat - b * h_mat
        if abs(float(np.linalg.det(j_mat))) < 1.0e-14:
            break
        th = th - np.linalg.solve(j_mat, f_val)
    return th

def eval_F_batch(pts, beta, b, q, phi, im_mat):
    c = math.cos(phi)
    sn = math.sin(phi)
    xp = c * pts[:, 0] + sn * pts[:, 1]
    yp = -sn * pts[:, 0] + c * pts[:, 1]
    rell = np.sqrt(q * q * xp * xp + yp * yp)
    if 1.0 - q < 1.0e-9:
        axp = xp / rell
        ayp = yp / rell
    else:
        s = math.sqrt(1.0 - q * q)
        axp = np.arctan(s * xp / rell) / s
        ayp = np.arctanh(s * yp / rell) / s
    ux = c * axp - sn * ayp
    uy = sn * axp + c * ayp
    fx = im_mat[0, 0] * pts[:, 0] + im_mat[0, 1] * pts[:, 1] - b * ux - beta[0]
    fy = im_mat[1, 0] * pts[:, 0] + im_mat[1, 1] * pts[:, 1] - b * uy - beta[1]
    return np.column_stack((fx, fy))

def winding_number_circle(rad, beta, b, q, phi, im_mat, n_pts=4096):
    angs = np.linspace(0.0, 2.0 * math.pi, n_pts + 1)
    pts = rad * np.column_stack((np.cos(angs), np.sin(angs)))
    f_vals = eval_F_batch(pts, beta, b, q, phi, im_mat)
    ph = np.arctan2(f_vals[:, 1], f_vals[:, 0])
    dph = np.diff(ph)
    dph = (dph + math.pi) % (2.0 * math.pi) - math.pi
    return int(round(float(np.sum(dph)) / (2.0 * math.pi)))

def certify_all_images_global(beta, b, q, phi, kap, g1, g2):
    m_mat = np.array([[kap + g1, g2], [g2, kap - g1]])
    im_mat = np.eye(2) - m_mat
    gamma = math.hypot(g1, g2)
    norm_im = 1.0 - kap + gamma
    smin_im = 1.0 - kap - gamma

    n_ang = 7200
    angs = np.linspace(0.0, 2.0 * math.pi, n_ang, endpoint=False)
    uc = np.column_stack((np.cos(angs), np.sin(angs)))
    f_tiny = eval_F_batch(1.0e-14 * uc, beta, b, q, phi, im_mat)
    cut_dist = float(np.min(np.linalg.norm(f_tiny, axis=1))) - norm_im * 1.0e-14 - (b / q) * (math.pi / n_ang)
    assert cut_dist > 0.05
    r_inner = 0.5 * cut_dist / norm_im

    if 1.0 - q < 1.0e-9:
        u_max = 1.0
    else:
        s = math.sqrt(1.0 - q * q)
        u_max = math.hypot(math.acos(q) / s, math.atanh(s) / s)
    r_outer = (b * u_max + float(np.linalg.norm(beta)) + 0.05) / smin_im

    r_box = max(1.6, r_outer + 0.1)
    n0 = 64
    xs = np.linspace(-r_box, r_box, n0 + 1)
    h = r_box / n0
    cx, cy = np.meshgrid(0.5 * (xs[:-1] + xs[1:]), 0.5 * (xs[:-1] + xs[1:]))
    boxes = np.column_stack((cx.ravel(), cy.ravel()))
    offs = np.array([[-0.5, -0.5], [-0.5, 0.5], [0.5, -0.5], [0.5, 0.5]])

    for _ in range(16):
        rmax_b = np.hypot(np.abs(boxes[:, 0]) + h, np.abs(boxes[:, 1]) + h)
        boxes = boxes[rmax_b > r_inner]
        dx0 = np.maximum(0.0, np.abs(boxes[:, 0]) - h)
        dy0 = np.maximum(0.0, np.abs(boxes[:, 1]) - h)
        rmin_b = np.maximum(0.5 * r_inner, np.hypot(dx0, dy0))
        fc = eval_F_batch(boxes, beta, b, q, phi, im_mat)
        fnorm = np.linalg.norm(fc, axis=1)
        lip = (norm_im + b / (q * rmin_b)) * (math.sqrt(2.0) * h) + 1.0e-13
        boxes = boxes[fnorm <= lip]
        if len(boxes) == 0 or h < 3.0e-6:
            break
        boxes = (boxes[:, None, :] + (h * offs)[None, :, :]).reshape(-1, 2)
        h *= 0.5

    roots = []
    for bc in boxes:
        rt = newton_image(bc, beta, b, q, phi, kap, g1, g2)
        if float(np.linalg.norm(rt)) > r_inner:
            _, u_rt, _ = sie_unit_pot_alpha_hess(rt, q, phi)
            if float(np.linalg.norm(np.dot(im_mat, rt) - b * u_rt - beta)) < 1.0e-13:
                if not any(float(np.linalg.norm(rt - ex)) < 1.0e-4 for ex in roots):
                    roots.append(rt)

    lip_factor = math.sqrt(1.0 / (q * q) + (1.0 / q + (1.0 - q * q) / (2.0 * (q ** 3))) ** 2)
    deltas = []
    max_kc = 0.0
    for rt in roots:
        _, _, hi = sie_unit_pot_alpha_hess(rt, q, phi)
        ai = im_mat - b * hi
        ai_inv_norm = float(np.linalg.norm(np.linalg.inv(ai), ord=2))
        r0_est = float(np.linalg.norm(rt)) - 1.0e-3
        lip_est = (b / (r0_est * r0_est)) * lip_factor
        d_rt = min(1.0e-3, 0.4 / (ai_inv_norm * lip_est))
        r0 = float(np.linalg.norm(rt)) - d_rt
        lip_a = (b / (r0 * r0)) * lip_factor
        kappa_c = ai_inv_norm * lip_a * d_rt
        assert kappa_c < 1.0
        deltas.append(d_rt)
        if kappa_c > max_kc:
            max_kc = kappa_c

    for i_r in range(len(roots)):
        for j_r in range(i_r + 1, len(roots)):
            assert float(np.linalg.norm(roots[i_r] - roots[j_r])) > deltas[i_r] + deltas[j_r]

    covered = np.zeros(len(boxes), dtype=bool)
    for rt, d_rt in zip(roots, deltas):
        d_box = np.linalg.norm(boxes - rt[None, :], axis=1) + math.sqrt(2.0) * h
        covered = covered | (d_box <= d_rt)
    assert bool(np.all(covered))

    w_in = winding_number_circle(r_inner, beta, b, q, phi, im_mat)
    w_out = winding_number_circle(r_outer, beta, b, q, phi, im_mat)
    idx_sum = 0
    for rt in roots:
        _, _, hi = sie_unit_pot_alpha_hess(rt, q, phi)
        idx_sum += 1 if float(np.linalg.det(im_mat - b * hi)) > 0.0 else -1
    assert idx_sum == w_out - w_in
    return len(roots), r_inner, r_outer, len(boxes), max_kc, w_in, w_out

def verify_witness(label, q, phi, b, kap, g1, g2, beta, om, zl, zs, r_bound=0.100, expect_two_images=True, g1_init=None, g2_init=None):
    ig1 = P1 if g1_init is None else g1_init
    ig2 = P2 if g2_init is None else g2_init
    t1 = newton_image(ig1, beta, b, q, phi, kap, g1, g2)
    t2 = newton_image(ig2, beta, b, q, phi, kap, g1, g2)
    m_mat = np.array([[kap + g1, g2], [g2, kap - g1]])
    im_mat = np.eye(2) - m_mat

    _, u1, h1 = sie_unit_pot_alpha_hess(t1, q, phi)
    _, u2, h2 = sie_unit_pot_alpha_hess(t2, q, phi)
    res1 = float(np.linalg.norm(np.dot(im_mat, t1) - b * u1 - beta))
    res2 = float(np.linalg.norm(np.dot(im_mat, t2) - b * u2 - beta))
    r1 = float(np.linalg.norm(t1 - P1))
    r2 = float(np.linalg.norm(t2 - P2))
    gamma = math.hypot(g1, g2)

    a1 = im_mat - b * h1
    a2 = im_mat - b * h2
    eig1 = np.linalg.eigvalsh(a1)
    eig2 = np.linalg.eigvalsh(a2)
    det1 = float(np.linalg.det(a1))
    tr1 = float(np.trace(a1))
    det2 = float(np.linalg.det(a2))
    tr2 = float(np.trace(a2))
    mu1 = 1.0 / det1
    mu2 = 1.0 / det2
    ratio = abs(mu1 / mu2)

    tau1 = 0.5 * float(np.sum((t1 - beta) ** 2)) - psi_total(t1, b, q, phi, kap, g1, g2)
    tau2 = 0.5 * float(np.sum((t2 - beta) ** 2)) - psi_total(t2, b, q, phi, kap, g1, g2)
    dtau_direct = tau2 - tau1
    dtau_wmk = 0.5 * float(np.dot(t1, np.dot(im_mat, t1)) - np.dot(t2, np.dot(im_mat, t2)))
    dtau_lin = 0.5 * b * float(np.dot(t1 + t2, u1 - u2))

    h0_star = bisect_root(lambda h: time_delay_scale(h, om, zl, zs) * dtau_direct - DT_TARGET, 67.0, 74.0)
    h0_blo = max(67.0, math.floor(h0_star * 1000.0) / 1000.0)
    h0_bhi = min(74.0, math.ceil(h0_star * 1000.0 + 1.0e-9) / 1000.0)
    dl, ds, dls = angular_distances_m(h0_star, om, zl, zs)
    dt_back = ((1.0 + zl) * dl * ds / (C_LIGHT * dls)) * dtau_direct * (ARCSEC_RAD ** 2)

    b_ksb = b / math.sqrt(q)
    b_maj = b / q
    sigma_v_kms = (C_LIGHT / 1000.0) * math.sqrt((b_ksb * ARCSEC_RAD * ds) / (4.0 * math.pi * dls))
    pa_deg = (90.0 - math.degrees(phi)) % 180.0

    assert r1 <= r_bound + 1.0e-12 and r2 <= r_bound + 1.0e-12
    assert 0.40 <= q <= 1.0 and b > 0.0
    assert -0.05 <= kap <= 0.10 and gamma <= 0.03
    assert 67.0 <= h0_star <= 74.0 and 0.27 <= om <= 0.33
    assert 0.635 <= zl <= 0.769 and 1.5 <= zs <= 3.0
    assert res1 < 1.0e-15 and res2 < 1.0e-15
    assert det1 > 0.0 and tr1 > 0.0 and det2 < 0.0
    assert RATIO_LO <= ratio <= RATIO_HI
    assert abs(dt_back - DT_TARGET) < 1.0e-7
    assert abs(dtau_direct - dtau_wmk) < 1.0e-15 and abs(dtau_direct - dtau_lin) < 1.0e-15

    n_imgs, r_in, r_out, n_surv, max_kc, win, wout = certify_all_images_global(beta, b, q, phi, kap, g1, g2)
    if expect_two_images:
        assert n_imgs == 2

    print("=== " + label + " ===")
    print(f"Inputs: q={q:.10f}, phi_rad={phi:.12f} (PA_EofN={pa_deg:.8f} deg), b={b:.12f} arcsec")
    print(f"Scale conversions: theta_E_KSB_lenstronomy={b_ksb:.10f} arcsec, b_major_glafic={b_maj:.10f} arcsec, sigma_v_KSB={sigma_v_kms:.4f} km/s")
    print(f"External fields: kappa={kap:.10f}, gamma1={g1:.12f}, gamma2={g2:.12f}, |gamma|={gamma:.12f}")
    print(f"Source beta (lens-centered arcsec): ({beta[0]:.16f}, {beta[1]:.16f})")
    print(f"Image 1 lens-centered theta1: ({t1[0]:.16f}, {t1[1]:.16f}), sky: ({(t1+C_LENS)[0]:.16f}, {(t1+C_LENS)[1]:.16f}), ||theta1-p1||={r1*1000.0:.8f} mas")
    print(f"Image 2 lens-centered theta2: ({t2[0]:.16f}, {t2[1]:.16f}), sky: ({(t2+C_LENS)[0]:.16f}, {(t2+C_LENS)[1]:.16f}), ||theta2-p2||={r2*1000.0:.8f} mas")
    print(f"Jacobian A1=[[{a1[0,0]:+.10f}, {a1[0,1]:+.10f}], [{a1[1,0]:+.10f}, {a1[1,1]:+.10f}]], eigs=({eig1[0]:.10f}, {eig1[1]:.10f})")
    print(f"Jacobian A2=[[{a2[0,0]:+.10f}, {a2[0,1]:+.10f}], [{a2[1,0]:+.10f}, {a2[1,1]:+.10f}]], eigs=({eig2[0]:.10f}, {eig2[1]:.10f})")
    print(f"detA1={det1:.10f}, trA1={tr1:.10f}, mu1={mu1:+.10f} | detA2={det2:.10f}, trA2={tr2:.10f}, mu2={mu2:+.10f}")
    print(f"Magnification ratio |mu1/mu2|={ratio:.10f} | Lens-eq residuals: res1={res1:.3e}, res2={res2:.3e}")
    print(f"Fermat dtau_direct={dtau_direct:.15f}, dtau_WMK={dtau_wmk:.15f}, diff={abs(dtau_direct-dtau_wmk):.3e}")
    dt_blo = time_delay_scale(h0_blo, om, zl, zs) * dtau_direct
    dt_bhi = time_delay_scale(h0_bhi, om, zl, zs) * dtau_direct
    print(f"Cosmology: Om={om:.4f}, zL={zl:.6f}, zS={zs:.6f}, H0 bracket [{h0_blo:.4f}, {h0_bhi:.4f}] -> dt [{dt_bhi:.6f}, {dt_blo:.6f}] s")
    print(f"Locked H0_star={h0_star:.15f} km/s/Mpc -> back-substituted dt={dt_back:.9f} s (residual={dt_back-DT_TARGET:+.3e} s)")
    h0_7d = round(h0_star, 7)
    dt_7d = time_delay_scale(h0_7d, om, zl, zs) * dtau_direct
    assert abs(dt_7d - DT_TARGET) <= DT_TOL
    print(f"Short 7-decimal H0={h0_7d:.7f} -> dt={dt_7d:.6f} s (offset={dt_7d-DT_TARGET:+.6f} s within +/-0.004 s: True)")
    print(f"Global image-count proof: r_in={r_in:.5f}'', r_out={r_out:.5f}'', quadtree_boxes={n_surv}, max_local_Lip={max_kc:.4f}<1, winding=({win},{wout}) -> N_img={n_imgs}")
    return dtau_direct

def certify_r_lower_bound_taylor(r_test, dtau_thresh):
    r1_max = float(np.linalg.norm(P1)) + r_test
    r2_max = float(np.linalg.norm(P2)) + r_test
    dv_min = 0.098
    h11 = 1.05 * r_test * float(np.linalg.norm(P1)) + 0.015 * (((2.0 * r_test * r1_max) ** 2) / dv_min + 2.0 * r_test * r1_max + 2.0 * (r_test ** 2))
    h22 = 1.05 * r_test * float(np.linalg.norm(P2)) + 0.015 * (((2.0 * r_test * r2_max) ** 2) / dv_min + 2.0 * r_test * r2_max + 2.0 * (r_test ** 2))
    h12 = 0.015 * ((2.0 * r_test * r1_max) * (2.0 * r_test * r2_max) / dv_min)
    m_quad = 0.5 * (h11 + h22 + 2.0 * h12)

    n0 = 128
    h = math.pi / n0
    grid = np.linspace(h, 2.0 * math.pi - h, n0)
    a1g, a2g = np.meshgrid(grid, grid)
    boxes = np.column_stack((a1g.ravel(), a2g.ravel()))
    offs = np.array([[-0.5, -0.5], [-0.5, 0.5], [0.5, -0.5], [0.5, 0.5]])
    g_max_ub = -1.0e9

    for depth in range(18):
        c1, s1 = np.cos(boxes[:, 0]), np.sin(boxes[:, 0])
        c2, s2 = np.cos(boxes[:, 1]), np.sin(boxes[:, 1])
        t1 = P1[None, :] + r_test * np.column_stack((c1, s1))
        t2 = P2[None, :] + r_test * np.column_stack((c2, s2))
        u1p = np.column_stack((-s1, c1))
        u2p = np.column_stack((-s2, c2))
        v1 = np.column_stack((t1[:, 0] ** 2 - t1[:, 1] ** 2, 2.0 * t1[:, 0] * t1[:, 1]))
        v2 = np.column_stack((t2[:, 0] ** 2 - t2[:, 1] ** 2, 2.0 * t2[:, 0] * t2[:, 1]))
        dv = v1 - v2
        dvn = np.linalg.norm(dv, axis=1)
        gc = 0.525 * (np.sum(t1 ** 2, axis=1) - np.sum(t2 ** 2, axis=1)) + 0.015 * dvn
        dv1 = 2.0 * r_test * np.column_stack((t1[:, 0] * u1p[:, 0] + t1[:, 1] * u1p[:, 1], t1[:, 1] * u1p[:, 0] - t1[:, 0] * u1p[:, 1]))
        dv2 = -2.0 * r_test * np.column_stack((t2[:, 0] * u2p[:, 0] + t2[:, 1] * u2p[:, 1], t2[:, 1] * u2p[:, 0] - t2[:, 0] * u2p[:, 1]))
        dg1 = 1.05 * r_test * (P1[0] * u1p[:, 0] + P1[1] * u1p[:, 1]) + 0.015 * np.sum(dv * dv1, axis=1) / dvn
        dg2 = -1.05 * r_test * (P2[0] * u2p[:, 0] + P2[1] * u2p[:, 1]) + 0.015 * np.sum(dv * dv2, axis=1) / dvn
        ub = gc + (np.abs(dg1) + np.abs(dg2)) * h + m_quad * (h ** 2) + 1.0e-15
        keep = ub >= dtau_thresh
        if np.any(~keep):
            pmax = float(np.max(ub[~keep]))
            if pmax > g_max_ub:
                g_max_ub = pmax
        if not np.any(keep):
            return True, g_max_ub, depth
        boxes = boxes[keep]
        boxes = (boxes[:, None, :] + (h * offs)[None, :, :]).reshape(-1, 2)
        h *= 0.5
    return False, float(np.max(ub)), 18

def vec_iv_sq(lo, hi):
    slo = np.where((lo <= 0.0) & (0.0 <= hi), 0.0, np.minimum(lo * lo, hi * hi))
    shi = np.maximum(lo * lo, hi * hi)
    return slo, shi

def vec_iv_mul(alo, ahi, blo, bhi):
    p1 = alo * blo
    p2 = alo * bhi
    p3 = ahi * blo
    p4 = ahi * bhi
    return np.minimum(np.minimum(p1, p2), np.minimum(p3, p4)), np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))

def certify_q1_exclusion_100mas(dtau_thresh):
    h = 0.100 / 8.0
    g1d = np.linspace(-0.100 + h, 0.100 - h, 8)
    g1, g2, g3, g4 = np.meshgrid(P1[0] + g1d, P1[1] + g1d, P2[0] + g1d, P2[1] + g1d, indexing="ij")
    centers = np.column_stack((g1.ravel(), g2.ravel(), g3.ravel(), g4.ravel()))
    signs = np.array(np.meshgrid([-0.5, 0.5], [-0.5, 0.5], [-0.5, 0.5], [-0.5, 0.5])).T.reshape(-1, 4)
    max_certified = 0.0

    for depth in range(6):
        d1x = np.maximum(0.0, np.abs(centers[:, 0] - P1[0]) - h)
        d1y = np.maximum(0.0, np.abs(centers[:, 1] - P1[1]) - h)
        d2x = np.maximum(0.0, np.abs(centers[:, 2] - P2[0]) - h)
        d2y = np.maximum(0.0, np.abs(centers[:, 3] - P2[1]) - h)
        centers = centers[(d1x ** 2 + d1y ** 2 <= 0.01 + 1.0e-14) & (d2x ** 2 + d2y ** 2 <= 0.01 + 1.0e-14)]
        if len(centers) == 0:
            return True, max_certified, depth
        x1l, x1h = centers[:, 0] - h, centers[:, 0] + h
        y1l, y1h = centers[:, 1] - h, centers[:, 1] + h
        x2l, x2h = centers[:, 2] - h, centers[:, 2] + h
        y2l, y2h = centers[:, 3] - h, centers[:, 3] + h
        x1sl, x1sh = vec_iv_sq(x1l, x1h)
        y1sl, y1sh = vec_iv_sq(y1l, y1h)
        x2sl, x2sh = vec_iv_sq(x2l, x2h)
        y2sl, y2sh = vec_iv_sq(y2l, y2h)
        r1sl, r1sh = x1sl + y1sl, x1sh + y1sh
        r2sl, r2sh = x2sl + y2sl, x2sh + y2sh
        r1l, r1h = np.sqrt(r1sl), np.sqrt(r1sh)
        r2l, r2h = np.sqrt(r2sl), np.sqrt(r2sh)

        dr_h = np.maximum(0.0, r1h - r2l)
        dr_l = np.maximum(0.0, r1l - r2h)
        dr2_h = np.maximum(0.0, r1sh - r2sl)

        e1xl, e1xh = vec_iv_mul(x1l, x1h, 1.0 / r1h, 1.0 / r1l)
        e1yl, e1yh = vec_iv_mul(y1l, y1h, 1.0 / r1h, 1.0 / r1l)
        e2xl, e2xh = vec_iv_mul(x2l, x2h, 1.0 / r2h, 1.0 / r2l)
        e2yl, e2yh = vec_iv_mul(y2l, y2h, 1.0 / r2h, 1.0 / r2l)
        _, dexsh = vec_iv_sq(e1xl - e2xh, e1xh - e2xl)
        _, deysh = vec_iv_sq(e1yl - e2yh, e1yh - e2yl)
        du2_h = dexsh + deysh
        du_h = np.sqrt(du2_h)

        _, dxsh = vec_iv_sq(x1l - x2h, x1h - x2l)
        _, dysh = vec_iv_sq(y1l - y2h, y1h - y2l)
        dx_h = np.sqrt(dxsh + dysh)

        tal, tah = vec_iv_mul(x1l, x1h, y2l, y2h)
        tbl, tbh = vec_iv_mul(y1l, y1h, x2l, x2h)
        crl, crh = tal - tbh, tah - tbl
        acrl = np.where((crl <= 0.0) & (0.0 <= crh), 0.0, np.minimum(np.abs(crl), np.abs(crh)))
        cru_l = acrl / (r1h * r2h)

        a_hi = 0.125 * dr2_h * du2_h
        b_hi = 0.25 * dr_h * du_h
        c_lo = dr_l * cru_l / np.maximum(du_h, 1.0e-12)
        d_hi = 0.03 * dx_h

        feas = (0.90 * c_lo <= d_hi + 1.0e-14) & (dr_h > 0.0)
        lam_m = np.where(c_lo > 1.0e-12, np.minimum(1.05, d_hi / np.maximum(c_lo, 1.0e-12)), 1.05)
        rad_h = np.maximum(0.0, d_hi ** 2 - (0.90 * c_lo) ** 2)
        ub = np.where(feas, a_hi * lam_m + b_hi * np.sqrt(rad_h) + 1.0e-14, 0.0)

        surv = ub >= dtau_thresh
        if np.any(~surv):
            pmax = float(np.max(ub[~surv]))
            if pmax > max_certified:
                max_certified = pmax
        centers = centers[surv]
        if len(centers) == 0:
            return True, max_certified, depth
        centers = (centers[:, None, :] + (h * signs)[None, :, :]).reshape(-1, 4)
        h *= 0.5
    return False, max_certified, 6

def main():
    print("GR03 VERIFICATION SUITE - STANDALONE DETERMINISTIC EXECUTION")
    print(f"Baseline p1=({P1[0]:.3f}, {P1[1]:.3f}) arcsec, |p1|={float(np.linalg.norm(P1)):.10f} arcsec")
    print(f"Baseline p2=({P2[0]:.3f}, {P2[1]:.3f}) arcsec, |p2|={float(np.linalg.norm(P2)):.10f} arcsec")

    s_max = time_delay_scale(67.0, 0.27, 0.769, 1.5)
    s_min = time_delay_scale(74.0, 0.33, 0.635, 3.0)
    for h0 in (67.0, 70.5, 74.0):
        for om in (0.27, 0.30, 0.33):
            for zl in (0.635, 0.702, 0.769):
                for zs in (1.5, 2.25, 3.0):
                    sv = time_delay_scale(h0, om, zl, zs)
                    assert s_min - 1.0e-9 <= sv <= s_max + 1.0e-9

    dtau_min_err = DT_LO / s_max
    dtau_max_err = DT_HI / s_min
    print(f"Cosmology scale S_min={s_min:.10f} s/arcsec^2, S_max={s_max:.10f} s/arcsec^2")
    print(f"Allowed geometric dtau interval: [{dtau_min_err:.15f}, {dtau_max_err:.15f}] arcsec^2")

    th_chk = np.array([-0.06, 0.71])
    eps = 1.0e-5
    psi0, u0, _ = sie_unit_pot_alpha_hess(th_chk, 0.76, 0.78)
    gx = (sie_unit_pot_alpha_hess(th_chk + np.array([eps, 0.0]), 0.76, 0.78)[0] - sie_unit_pot_alpha_hess(th_chk - np.array([eps, 0.0]), 0.76, 0.78)[0]) / (2.0 * eps)
    gy = (sie_unit_pot_alpha_hess(th_chk + np.array([0.0, eps]), 0.76, 0.78)[0] - sie_unit_pot_alpha_hess(th_chk - np.array([0.0, eps]), 0.76, 0.78)[0]) / (2.0 * eps)
    eps2 = 1.0e-4
    lap_fd = (sie_unit_pot_alpha_hess(th_chk + np.array([eps2, 0.0]), 0.76, 0.78)[0] + sie_unit_pot_alpha_hess(th_chk - np.array([eps2, 0.0]), 0.76, 0.78)[0] + sie_unit_pot_alpha_hess(th_chk + np.array([0.0, eps2]), 0.76, 0.78)[0] + sie_unit_pot_alpha_hess(th_chk - np.array([0.0, eps2]), 0.76, 0.78)[0] - 4.0 * psi0) / (eps2 ** 2)
    xp_c = math.cos(0.78) * th_chk[0] + math.sin(0.78) * th_chk[1]
    yp_c = -math.sin(0.78) * th_chk[0] + math.cos(0.78) * th_chk[1]
    two_kap_exact = 1.0 / math.sqrt((0.76 ** 2) * (xp_c ** 2) + (yp_c ** 2))
    psi_q1_lim = sie_unit_pot_alpha_hess(th_chk, 1.0, 0.78)[0]
    psi_q1_near = sie_unit_pot_alpha_hess(th_chk, 1.0 - 1.0e-11, 0.78)[0]
    assert abs(gx - u0[0]) < 1.0e-9 and abs(gy - u0[1]) < 1.0e-9
    assert abs(lap_fd - two_kap_exact) < 1.0e-7
    assert abs(psi_q1_lim - psi_q1_near) < 1.0e-11
    print(f"Self-check grad err={max(abs(gx-u0[0]), abs(gy-u0[1])):.3e}, Poisson err={abs(lap_fd-two_kap_exact):.3e}, q->1 limit err={abs(psi_q1_lim-psi_q1_near):.3e}")

    dtau_w1 = verify_witness("PRIMARY WITNESS W1 (DEEP-INTERIOR EXACT-DECIMAL SIE + KAPPA + SHEAR)", 0.76, 0.78, 0.5616, -0.01, 0.0122, 0.0087, np.array([0.0385, 0.1196]), 0.30, 0.735, 1.52)
    zs_star_w1 = bisect_root(lambda z: time_delay_scale(70.0, 0.30, 0.735, z) * dtau_w1 - DT_TARGET, 1.50, 3.00)
    zs_blo = math.floor(zs_star_w1 * 1000.0) / 1000.0
    zs_bhi = math.ceil(zs_star_w1 * 1000.0) / 1000.0
    assert (time_delay_scale(70.0, 0.30, 0.735, zs_blo) * dtau_w1 - DT_TARGET) * (time_delay_scale(70.0, 0.30, 0.735, zs_bhi) * dtau_w1 - DT_TARGET) <= 0.0
    print(f"W1 alternate lock at exact H0=70.0, Om=0.30, zL=0.735: zS bracket [{zs_blo:.4f}, {zs_bhi:.4f}] -> zS_star={zs_star_w1:.15f}")

    verify_witness("SECONDARY WITNESS W2 (PURE SIE: KAPPA=0, GAMMA=0)", 0.8265, 0.9432, 0.5947, 0.0, 0.0, 0.0, np.array([0.028527, 0.118017]), 0.30, 0.740, 1.52)

    r_w3 = 0.0388592950
    a1_w3 = 1.6958665564065332
    a2_w3 = 1.0569103065819538
    t1_w3 = P1 + r_w3 * np.array([math.cos(a1_w3), math.sin(a1_w3)])
    t2_w3 = P2 + r_w3 * np.array([math.cos(a2_w3), math.sin(a2_w3)])
    dv_w3 = np.array([t1_w3[0] ** 2 - t1_w3[1] ** 2 - (t2_w3[0] ** 2 - t2_w3[1] ** 2), 2.0 * t1_w3[0] * t1_w3[1] - 2.0 * t2_w3[0] * t2_w3[1]])
    g_w3 = -0.0299999999 * dv_w3 / float(np.linalg.norm(dv_w3))
    im_w3 = np.eye(2) - np.array([[-0.05 + g_w3[0], g_w3[1]], [g_w3[1], -0.05 - g_w3[0]]])
    lhs_w3 = np.dot(im_w3, t1_w3 - t2_w3)
    q_w3 = 0.7553
    phi_w3 = bisect_root(lambda ph: lhs_w3[0] * (sie_unit_pot_alpha_hess(t1_w3, q_w3, ph)[1][1] - sie_unit_pot_alpha_hess(t2_w3, q_w3, ph)[1][1]) - lhs_w3[1] * (sie_unit_pot_alpha_hess(t1_w3, q_w3, ph)[1][0] - sie_unit_pot_alpha_hess(t2_w3, q_w3, ph)[1][0]), math.radians(35.0), math.radians(50.0))
    u1_w3 = sie_unit_pot_alpha_hess(t1_w3, q_w3, phi_w3)[1]
    u2_w3 = sie_unit_pot_alpha_hess(t2_w3, q_w3, phi_w3)[1]
    du_w3 = u1_w3 - u2_w3
    b_w3 = float(np.dot(lhs_w3, du_w3) / np.dot(du_w3, du_w3))
    beta_w3 = np.dot(im_w3, t1_w3) - b_w3 * u1_w3
    verify_witness("TERTIARY WITNESS W3 (THRESHOLD WITNESS AT r = 38.8592950 mas)", q_w3, phi_w3, b_w3, -0.05, float(g_w3[0]), float(g_w3[1]), beta_w3, 0.27, 0.769, 1.50, g1_init=t1_w3, g2_init=t2_w3)

    q_gr01 = 0.70
    phi_gr01 = bisect_root(lambda ph: lhs_w3[0] * (sie_unit_pot_alpha_hess(t1_w3, q_gr01, ph)[1][1] - sie_unit_pot_alpha_hess(t2_w3, q_gr01, ph)[1][1]) - lhs_w3[1] * (sie_unit_pot_alpha_hess(t1_w3, q_gr01, ph)[1][0] - sie_unit_pot_alpha_hess(t2_w3, q_gr01, ph)[1][0]), math.radians(5.0), math.radians(25.0))
    _, u1_g1, h1_g1 = sie_unit_pot_alpha_hess(t1_w3, q_gr01, phi_gr01)
    _, u2_g1, h2_g1 = sie_unit_pot_alpha_hess(t2_w3, q_gr01, phi_gr01)
    du_g1 = u1_g1 - u2_g1
    b_g1 = float(np.dot(lhs_w3, du_g1) / np.dot(du_g1, du_g1))
    rat_g1 = abs(float(np.linalg.det(im_w3 - b_g1 * h2_g1)) / float(np.linalg.det(im_w3 - b_g1 * h1_g1)))
    print(f"GR01 inverted-branch reproduction at r={r_w3*1000.0:.7f} mas (q=0.70, phi_minus={math.degrees(phi_gr01):.4f} deg): b={b_g1:.6f}, |mu1/mu2|={rat_g1:.5f}")

    ok_q1, max_q1_dtau, dep_q1 = certify_q1_exclusion_100mas(dtau_min_err)
    assert ok_q1 and max_q1_dtau < dtau_min_err
    print(f"q=1 (SIS) 100-mas global exclusion certified={ok_q1} (depth={dep_q1}): sup_dtau_q1 <= {max_q1_dtau:.10f} < {dtau_min_err:.10f}")

    r_q1w = 0.1361967169
    t1_q1 = P1 + r_q1w * np.array([math.cos(0.722227076435), math.sin(0.722227076435)])
    t2_q1 = P2 + r_q1w * np.array([math.cos(6.059416091760), math.sin(6.059416091760)])
    kap_q1, b_q1 = 0.0999999999, 0.5952576935
    u1_q1 = t1_q1 / float(np.linalg.norm(t1_q1))
    u2_q1 = t2_q1 / float(np.linalg.norm(t2_q1))
    dx_q1 = t1_q1 - t2_q1
    dx2_q1 = float(np.dot(dx_q1, dx_q1))
    rhs_q1 = (1.0 - kap_q1) * dx_q1 - b_q1 * (u1_q1 - u2_q1)
    g1_q1 = (rhs_q1[0] * dx_q1[0] - rhs_q1[1] * dx_q1[1]) / dx2_q1
    g2_q1 = (rhs_q1[0] * dx_q1[1] + rhs_q1[1] * dx_q1[0]) / dx2_q1
    beta_q1 = np.dot(np.eye(2) - np.array([[kap_q1 + g1_q1, g2_q1], [g2_q1, kap_q1 - g1_q1]]), t1_q1) - b_q1 * u1_q1
    verify_witness("SIS (EXACT q=1.0 LIMIT) FEASIBLE 2-IMAGE WITNESS AT r = 136.197 mas", 1.0, 0.0, b_q1, kap_q1, float(g1_q1), float(g2_q1), beta_q1, 0.27, 0.769, 1.50, r_bound=0.140, expect_two_images=True, g1_init=t1_q1, g2_init=t2_q1)

    r_lb_cert = 0.0388592935
    ok_rlb, sup_rlb, dep_rlb = certify_r_lower_bound_taylor(r_lb_cert, dtau_min_err)
    assert ok_rlb and sup_rlb < dtau_min_err
    print(f"Minimum radius lower bound certified={ok_rlb} at r_LB={r_lb_cert*1000.0:.7f} mas (depth={dep_rlb}): sup_dtau <= {sup_rlb:.16f} < {dtau_min_err:.16f}")
    print(f"Tight global r_min bracket: [{r_lb_cert*1000.0:.7f}, {r_w3*1000.0:.7f}] mas (width={(r_w3-r_lb_cert)*1.0e9:.2f} nano-arcsec)")

    r1_only = 0.0662550
    t1_ro = P1 + r1_only * np.array([math.cos(1.697384044704), math.sin(1.697384044704)])
    dv_ro = np.array([t1_ro[0] ** 2 - t1_ro[1] ** 2 - (P2[0] ** 2 - P2[1] ** 2), 2.0 * t1_ro[0] * t1_ro[1] - 2.0 * P2[0] * P2[1]])
    g_ro = -0.0299999 * dv_ro / float(np.linalg.norm(dv_ro))
    im_ro = np.eye(2) - np.array([[-0.05 + g_ro[0], g_ro[1]], [g_ro[1], -0.05 - g_ro[0]]])
    u1_ro = sie_unit_pot_alpha_hess(t1_ro, 0.7700, 0.735761829398)[1]
    beta_ro = np.dot(im_ro, t1_ro) - 0.617660809975 * u1_ro
    verify_witness("SENSITIVITY WITNESS: IMAGE-1-ONLY MOVABLE (r2 = 0, r1 = 66.2550 mas)", 0.7700, 0.735761829398, 0.617660809975, -0.05, float(g_ro[0]), float(g_ro[1]), beta_ro, 0.27, 0.769, 1.50, g1_init=t1_ro, g2_init=P2)

    rc_dc = 0.0408970
    dc_v = rc_dc * np.array([math.cos(4.557271739507), math.sin(4.557271739507)])
    t1_dc = P1 - dc_v
    t2_dc = P2 - dc_v
    dv_dc = np.array([t1_dc[0] ** 2 - t1_dc[1] ** 2 - (t2_dc[0] ** 2 - t2_dc[1] ** 2), 2.0 * t1_dc[0] * t1_dc[1] - 2.0 * t2_dc[0] * t2_dc[1]])
    g_dc = -0.0299999 * dv_dc / float(np.linalg.norm(dv_dc))
    im_dc = np.eye(2) - np.array([[-0.05 + g_dc[0], g_dc[1]], [g_dc[1], -0.05 - g_dc[0]]])
    u1_dc, h1_dc = sie_unit_pot_alpha_hess(t1_dc, 0.7520, 0.717480628007)[1:]
    u2_dc, h2_dc = sie_unit_pot_alpha_hess(t2_dc, 0.7520, 0.717480628007)[1:]
    b_dc = 0.582247946521
    res_dc = float(np.linalg.norm((np.dot(im_dc, t1_dc) - b_dc * u1_dc) - (np.dot(im_dc, t2_dc) - b_dc * u2_dc)))
    dtau_dc = 0.5 * float(np.dot(t1_dc, np.dot(im_dc, t1_dc)) - np.dot(t2_dc, np.dot(im_dc, t2_dc)))
    rat_dc = abs(float(np.linalg.det(im_dc - b_dc * h2_dc)) / float(np.linalg.det(im_dc - b_dc * h1_dc)))
    assert res_dc < 1.0e-11 and dtau_dc >= DT_TARGET / s_max and RATIO_LO <= rat_dc <= RATIO_HI
    print(f"Centroid-shift witness (r1=r2=0, ||dc||=40.8970 mas): dtau={dtau_dc:.12f}, |mu1/mu2|={rat_dc:.6f}, shared-beta diff={res_dc:.3e}")

    print("ALL DETERMINISTIC ASSERTIONS PASSED: VERDICT = REFUTED")

if __name__ == "__main__":
    main()
