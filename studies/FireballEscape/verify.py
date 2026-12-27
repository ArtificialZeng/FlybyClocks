import math
import numpy as np

PAD_REL = 1.0e-13

def iv_add(a, b):
    alo, ahi = a if isinstance(a, tuple) else (a, a)
    blo, bhi = b if isinstance(b, tuple) else (b, b)
    lo, hi = alo + blo, ahi + bhi
    pad = PAD_REL * np.maximum(1.0, np.maximum(np.abs(lo), np.abs(hi)))
    return (lo - pad, hi + pad)

def iv_sub(a, b):
    alo, ahi = a if isinstance(a, tuple) else (a, a)
    blo, bhi = b if isinstance(b, tuple) else (b, b)
    lo, hi = alo - bhi, ahi - blo
    pad = PAD_REL * np.maximum(1.0, np.maximum(np.abs(lo), np.abs(hi)))
    return (lo - pad, hi + pad)

def iv_mul(a, b):
    alo, ahi = a if isinstance(a, tuple) else (a, a)
    if not isinstance(b, tuple):
        lo = np.where(b >= 0.0, alo * b, ahi * b)
        hi = np.where(b >= 0.0, ahi * b, alo * b)
    else:
        blo, bhi = b
        p1, p2, p3, p4 = alo * blo, alo * bhi, ahi * blo, ahi * bhi
        lo = np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))
        hi = np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))
    pad = PAD_REL * np.maximum(1.0, np.maximum(np.abs(lo), np.abs(hi)))
    return (lo - pad, hi + pad)

def iv_sq(a):
    alo, ahi = a
    lo = np.where(alo >= 0.0, alo * alo, np.where(ahi <= 0.0, ahi * ahi, 0.0))
    hi = np.maximum(alo * alo, ahi * ahi)
    pad = PAD_REL * np.maximum(1.0, hi)
    return (np.maximum(0.0, lo - pad), hi + pad)

def iv_sqrt(a):
    alo, ahi = a
    lo = np.sqrt(np.maximum(0.0, alo))
    hi = np.sqrt(np.maximum(0.0, ahi))
    pad = PAD_REL * np.maximum(1.0, hi)
    return (np.maximum(0.0, lo - pad), hi + pad)

def iv_div_pos(a, b):
    blo, bhi = b
    return iv_mul(a, (1.0 / bhi, 1.0 / blo))

A_WGS = 6378.137
INV_F = 298.257223563
F_WGS = 1.0 / INV_F
E2_WGS = F_WGS * (2.0 - F_WGS)
OMEGA_E = np.array([0.0, 0.0, 7.2921150e-5])
MU_E = 398600.4418
MU_S = 132712440018.0
R_EARTH_S = np.array([-146717131.36, -26177741.35, -11346517.33])
V_EARTH_S = np.array([5.203, -26.920, -11.668])
SOLAR_POT = MU_S / float(np.linalg.norm(R_EARTH_S))
R_GEO = 42164.0
SATS = [
    np.array([R_GEO * math.cos(math.radians(-75.2)), R_GEO * math.sin(math.radians(-75.2)), 0.0]),
    np.array([R_GEO * math.cos(math.radians(0.0)), R_GEO * math.sin(math.radians(0.0)), 0.0])
]

def geodetic_to_ecef(lat_deg, lon_deg, h_km):
    lat, lon = math.radians(lat_deg), math.radians(lon_deg)
    n_val = A_WGS / math.sqrt(1.0 - E2_WGS * (math.sin(lat) ** 2))
    return np.array([
        (n_val + h_km) * math.cos(lat) * math.cos(lon),
        (n_val + h_km) * math.cos(lat) * math.sin(lon),
        (n_val * (1.0 - E2_WGS) + h_km) * math.sin(lat)
    ])

def ymdhms_to_jd(year, month, day, hour, minute, second):
    if month <= 2:
        year -= 1
        month += 12
    a_c = year // 100
    b_c = 2 - a_c + (a_c // 4)
    jd_day = int(365.25 * (year + 4716)) + int(30.6001 * (month + 1)) + day + b_c - 1524.5
    return jd_day + (hour + minute / 60.0 + second / 3600.0) / 24.0

def rot1(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]])

def rot2(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]])

def rot3(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])

def frozen_gmst_matrix(jd_u):
    du = jd_u - 2451545.0
    tu = du / 36525.0
    g_deg = (280.46061837 + 360.98564736629 * du + 0.000387933 * (tu ** 2) - (tu ** 3) / 38710000.0) % 360.0
    return rot3(-math.radians(g_deg))

def iau2006_itrs_to_gcrs(jd_u, xp_arcsec=0.10, yp_arcsec=0.41, dut1_sec=0.05):
    d_u = jd_u - 2451545.0
    t_tt = (d_u + 69.184 / 86400.0) / 36525.0
    gam = math.radians((-0.052928 + 10.556378 * t_tt + 0.4932044 * (t_tt ** 2) - 0.00031238 * (t_tt ** 3)) / 3600.0)
    phi = math.radians((84381.412819 - 46.811016 * t_tt + 0.0511268 * (t_tt ** 2) + 0.00053289 * (t_tt ** 3)) / 3600.0)
    psi = math.radians((-0.041775 + 5038.481484 * t_tt + 1.5584175 * (t_tt ** 2) - 0.00018522 * (t_tt ** 3)) / 3600.0)
    eps0 = math.radians((84381.406 - 46.836769 * t_tt - 0.0001831 * (t_tt ** 2) + 0.00200340 * (t_tt ** 3)) / 3600.0)
    l_a = math.radians((485868.249036 + 1717915923.2178 * t_tt) / 3600.0)
    lp_a = math.radians((1287104.79305 + 129596581.0481 * t_tt) / 3600.0)
    f_a = math.radians((335779.526232 + 1739527262.8478 * t_tt) / 3600.0)
    d_a = math.radians((1072260.70369 + 1602961601.2090 * t_tt) / 3600.0)
    om_a = math.radians((450160.398036 - 6962890.5431 * t_tt) / 3600.0)
    terms = [
        (0, 0, 0, 0, 1, -172064.161, -174.666, 92052.331, 9.086),
        (0, 0, 2, -2, 2, -13170.906, -1.675, 5730.336, -3.015),
        (0, 0, 2, 0, 2, -2276.413, -0.234, 978.459, -0.485),
        (0, 0, 0, 0, 2, 2074.554, 0.207, -897.492, 0.470),
        (0, 1, 0, 0, 0, 1475.877, -3.633, 73.871, -0.184),
        (1, 0, 0, 0, 0, 711.159, 0.073, -6.750, 0.0),
        (0, 1, 2, -2, 2, -516.821, 1.226, 224.386, -0.677),
        (0, 0, 2, 0, 1, -387.298, -0.367, 200.728, 0.018),
        (1, 0, 2, 0, 2, -301.461, -0.036, 129.025, -0.063),
        (0, -1, 2, -2, 2, 215.829, -0.494, -95.929, 0.299)
    ]
    dpsi_s = 0.0
    deps_s = 0.0
    for nl, nlp, nf, nd, nom, sp, spt, ce, cet in terms:
        arg = nl * l_a + nlp * lp_a + nf * f_a + nd * d_a + nom * om_a
        dpsi_s += (sp + spt * t_tt) * 1.0e-4 * math.sin(arg)
        deps_s += (ce + cet * t_tt) * 1.0e-4 * math.cos(arg)
    dpsi = math.radians(dpsi_s / 3600.0)
    deps = math.radians(deps_s / 3600.0)
    m_npb = np.dot(rot1(-(eps0 + deps)), np.dot(rot3(-(psi + dpsi)), np.dot(rot1(phi), rot3(gam))))
    du = d_u + dut1_sec / 86400.0
    era_rad = 2.0 * math.pi * ((0.7790572732640 + 1.00273781191135448 * du) % 1.0)
    ee_c = 0.00264096 * math.sin(om_a) + 0.00006352 * math.sin(2.0 * om_a)
    gmst_p = 0.014506 + 4612.156534 * t_tt + 1.3915817 * (t_tt ** 2) - 0.00000044 * (t_tt ** 3) - 0.000029956 * (t_tt ** 4)
    gast_rad = era_rad + math.radians((gmst_p + ee_c) / 3600.0) + dpsi * math.cos(eps0)
    xp = math.radians(xp_arcsec / 3600.0)
    yp = math.radians(yp_arcsec / 3600.0)
    sp_tio = math.radians(-0.000047 * t_tt / 3600.0)
    w_pm = np.dot(rot3(-sp_tio), np.dot(rot2(xp), rot1(yp))).T
    return np.dot(m_npb.T, np.dot(rot3(-gast_rad), w_pm))

def heliocentric_state(r_ecef, v_ecef, q_mat):
    v_geo = v_ecef + np.cross(OMEGA_E, r_ecef)
    r_eci = np.dot(q_mat, r_ecef)
    v_eci = np.dot(q_mat, v_geo)
    rn = float(np.linalg.norm(r_eci))
    vn = float(np.linalg.norm(v_eci))
    k_val = rn / MU_E
    two_ee = vn * vn - 2.0 / k_val
    if two_ee <= 0.0:
        return -1.0e9, np.zeros(3)
    vinf = math.sqrt(two_ee)
    r_hat = r_eci / rn
    s_rv = float(np.dot(r_hat, v_eci))
    d_fac = 1.0 / (1.0 + k_val * vinf * (vinf - s_rv))
    v_inf_vec = (1.0 - d_fac) * v_eci + (vinf * d_fac) * r_hat
    v_hel = V_EARTH_S + v_inf_vec
    eps_s = 0.5 * float(np.dot(v_hel, v_hel)) - SOLAR_POT
    return eps_s, v_hel

def los_angles_urad(r_peak, v_nom, v_cand, t_ref, t_cand):
    pairs = [
        (SATS[0], t_ref[0], t_cand[0]),
        (SATS[0], t_ref[1], t_cand[1]),
        (SATS[1], t_ref[2], t_cand[2]),
        (SATS[1], t_ref[3], t_cand[3])
    ]
    out = []
    for sat, tr, tc in pairs:
        d0 = r_peak + tr * v_nom - sat
        d1 = r_peak + tc * v_cand - sat
        u0 = d0 / float(np.linalg.norm(d0))
        u1 = d1 / float(np.linalg.norm(d1))
        out.append(2.0 * math.asin(min(1.0, 0.5 * float(np.linalg.norm(u0 - u1)))) * 1.0e6)
    return np.array(out)

def bisect_root(fn, a, b, iters=70):
    fa = fn(a)
    for _ in range(iters):
        m = 0.5 * (a + b)
        fm = fn(m)
        if (fa <= 0.0 and fm <= 0.0) or (fa >= 0.0 and fm >= 0.0):
            a, fa = m, fm
        else:
            b = m
    return 0.5 * (a + b)

def nelder_mead(fn, x0, step=0.15, max_iter=4000, tol=1.0e-13):
    n = len(x0)
    simp = [x0.copy()]
    for i in range(n):
        pt = x0.copy()
        pt[i] += step
        simp.append(pt)
    vals = [fn(p) for p in simp]
    for _ in range(max_iter):
        order = np.argsort(vals)
        simp = [simp[i] for i in order]
        vals = [vals[i] for i in order]
        if max(abs(vals[-1] - vals[0]), float(np.linalg.norm(simp[-1] - simp[0]))) < tol:
            break
        cent = sum(simp[:-1]) / float(n)
        xr = cent + (cent - simp[-1])
        fr = fn(xr)
        if vals[0] <= fr < vals[-2]:
            simp[-1], vals[-1] = xr, fr
        elif fr < vals[0]:
            xe = cent + 2.0 * (xr - cent)
            fe = fn(xe)
            if fe < fr:
                simp[-1], vals[-1] = xe, fe
            else:
                simp[-1], vals[-1] = xr, fr
        else:
            xc = cent + 0.5 * (simp[-1] - cent)
            fc = fn(xc)
            if fc < vals[-1]:
                simp[-1], vals[-1] = xc, fc
            else:
                for i in range(1, n + 1):
                    simp[i] = simp[0] + 0.5 * (simp[i] - simp[0])
                    vals[i] = fn(simp[i])
    return simp[0]

def solve_minimax_3d(r_peak, v0, q_mat, t_ref, t_cand, margin_eps=0.0):
    u0 = v0 / float(np.linalg.norm(v0))
    s_par = bisect_root(lambda s: heliocentric_state(r_peak, s * u0, q_mat)[0] - margin_eps, 45.0, 75.0)
    best_v = s_par * u0
    for pen_w in [1.0e3, 1.0e6, 1.0e9]:
        def obj(vc):
            vn = float(np.linalg.norm(vc))
            if vn < 30.0 or vn > 85.0 or float(np.dot(r_peak, vc)) >= 0.0:
                return 1.0e12
            ep = heliocentric_state(r_peak, vc, q_mat)[0] - margin_eps
            ang = float(np.max(los_angles_urad(r_peak, v0, vc, t_ref, t_cand)))
            return ang + (0.0 if ep >= 0.0 else pen_w * (-ep) * (-ep) + 1.0e2 * (-ep))
        best_v = nelder_mead(obj, best_v, step=0.05 if pen_w < 1.0e4 else 0.002, max_iter=3500)
    if heliocentric_state(r_peak, best_v, q_mat)[0] < margin_eps:
        s_fix = bisect_root(lambda s: heliocentric_state(r_peak, best_v + s * u0, q_mat)[0] - margin_eps, 0.0, 0.01)
        best_v = best_v + s_fix * u0
    return best_v, float(np.max(los_angles_urad(r_peak, v0, best_v, t_ref, t_cand)))

def vec_affine(const_val, g_vec, lo_arr, hi_arr):
    lo = np.full(lo_arr.shape[0], float(const_val))
    hi = np.full(lo_arr.shape[0], float(const_val))
    for j in range(3):
        gj = float(g_vec[j])
        if gj >= 0.0:
            lo = lo + gj * lo_arr[:, j]
            hi = hi + gj * hi_arr[:, j]
        else:
            lo = lo + gj * hi_arr[:, j]
            hi = hi + gj * lo_arr[:, j]
    pad = PAD_REL * np.maximum(1.0, np.maximum(np.abs(lo), np.abs(hi)))
    return (lo - pad, hi + pad)

def certify_global_bounds(r_ecef, v0, q_mat, tol_urad=0.002):
    t_std = [-0.6, 0.6, -0.6, 0.6]
    vc_ub, _ = solve_minimax_3d(r_ecef, v0, q_mat, t_std, t_std, margin_eps=1.0e-6)
    bases = []
    for sat in SATS:
        for t_val in [-0.6, 0.6]:
            d0 = r_ecef + t_val * v0 - sat
            u0 = d0 / float(np.linalg.norm(d0))
            ref = np.array([1.0, 0.0, 0.0]) if abs(u0[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
            e1 = np.cross(u0, ref)
            e1 = e1 / float(np.linalg.norm(e1))
            e2 = np.cross(u0, e1)
            e2 = e2 / float(np.linalg.norm(e2))
            bases.append((sat, t_val, u0, e1, e2))

    def eval_boxes(lo_b, hi_b):
        n_b = lo_b.shape[0]
        vx = (lo_b[:, 0], hi_b[:, 0])
        vy = (lo_b[:, 1], hi_b[:, 1])
        vz = (lo_b[:, 2], hi_b[:, 2])
        n2 = iv_add(iv_add(iv_sq(vx), iv_sq(vy)), iv_sq(vz))
        rdotv = vec_affine(0.0, r_ecef, lo_b, hi_b)
        ang_lo_m = np.zeros(n_b)
        ang_hi_m = np.zeros(n_b)
        for sat, t_val, u0, e1, e2 in bases:
            c_vec = r_ecef - sat
            z_iv = vec_affine(np.dot(u0, c_vec), t_val * u0, lo_b, hi_b)
            p1_iv = vec_affine(np.dot(e1, c_vec), t_val * e1, lo_b, hi_b)
            p2_iv = vec_affine(np.dot(e2, c_vec), t_val * e2, lo_b, hi_b)
            perp_iv = iv_sqrt(iv_add(iv_sq(p1_iv), iv_sq(p2_iv)))
            vz_ok = z_iv[0] > 0.0
            t_lo = np.where(vz_ok, perp_iv[0] / np.maximum(1.0e-30, z_iv[1]), 0.0)
            t_hi = np.where(vz_ok, perp_iv[1] / np.maximum(1.0e-30, z_iv[0]), 1.0e10)
            ang_lo_m = np.maximum(ang_lo_m, np.where(vz_ok, np.maximum(0.0, np.arctan(t_lo) - 1.0e-15), 0.0))
            ang_hi_m = np.maximum(ang_hi_m, np.where(vz_ok, np.arctan(t_hi) + 1.0e-15, math.pi))
        cor = np.cross(OMEGA_E, r_ecef)
        r_eci = np.dot(q_mat, r_ecef)
        rn = float(np.linalg.norm(r_eci))
        r_hat = r_eci / rn
        k_val = rn / MU_E
        v_eci = [vec_affine(np.dot(q_mat[i], cor), q_mat[i], lo_b, hi_b) for i in range(3)]
        v2_iv = iv_add(iv_add(iv_sq(v_eci[0]), iv_sq(v_eci[1])), iv_sq(v_eci[2]))
        two_ee = iv_sub(v2_iv, 2.0 / k_val)
        vinf_iv = iv_sqrt((np.maximum(0.0, two_ee[0]), np.maximum(0.0, two_ee[1])))
        qt_rh = np.dot(q_mat.T, r_hat)
        s_rv = vec_affine(np.dot(qt_rh, cor), qt_rh, lo_b, hi_b)
        denom = iv_add(1.0, iv_mul(iv_mul(vinf_iv, iv_sub(vinf_iv, s_rv)), k_val))
        dok = denom[0] > 1.0e-6
        d_iv = iv_div_pos((np.ones(n_b), np.ones(n_b)), (np.where(dok, denom[0], 1.0), np.where(dok, denom[1], 2.0)))
        omd = iv_sub(1.0, d_iv)
        vid = iv_mul(vinf_iv, d_iv)
        vh = [iv_add(iv_add(iv_mul(omd, v_eci[i]), iv_mul(vid, r_hat[i])), V_EARTH_S[i]) for i in range(3)]
        vh2 = iv_add(iv_add(iv_sq(vh[0]), iv_sq(vh[1])), iv_sq(vh[2]))
        ep_iv = iv_sub(iv_mul(vh2, 0.5), SOLAR_POT)
        return n2, rdotv, (ang_lo_m, ang_hi_m), two_ee, (np.where(dok, ep_iv[0], -1.0e9), np.where(dok, ep_iv[1], 1.0e9))

    pt = vc_ub.reshape(1, 3)
    n2p, rdvp, angp, teep, epp = eval_boxes(pt, pt)
    assert n2p[0][0] >= 900.0 and n2p[1][0] <= 7225.0 and rdvp[1][0] < 0.0 and teep[0][0] > 0.0 and epp[0][0] > 0.0
    ub_rad = float(angp[1][0])
    b_lo = np.array([[-85.0, -85.0, -85.0]])
    b_hi = np.array([[85.0, 85.0, 85.0]])
    lb_rad = 0.0
    for _ in range(85):
        n2, rdotv, ang_iv, tee, ep_iv = eval_boxes(b_lo, b_hi)
        keep = (n2[1] >= 900.0) & (n2[0] <= 7225.0) & (rdotv[0] < 0.0) & (tee[1] > 0.0) & (ang_iv[0] < ub_rad) & (ep_iv[1] >= 0.0)
        b_lo, b_hi, ak = b_lo[keep], b_hi[keep], ang_iv[0][keep]
        if b_lo.shape[0] == 0:
            lb_rad = ub_rad
            break
        lb_rad = float(np.min(ak))
        if (ub_rad - lb_rad) * 1.0e6 <= tol_urad:
            break
        if b_lo.shape[0] > 12000:
            idx = np.argpartition(ak, 12000)
            w_lo, w_hi = b_lo[idx[12000:]], b_hi[idx[12000:]]
            s_lo, s_hi = b_lo[idx[:12000]], b_hi[idx[:12000]]
        else:
            w_lo, w_hi = np.empty((0, 3)), np.empty((0, 3))
            s_lo, s_hi = b_lo, b_hi
        ax = np.argmax(s_hi - s_lo, axis=1)
        ar = np.arange(s_lo.shape[0])
        mids = 0.5 * (s_lo[ar, ax] + s_hi[ar, ax])
        c1_lo, c1_hi, c2_lo, c2_hi = s_lo.copy(), s_hi.copy(), s_lo.copy(), s_hi.copy()
        c1_hi[ar, ax] = mids
        c2_lo[ar, ax] = mids
        b_lo = np.vstack([w_lo, c1_lo, c2_lo])
        b_hi = np.vstack([w_hi, c1_hi, c2_hi])
    return lb_rad * 1.0e6, ub_rad * 1.0e6, vc_ub, float(epp[0][0])

def main():
    jd_ep = ymdhms_to_jd(2026, 4, 1, 2, 13, 14)
    q_frz = frozen_gmst_matrix(jd_ep)
    q_iau = iau2006_itrs_to_gcrs(jd_ep, 0.10, 0.41, 0.05)
    t_std = [-0.6, 0.6, -0.6, 0.6]

    r_gov = geodetic_to_ecef(-41.9, -54.7, 90.5)
    v_gov = np.array([3.6, -34.6, 59.8])
    ep_g_frz, vh_g_frz = heliocentric_state(r_gov, v_gov, q_frz)
    ep_g_iau, vh_g_iau = heliocentric_state(r_gov, v_gov, q_iau)
    print(f"GOV_BENCHMARK | Frozen_GMST: v_helio={np.linalg.norm(vh_g_frz):.4f} km/s, eps_s={ep_g_frz:+.2f} | IAU2006_GCRS: v_helio={np.linalg.norm(vh_g_iau):.4f} km/s, eps_s={ep_g_iau:+.2f}")

    models = [
        ("Civ1", geodetic_to_ecef(-41.9, -54.7, 99.9), np.array([3.5, -28.3, 49.7])),
        ("Civ2", geodetic_to_ecef(-41.9, -54.7, 96.0), np.array([3.5, -27.7, 49.4]))
    ]
    for fn_name, q_m in [("Frozen_GMST", q_frz), ("IAU2006_GCRS", q_iau)]:
        print(f"FRAME | {fn_name}")
        for m_name, r0, v0 in models:
            ep0, vh0 = heliocentric_state(r0, v0, q_m)
            u0 = v0 / float(np.linalg.norm(v0))
            s_par = bisect_root(lambda s: heliocentric_state(r0, s * u0, q_m)[0], 45.0, 75.0)
            ang_fix = float(np.max(los_angles_urad(r0, v0, s_par * u0, t_std, t_std)))
            lb, ub, v_ub, ep_ub = certify_global_bounds(r0, v0, q_m, tol_urad=0.002)
            print(f"  {m_name} | nom_eps={ep0:+.4f}, nom_vh={np.linalg.norm(vh0):.4f} | fix_v_par={s_par:.4f} km/s, fix_ang={ang_fix:.4f} urad | 3D_GLOBAL_BOUNDS=({lb:.4f}, {ub:.4f}) urad, gap={ub - lb:.4f}")

    r_c1, v_c1 = models[0][1], models[0][2]
    for w_tag, w_vec in [
        ("Witness_A_9.80urad", np.array([3.982400, -28.683800, 50.237850])),
        ("Witness_B_9.995urad", np.array([3.992100, -28.691500, 50.248500]))
    ]:
        ep_w, vh_w = heliocentric_state(r_c1, w_vec, q_frz)
        angs_w = los_angles_urad(r_c1, v_c1, w_vec, t_std, t_std)
        print(f"WITNESS_CHECK | {w_tag} | norm_v={np.linalg.norm(w_vec):.6f}, r_dot_v={np.dot(r_c1, w_vec):.1f}, max_4los={np.max(angs_w):.6f} urad, v_helio={np.linalg.norm(vh_w):.6f}, eps_s={ep_w:+.6f}")

    for s_tag, tr, tc in [
        ("HalfWindow_minus1ms", t_std, [-0.599, 0.599, -0.599, 0.599]),
        ("TotalDur_minus1ms", t_std, [-0.5995, 0.5995, -0.5995, 0.5995]),
        ("ShortWindow_0.6s", [-0.3, 0.3, -0.3, 0.3], [-0.3, 0.3, -0.3, 0.3])
    ]:
        _, a_c1_f = solve_minimax_3d(models[0][1], models[0][2], q_frz, tr, tc)
        _, a_c1_i = solve_minimax_3d(models[0][1], models[0][2], q_iau, tr, tc)
        _, a_c2_f = solve_minimax_3d(models[1][1], models[1][2], q_frz, tr, tc)
        _, a_c2_i = solve_minimax_3d(models[1][1], models[1][2], q_iau, tr, tc)
        print(f"SENSITIVITY | {s_tag} | Frozen_Civ1={a_c1_f:.4f}, Frozen_Civ2={a_c2_f:.4f} | IAU_Civ1={a_c1_i:.4f}, IAU_Civ2={a_c2_i:.4f} urad")

if __name__ == "__main__":
    main()
