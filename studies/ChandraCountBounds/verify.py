import decimal
import fractions
import heapq
import math


def build_xmins_exact(c_obs, theta_frac, c_max):
    p = fractions.Fraction(1, 1) / (fractions.Fraction(1, 1) + theta_frac)
    m, a = p.denominator, p.numerator
    b = m - a
    n0 = 5 + c_obs
    num0 = sum(math.comb(n0, k) * (a ** k) * (b ** (n0 - k)) for k in range(5, n0 + 1))
    t0 = fractions.Fraction(num0, m ** n0)
    n_ref, d_ref = t0.numerator, t0.denominator
    x, cp, num, m_pow, weight = 1, 0, a, m, a * b
    xmins = []
    for target_cp in range(c_max + 1):
        while cp < target_cp:
            num = m * num + (weight * x) // (cp + 1)
            m_pow *= m
            weight = (weight * (x + cp + 1) * b) // (cp + 1)
            cp += 1
        while num * d_ref > n_ref * m_pow:
            num = m * num - weight
            m_pow *= m
            weight = (weight * (x + cp + 1) * a) // (x + 1)
            x += 1
        xmins.append(x)
    return xmins, t0


def t_exact_point(x, c, theta_frac):
    if x == 0:
        return fractions.Fraction(1, 1)
    p = fractions.Fraction(1, 1) / (fractions.Fraction(1, 1) + theta_frac)
    m, a = p.denominator, p.numerator
    b, n = m - a, x + c
    num = sum(math.comb(n, k) * (a ** k) * (b ** (n - k)) for k in range(x, n + 1))
    return fractions.Fraction(num, m ** n)


def t_float_point(x, c, theta):
    if x == 0:
        return 1.0
    n = x + c
    lq = -math.log(1.0 + theta)
    l1q = math.log(theta) + lq
    lg_n = math.lgamma(n + 1)
    tot = 0.0
    for k in range(n, x - 1, -1):
        lp = lg_n - math.lgamma(k + 1) - math.lgamma(n - k + 1) + k * lq + (n - k) * l1q
        if lp > -745.0:
            tot += math.exp(lp)
    return min(1.0, tot)


def pois_pmf_single(k, lam):
    if lam == 0.0:
        return 1.0 if k == 0 else 0.0
    if k == 0:
        return math.exp(-lam)
    lp = -lam + k * math.log(lam) - math.lgamma(k + 1)
    return math.exp(lp) if lp > -745.0 else 0.0


def pois_pmf_and_sf(max_k, lam):
    x_top = max(max_k + 45, int(math.ceil(lam + 16.0 * math.sqrt(max(1.0, lam)) + 100)))
    pmfs = [0.0] * (x_top + 1)
    sf = [0.0] * (max_k + 1)
    sf[0] = 1.0
    if lam == 0.0:
        pmfs[0] = 1.0
        return pmfs, sf
    m0 = max(1, min(x_top, int(lam)))
    p_m0 = pois_pmf_single(m0, lam)
    pmfs[m0] = p_m0
    p = p_m0
    for k in range(m0 + 1, x_top + 1):
        p = p * (lam / k)
        pmfs[k] = p
        if p == 0.0:
            break
    p = p_m0
    for k in range(m0 - 1, -1, -1):
        p = p * ((k + 1) / lam)
        pmfs[k] = p
        if p == 0.0 and k < m0:
            break
    acc = 0.0
    for k in range(x_top, 0, -1):
        acc += pmfs[k]
        if k <= max_k:
            sf[k] = min(1.0, acc)
    return pmfs, sf


def pois_pmf_window(lo, hi, lam):
    res = [0.0] * (hi - lo + 1)
    if lam == 0.0:
        if lo == 0:
            res[0] = 1.0
        return res
    m0 = max(lo, min(hi, int(lam)))
    p_m0 = pois_pmf_single(m0, lam)
    res[m0 - lo] = p_m0
    p = p_m0
    for k in range(m0 + 1, hi + 1):
        p = p * (lam / k)
        res[k - lo] = p
    p = p_m0
    for k in range(m0 - 1, lo - 1, -1):
        p = p * ((k + 1) / lam)
        res[k - lo] = p
    return res


def chernoff_tail(lam, k_cut, upper=True):
    if upper:
        if lam <= 0.0:
            return 0.0
        if k_cut <= lam:
            return 1.0
    else:
        if k_cut <= 0:
            return 0.0
        if lam <= k_cut:
            return 1.0
    ex = k_cut - lam + k_cut * math.log(lam / k_cut)
    return math.exp(ex) if ex > -700.0 else 0.0


def certify_pstar(c_obs, theta_frac, bmax=0.75, s_max=200.0, tol=1e-8):
    theta = float(theta_frac)
    c_max = int(math.ceil(theta * s_max + 16.0 * math.sqrt(max(1.0, theta * s_max)) + 110))
    xmins, t0_frac = build_xmins_exact(c_obs, theta_frac, c_max + 1)
    t0 = float(t0_frac)
    eps_c = chernoff_tail(theta * s_max, c_max + 1, True)
    lam_x_max = s_max + bmax
    x_top_min = int(math.ceil(lam_x_max + 16.0 * math.sqrt(max(1.0, lam_x_max)) + 100))
    eps_x = chernoff_tail(lam_x_max, x_top_min + 1, True)
    eps_fp = 1e-11
    eps_tot = eps_c + eps_x + eps_fp

    def eval_g(s):
        mu_c = theta * s
        sd_c = math.sqrt(mu_c) if mu_c > 0.0 else 0.0
        lo = max(0, int(math.floor(mu_c - 16.0 * sd_c - 40)))
        hi = min(c_max, int(math.ceil(mu_c + 16.0 * sd_c + 80)))
        pcs = pois_pmf_window(lo, hi, mu_c)
        _, sf_x = pois_pmf_and_sf(xmins[hi + 1], s + bmax)
        return sum(pcs[i] * sf_x[xmins[lo + i]] for i in range(hi - lo + 1))

    def interval_ub(s_l, s_r, g_l, g_r):
        mu_l, mu_r = theta * s_l, theta * s_r
        sd_l = math.sqrt(mu_l) if mu_l > 0.0 else 0.0
        sd_r = math.sqrt(mu_r) if mu_r > 0.0 else 0.0
        lo = max(0, int(math.floor(mu_l - 16.0 * sd_l - 40)))
        hi = min(c_max, int(math.ceil(mu_r + 16.0 * sd_r + 80)))
        err_win = 0.0
        if lo > 0 and mu_l > lo:
            err_win += chernoff_tail(mu_l, lo, False)
        if hi < c_max:
            err_win += chernoff_tail(mu_r, hi + 1, True)
        pc_l = pois_pmf_window(lo, hi, mu_l)
        pc_r = pois_pmf_window(lo, hi, mu_r)
        max_xm = xmins[hi + 1]
        lam_l, lam_r = s_l + bmax, s_r + bmax
        pmf_xl, _ = pois_pmf_and_sf(max_xm, lam_l)
        pmf_xr, sf_xr = pois_pmf_and_sf(max_xm, lam_r)

        def max_px(k):
            if k <= lam_l:
                return pmf_xl[k]
            if k >= lam_r:
                return pmf_xr[k]
            return pois_pmf_single(k, float(k))

        tot_ia, a_ub, a_lb, b_ub, b_lb = 0.0, 0.0, 0.0, 0.0, 0.0
        for i in range(hi - lo + 1):
            cp = lo + i
            if cp <= mu_l:
                pc_max = pc_l[i]
            elif cp >= mu_r:
                pc_max = pc_r[i]
            else:
                pc_max = pois_pmf_single(cp, float(cp))
            pc_min = min(pc_l[i], pc_r[i])
            xm0, xm1 = xmins[cp], xmins[cp + 1]
            tot_ia += pc_max * sf_xr[xm0]
            a_ub += pc_max * max_px(xm0 - 1)
            a_lb += pc_min * min(pmf_xl[xm0 - 1], pmf_xr[xm0 - 1])
            if xm1 > xm0:
                b_ub += pc_max * sum(max_px(x) for x in range(xm0, xm1))
                b_lb += pc_min * sum(min(pmf_xl[x], pmf_xr[x]) for x in range(xm0, xm1))
        a_ub += err_win + eps_tot
        b_ub = theta * (b_ub + err_win + eps_tot)
        b_lb = max(0.0, theta * b_lb - theta * eps_fp)
        a_lb = max(0.0, a_lb - eps_fp)
        d_ub = min(1.0, a_ub - b_lb)
        d_lb = max(-theta, a_lb - b_ub)
        ub_ia = tot_ia + err_win + eps_tot
        gl_u, gr_u = g_l + eps_tot, g_r + eps_tot
        if d_ub <= 0.0:
            ub_der = gl_u
        elif d_lb >= 0.0:
            ub_der = gr_u
        else:
            ub_der = ((-d_lb) * gl_u + d_ub * gr_u + d_ub * (-d_lb) * (s_r - s_l)) / (d_ub - d_lb)
        return min(1.0, ub_ia, ub_der)

    pts = [0.0] + [0.05 * i for i in range(1, 101)] + [5.0 + 0.5 * i for i in range(1, 91)]
    pts += [50.0 + 2.5 * i for i in range(1, int((s_max - 50.0) / 2.5) + 1)]
    if pts[-1] < s_max:
        pts.append(s_max)
    g_pts = [eval_g(s) for s in pts]
    g_at_zero = g_pts[0]
    best_s, best_lb = 0.0, -1.0
    for s_val, g_val in zip(pts, g_pts):
        lb_val = max(0.0, g_val - eps_fp)
        if lb_val > best_lb:
            best_lb, best_s = lb_val, s_val
    pq = []
    for i in range(len(pts) - 1):
        ub = interval_ub(pts[i], pts[i + 1], g_pts[i], g_pts[i + 1])
        if ub > best_lb:
            heapq.heappush(pq, (-ub, pts[i], pts[i + 1], g_pts[i], g_pts[i + 1]))
    iters = 0
    while pq and (-pq[0][0] - best_lb > tol) and iters < 2500:
        _, s_l, s_r, g_l, g_r = heapq.heappop(pq)
        s_m = 0.5 * (s_l + s_r)
        g_m = eval_g(s_m)
        lb_m = max(0.0, g_m - eps_fp)
        if lb_m > best_lb:
            best_lb, best_s = lb_m, s_m
        ub1 = interval_ub(s_l, s_m, g_l, g_m)
        ub2 = interval_ub(s_m, s_r, g_m, g_r)
        if ub1 > best_lb:
            heapq.heappush(pq, (-ub1, s_l, s_m, g_l, g_m))
        if ub2 > best_lb:
            heapq.heappush(pq, (-ub2, s_m, s_r, g_m, g_r))
        iters += 1
    sup_finite_ub = max(best_lb, -pq[0][0] if pq else best_lb)
    opt_slack = sup_finite_ub - best_lb
    inf_ub = min(1.0, t0 + bmax / math.sqrt(2.0 * math.pi * math.floor(s_max)))
    for i_ep in range(1, 400):
        ep = 0.0025 * i_ep
        kl = (1.0 + ep) * math.log(1.0 + ep) - ep
        cand = t0 * math.exp(ep * bmax + (1.0 + ep) * (bmax ** 2) / s_max) + math.exp(-(s_max + bmax) * kl)
        if cand < inf_ub:
            inf_ub = cand
    if t0 - eps_fp > best_lb:
        best_lb, best_s = t0 - eps_fp, float("inf")
    return {
        "t0_frac": t0_frac, "t0": t0, "g0": g_at_zero, "s_star": best_s,
        "lb": best_lb, "ub": max(sup_finite_ub, inf_ub), "inf_ub": inf_ub,
        "eps_trunc": eps_c + eps_x, "eps_fp": eps_fp, "opt_slack": opt_slack,
    }


def decimal_verify_witness(c_obs, theta_int, s_str, b_str):
    decimal.getcontext().prec = 55
    s_d, b_d, th_d = decimal.Decimal(s_str), decimal.Decimal(b_str), decimal.Decimal(theta_int)
    xmins, _ = build_xmins_exact(c_obs, fractions.Fraction(theta_int, 1), 80)
    lam_x, lam_c = s_d + b_d, th_d * s_d
    pmf_x, pmf_c = [(-lam_x).exp()], [(-lam_c).exp()]
    for k in range(1, 95):
        pmf_x.append(pmf_x[-1] * lam_x / decimal.Decimal(k))
    for cp in range(1, 81):
        pmf_c.append(pmf_c[-1] * lam_c / decimal.Decimal(cp))
    return sum(pmf_c[cp] * sum(pmf_x[xmins[cp]:]) for cp in range(81))


def certify_conditional(c_obs, theta_frac, k_sel, bmax=0.75, s_max=150.0):
    theta = float(theta_frac)
    c_max = int(math.ceil(theta * s_max + 16.0 * math.sqrt(max(1.0, theta * s_max)) + 90))
    xmins_raw, t0_frac = build_xmins_exact(c_obs, theta_frac, c_max)
    t0 = float(t0_frac)
    if xmins_raw[0] <= k_sel:
        return {"p_s0": 1.0, "s_star": 0.0, "lb": 1.0, "ub": 1.0}
    xmins = [max(xm, k_sel) for xm in xmins_raw]
    eps_c = chernoff_tail(theta * s_max, c_max + 1, True)
    lam_x_max = s_max + bmax
    x_top_min = int(math.ceil(lam_x_max + 16.0 * math.sqrt(max(1.0, lam_x_max)) + 100))
    eps_x = chernoff_tail(lam_x_max, x_top_min + 1, True)
    eps_fp = 1e-11
    eps_num = eps_c + eps_x + eps_fp

    def eval_nd(s):
        mu_c = theta * s
        sd_c = math.sqrt(mu_c) if mu_c > 0.0 else 0.0
        lo = max(0, int(math.floor(mu_c - 16.0 * sd_c - 35)))
        hi = min(c_max, int(math.ceil(mu_c + 16.0 * sd_c + 70)))
        pcs = pois_pmf_window(lo, hi, mu_c)
        _, sf_x = pois_pmf_and_sf(max(k_sel, max(xmins[lo:hi + 1])), s + bmax)
        return sum(pcs[i] * sf_x[xmins[lo + i]] for i in range(hi - lo + 1)), sf_x[k_sel]

    def interval_ub_cond(s_l, s_r):
        mu_l, mu_r = theta * s_l, theta * s_r
        sd_l = math.sqrt(mu_l) if mu_l > 0.0 else 0.0
        sd_r = math.sqrt(mu_r) if mu_r > 0.0 else 0.0
        lo = max(0, int(math.floor(mu_l - 16.0 * sd_l - 35)))
        hi = min(c_max, int(math.ceil(mu_r + 16.0 * sd_r + 70)))
        err_win = 0.0
        if lo > 0 and mu_l > lo:
            err_win += chernoff_tail(mu_l, lo, False)
        if hi < c_max:
            err_win += chernoff_tail(mu_r, hi + 1, True)
        pc_l, pc_r = pois_pmf_window(lo, hi, mu_l), pois_pmf_window(lo, hi, mu_r)
        _, sf_xr = pois_pmf_and_sf(max(k_sel, max(xmins[lo:hi + 1])), s_r + bmax)
        _, sf_xl = pois_pmf_and_sf(k_sel, s_l + bmax)
        tot = 0.0
        for i in range(hi - lo + 1):
            cp = lo + i
            pc_max = pc_l[i] if cp <= mu_l else (pc_r[i] if cp >= mu_r else pois_pmf_single(cp, float(cp)))
            tot += pc_max * sf_xr[xmins[cp]]
        return min(1.0, (tot + err_win + eps_num) / max(1e-300, sf_xl[k_sel] - eps_x - eps_fp))

    pts = [0.0] + [0.01 * i for i in range(1, 201)] + [2.0 + 0.2 * i for i in range(1, 91)]
    pts += [20.0 + 2.0 * i for i in range(1, int((s_max - 20.0) / 2.0) + 1)]
    if pts[-1] < s_max:
        pts.append(s_max)
    num0, den0 = eval_nd(0.0)
    p_s0 = num0 / den0 if den0 > 0.0 else 0.0
    best_s, best_lb = 0.0, -1.0
    for s_val in pts:
        nv, dv = eval_nd(s_val)
        if dv > 0.0:
            lb_v = max(0.0, (nv - eps_fp) / (dv + eps_x + eps_fp))
            if lb_v > best_lb:
                best_lb, best_s = lb_v, s_val
    pq = []
    for i in range(len(pts) - 1):
        ub = interval_ub_cond(pts[i], pts[i + 1])
        if ub > best_lb:
            heapq.heappush(pq, (-ub, pts[i], pts[i + 1]))
    iters = 0
    while pq and (-pq[0][0] - best_lb > 1e-6) and iters < 3000:
        _, s_l, s_r = heapq.heappop(pq)
        s_m = 0.5 * (s_l + s_r)
        nv, dv = eval_nd(s_m)
        if dv > 0.0:
            lb_m = max(0.0, (nv - eps_fp) / (dv + eps_x + eps_fp))
            if lb_m > best_lb:
                best_lb, best_s = lb_m, s_m
        ub1, ub2 = interval_ub_cond(s_l, s_m), interval_ub_cond(s_m, s_r)
        if ub1 > best_lb:
            heapq.heappush(pq, (-ub1, s_l, s_m))
        if ub2 > best_lb:
            heapq.heappush(pq, (-ub2, s_m, s_r))
        iters += 1
    sup_fin_ub = max(best_lb, -pq[0][0] if pq else best_lb)
    _, sf_sm = pois_pmf_and_sf(k_sel, s_max + bmax)
    den_sm = max(1e-300, sf_sm[k_sel] - eps_x - eps_fp)
    inf_ub = min(1.0, (t0 + bmax / math.sqrt(2.0 * math.pi * math.floor(s_max))) / den_sm)
    return {"p_s0": p_s0, "s_star": best_s, "lb": max(best_lb, t0 - eps_fp), "ub": max(sup_fin_ub, inf_ub)}


def bisect_root(func, lo, hi, tol=1e-12):
    f_lo = func(lo)
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if hi - lo < tol:
            return mid
        f_mid = func(mid)
        if (f_lo <= 0.0 and f_mid <= 0.0) or (f_lo >= 0.0 and f_mid >= 0.0):
            lo, f_lo = mid, f_mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def pstar_float_theta(c_obs, theta, xmins, bmax=0.75, s_max=90.0):
    c_max = len(xmins) - 1
    t0 = t_float_point(5, c_obs, theta)

    def eval_g(s):
        if s <= 0.0:
            _, sf0 = pois_pmf_and_sf(xmins[0], bmax)
            return sf0[xmins[0]]
        mu_c = theta * s
        sd_c = math.sqrt(mu_c)
        lo = max(0, int(math.floor(mu_c - 12.0 * sd_c - 20)))
        hi = min(c_max, int(math.ceil(mu_c + 12.0 * sd_c + 35)))
        pcs = pois_pmf_window(lo, hi, mu_c)
        _, sf_x = pois_pmf_and_sf(max(xmins[lo:hi + 1]), s + bmax)
        return sum(pcs[i] * sf_x[xmins[lo + i]] for i in range(hi - lo + 1))

    grid = [0.0] + [0.1 * i for i in range(1, 51)] + [5.0 + 0.5 * i for i in range(1, 51)]
    grid += [30.0 + 2.0 * i for i in range(1, int((s_max - 30.0) / 2.0) + 1)]
    vals = [eval_g(s) for s in grid]
    best_p = max(vals[0], t0)
    best_s = 0.0 if vals[0] >= t0 else float("inf")
    cands = [vals.index(max(vals))]
    for i in range(1, len(vals) - 1):
        if vals[i] >= vals[i - 1] and vals[i] >= vals[i + 1] and vals[i] > best_p - 2e-3:
            cands.append(i)
    phi_gr = 0.5 * (math.sqrt(5.0) - 1.0)
    for idx in set(cands):
        a, b = grid[max(0, idx - 1)], grid[min(len(grid) - 1, idx + 1)]
        x1, x2 = b - phi_gr * (b - a), a + phi_gr * (b - a)
        f1, f2 = eval_g(x1), eval_g(x2)
        for _ in range(42):
            if f1 < f2:
                a, x1, f1 = x1, x2, f2
                x2 = a + phi_gr * (b - a)
                f2 = eval_g(x2)
            else:
                b, x2, f2 = x2, x1, f1
                x1 = b - phi_gr * (b - a)
                f1 = eval_g(x1)
        s_mid = 0.5 * (a + b)
        g_mid = eval_g(s_mid)
        if g_mid > best_p:
            best_p, best_s = g_mid, s_mid
    return best_p, best_s


def build_xmins_float_mid(c_obs, theta_mid, c_max):
    t_mid = t_float_point(5, c_obs, theta_mid)
    xmins, xm = [], 0
    for cp in range(c_max + 1):
        while t_float_point(xm, cp, theta_mid) > t_mid:
            xm += 1
        xmins.append(xm)
    return xmins


def ang_sep_arcsec(ra1_deg, dec1_deg, ra2_deg, dec2_deg):
    r1, d1 = math.radians(ra1_deg), math.radians(dec1_deg)
    r2, d2 = math.radians(ra2_deg), math.radians(dec2_deg)
    dra = r2 - r1
    num = math.hypot(
        math.cos(d2) * math.sin(dra),
        math.cos(d1) * math.sin(d2) - math.sin(d1) * math.cos(d2) * math.cos(dra)
    )
    den = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(dra)
    return math.degrees(math.atan2(num, den)) * 3600.0


def xrt_eef_25arcsec(r_norm_pix=100.0):
    r_pix, w_g, sig, rc, beta = 25.0 / 2.357, 0.075, 3.15, 1.58, 1.305

    def integ(rad):
        g_i = 2.0 * math.pi * w_g * (sig ** 2)
        if not math.isinf(rad):
            g_i *= (1.0 - math.exp(-(rad ** 2) / (2.0 * (sig ** 2))))
        k_i = math.pi * (1.0 - w_g) * (rc ** 2) / (beta - 1.0)
        if not math.isinf(rad):
            k_i *= (1.0 - ((1.0 + (rad / rc) ** 2) ** (1.0 - beta)))
        return g_i + k_i

    return integ(r_pix) / integ(r_norm_pix)


def main():
    print("=== GR02 / 01 PRE-UNBLINDING EXACT VERIFICATION SUITE ===")
    ra_vlt, dec_vlt = 330.210578, -9.162950
    print("\n--- 1. ASTROMETRY & PSF APERTURE CHECK ---")
    print(f"VLT_z_SW_to_UVOT_White_arcsec   : {ang_sep_arcsec(ra_vlt, dec_vlt, 330.210578, -9.162929):.4f}")
    print(f"VLT_z_SW_to_Chandra_Sched_arcsec: {ang_sep_arcsec(ra_vlt, dec_vlt, 330.2106, -9.1629):.4f}")
    print(f"VLT_z_SW_to_GCN42733_Src4_arcsec: {ang_sep_arcsec(ra_vlt, dec_vlt, 330.2127, -9.1608):.4f}")
    print(f"Swift_XRT_PC_EEF_25arcsec_100px : {xrt_eef_25arcsec(100.0):.6f}")
    print(f"Swift_XRT_PC_EEF_25arcsec_inf   : {xrt_eef_25arcsec(math.inf):.6f}")

    theta_main = fractions.Fraction(5, 1)
    print("\n--- 2. UNIFIED PRE-SPECIFIED 2D TAIL ORDER (c'<=4, T<=T(5,1)) ---")
    t_5_1 = t_exact_point(5, 1, theta_main)
    chain = []
    for cp in range(5):
        for x in range(5, 13):
            tv = t_exact_point(x, cp, theta_main)
            if tv <= t_5_1:
                chain.append((tv, x, cp))
    chain.sort(key=lambda item: (item[0], item[2], item[1]))
    for rk, (tv, xv, cpv) in enumerate(chain, 1):
        print(f"rank={rk:2d} event=({xv:2d},{cpv}) T_exact={tv.numerator}/{tv.denominator} T_dec={float(tv):.10e}")

    print("\n--- 3. EXACT RATIONAL TIES AND NEAR-TIES (<3%, c'<=40) ---")
    for c_obs in range(11):
        t0 = t_exact_point(5, c_obs, theta_main)
        ties, nears = [], []
        xmins_40, _ = build_xmins_exact(c_obs, theta_main, 40)
        for cp in range(41):
            xm = xmins_40[cp]
            for xc in (xm - 1, xm, xm + 1):
                if xc >= 0 and not (xc == 5 and cp == c_obs):
                    tc = t_exact_point(xc, cp, theta_main)
                    if tc == t0:
                        ties.append(f"({xc},{cp})")
                    else:
                        rel = float(abs(tc - t0) / t0)
                        if rel < 0.03:
                            nears.append(f"({xc},{cp})({'<=' if tc <= t0 else '>'},{rel * 100:.2f}%)")
        print(
            f"c={c_obs:2d} T={t0.numerator}/{t0.denominator} "
            f"ties={','.join(ties) if ties else 'NONE'} near={','.join(nears) if nears else 'NONE'}"
        )

    print("\n--- 4. MAIN HYPOTHESIS CERTIFICATION (R0=10, f0=0.5, b<=0.75) ---")
    main_res = {}
    for c_obs in range(11):
        res = certify_pstar(c_obs, theta_main, bmax=0.75, s_max=250.0, tol=1e-8)
        main_res[c_obs] = res
        verd = "EXCLUDE" if res["ub"] <= 0.01 else ("NOT_EXCL" if res["lb"] > 0.01 else "UNRESOLVED")
        s_txt = "inf" if math.isinf(res["s_star"]) else f"{res['s_star']:.6f}"
        print(
            f"c={c_obs:2d} | T={res['t0']:.8f} | p(s=0)={res['g0']:.8f} | s*={s_txt:>8s} | "
            f"p_LB={res['lb']:.9f} | p_UB={res['ub']:.9f} | inf_UB={res['inf_ub']:.8f} | "
            f"trunc={res['eps_trunc']:.1e} | opt_gap={res['opt_slack']:.2e} | {verd}"
        )

    d_c0 = decimal_verify_witness(0, 5, f"{main_res[0]['s_star']:.8f}", "0.75")
    d_c1 = decimal_verify_witness(1, 5, f"{main_res[1]['s_star']:.8f}", "0.75")
    print(f"50-digit_Decimal_check_c0_at_witness: {str(d_c0)[:18]}")
    print(f"50-digit_Decimal_check_c1_at_witness: {str(d_c1)[:18]}")
    print(f"MAIN_CLAIM_c0_and_c1_both_le_0.01   : {(main_res[0]['ub'] <= 0.01) and (main_res[1]['ub'] <= 0.01)}")

    print("\n--- 5. MULTI-R0 FORECAST TABLE (f0=0.5, b<=0.75, [LB,UB](E/N)) ---")
    r0_list = [3, 5, 10, 20, 30]
    r0_tab = {r0: {} for r0 in r0_list}
    for r0 in r0_list:
        th_r = fractions.Fraction(r0, 2)
        sm_r = 300.0 if r0 <= 5 else 160.0
        for c_obs in range(11):
            r0_tab[r0][c_obs] = main_res[c_obs] if r0 == 10 else certify_pstar(c_obs, th_r, 0.75, sm_r, 1e-7)
    print("c  | " + " | ".join(f"R0={r0:2d}             " for r0 in r0_list))
    for c_obs in range(11):
        row = [f"{r0_tab[r0][c_obs]['lb']:.6f},{r0_tab[r0][c_obs]['ub']:.6f}({'E' if r0_tab[r0][c_obs]['ub'] <= 0.01 else 'N'})" for r0 in r0_list]
        print(f"{c_obs:2d} | " + " | ".join(row))

    print("\n--- 6. BACKGROUND UPPER-BOUND SENSITIVITY (R0=10, f0=0.5) ---")
    b_list = [0.50, 0.75, 1.00]
    b_tab = {bv: {} for bv in b_list}
    for bv in b_list:
        for c_obs in range(11):
            b_tab[bv][c_obs] = main_res[c_obs] if bv == 0.75 else certify_pstar(c_obs, theta_main, bv, 200.0, 1e-7)
    for c_obs in range(11):
        pts_b = [f"b<={bv:.2f}:[{b_tab[bv][c_obs]['lb']:.7f},{b_tab[bv][c_obs]['ub']:.7f}]({'E' if b_tab[bv][c_obs]['ub'] <= 0.01 else 'N'})" for bv in b_list]
        print(f"c={c_obs:2d} | " + " | ".join(pts_b))

    print("\n--- 7. SAWTOOTH MONOTONICITY & MIN EXCLUDABLE THETA=R0*f0 ---")
    th_jmp = bisect_root(lambda th: t_float_point(16, 9, th) - t_float_point(5, 0, th), 1.60, 1.62)
    th_c0_1 = bisect_root(lambda th: pstar_float_theta(0, th, build_xmins_float_mid(0, 1.5655, 260))[0] - 0.01, 1.5654, 1.5658)
    p_bef, s_bef = pstar_float_theta(0, th_jmp, build_xmins_float_mid(0, th_jmp - 1e-5, 260))
    p_aft, s_aft = pstar_float_theta(0, th_jmp, build_xmins_float_mid(0, th_jmp + 1e-5, 260))
    th_c0_2 = bisect_root(lambda th: pstar_float_theta(0, th, build_xmins_float_mid(0, 1.6237, 260))[0] - 0.01, 1.6235, 1.6239)
    th_c1_p = bisect_root(lambda th: pstar_float_theta(1, th, build_xmins_float_mid(1, 3.4920, 420))[0] - 0.01, 3.4903, 3.4930)
    p_4le, _ = pstar_float_theta(1, 4.0, build_xmins_float_mid(1, 3.999, 450))
    p_4gt, _ = pstar_float_theta(1, 4.0, build_xmins_float_mid(1, 4.001, 450))
    th_c2_p = bisect_root(lambda th: pstar_float_theta(2, th, build_xmins_float_mid(2, 4.3280, 500))[0] - 0.01, 4.3265, 4.3296)
    print(f"c=0_first_0.01_crossing_theta       : {th_c0_1:.8f}")
    print(f"c=0_enter_(16,9)_jump_theta         : {th_jmp:.8f} (p_before={p_bef:.7f}@s={s_bef:.2f} -> p_after={p_aft:.7f}@s={s_aft:.2f})")
    print(f"c=0_permanent_0.01_threshold_theta  : {th_c0_2:.8f}")
    print(f"c=0_excludable_theta_set            : [{th_c0_1:.6f}, {th_jmp:.6f}) U [{th_c0_2:.6f}, inf)")
    print(f"c=1_and_joint(c<=1)_min_theta       : {th_c1_p:.8f}")
    print(f"c=1_exit_(4,0)_downward_jump_at_4   : p(4)={p_4le:.7f} -> p(4+)={p_4gt:.7f}")
    print(f"c=2_permanent_0.01_threshold_theta  : {th_c2_p:.8f}")

    print("\n--- 8. SELECTION COUNTEREXAMPLES (CONDITIONAL ON X>=4, X>=5) ---")
    for k_sel in (4, 5):
        print(f"Selection_rule: X >= {k_sel} (R0=10, f0=0.5, b<=0.75)")
        for c_obs in range(11):
            cr = certify_conditional(c_obs, theta_main, k_sel, bmax=0.75)
            print(
                f"  c={c_obs:2d} | lim_s->0(b=0.75)={cr['p_s0']:.7f} | "
                f"s*={cr['s_star']:.5f} | cond_p_LB={cr['lb']:.7f} | cond_p_UB={cr['ub']:.7f}"
            )
    for b_test in (0.50, 0.75, 1.00):
        _, sf_b = pois_pmf_and_sf(5, b_test)
        print(
            f"X>=4_s=0_limit_at_b={b_test:.2f}: "
            f"P(X>=5|X>=4)={sf_b[5] / sf_b[4]:.7f}, P(X=5|X>=4)={pois_pmf_single(5, b_test) / sf_b[4]:.7f}"
        )


if __name__ == "__main__":
    main()
