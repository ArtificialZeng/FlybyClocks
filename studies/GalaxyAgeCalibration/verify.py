#!/usr/bin/env python3
# Standalone verification program for Research JA02/01
# Dependencies: Python 3 standard library only (math, sys)
import math
import sys
# Verbatim 21-galaxy input from arXiv:2612.18530v1 Appendix A Table 1 (p. 4)
RAW_LINES = (
    "C-11184 6.68+0.05 -0.08 9 3.5 -0.22+1.23 -0.73 0.27+0.77 -1.01",
    "C-13050 5.62 8 17.8 0.64+0.38 -0.55 0.08+0.96 -2.38",
    "C-14924 8.35 9 13.7 0.75+0.28 -0.91 0.62+0.42 -0.74",
    "C-16624 8.56+0.56 -0.45 6 5.6 -0.01+1.00 -0.83 -0.06+1.06 -2.24",
    "C-28984 7.09 7 5.2 0.49+0.52 -0.61 0.15+0.89 -1.20",
    "C-35300 7.77 7 6.8 0.46+0.55 -0.60 -0.12+1.13 -2.18",
    "C-38094 6.98 9 12.6 0.52+0.51 -0.93 -0.18+1.02 -0.51",
    "C-39575 7.99 7 10.5 0.20+0.80 -1.13 -0.18+1.15 -2.12",
    "J-0165305 7.36+0.12 -0.19 13 48.6 -0.12+1.08 -0.84 -0.07+1.11 -2.23",
    "J-0204022 6.99+0.44 -0.15 20 35.8 -0.08+1.06 -0.82 -0.72+1.67 -1.59",
    "J-0210600 6.31 26 101.9 0.49+0.52 -0.46 0.11+0.93 -2.41",
    "J-0211388 8.38 20 37.4 0.79+0.24 -0.52 0.63+0.41 -2.93",
    "J-0214552 5.67+0.36 -0.08 22 35.6 0.43+0.59 -0.88 -1.60+2.64 -0.70",
    "J-1001830 6.67 13 12.0 -0.14+1.12 -0.81 -0.31+1.29 -1.99",
    "J-1004685 7.42 14 9.4 0.55+0.48 -0.52 -0.35+1.38 -0.73",
    "J-1010260 8.28 13 15.7 0.16+0.85 -3.10 0.37+0.68 -2.67",
    "J-1010816 6.76 16 19.1 0.40+0.61 -0.54 0.40+0.59 -0.64",
    "J-1032447 7.09 15 26.4 0.29+0.61 -0.36 0.12+0.92 -2.42",
    "J-1042550 7.21+0.32 -0.13 10 20.2 -0.18+1.14 -0.50 0.11+0.93 -2.41",
    "J-1043804 5.71+0.36 -0.12 13 53.9 0.56+0.44 -1.04 -0.66+1.43 -1.64",
    "J-1050323 6.90+0.03 -0.05 13 17.5 0.08+0.92 -0.50 0.98+0.06 -0.39",
)
SQRT2 = math.sqrt(2.0)
LOG_2PI = math.log(2.0 * math.pi)
INV_SQRT_2PI = 1.0 / math.sqrt(2.0 * math.pi)
X0_BENCH = math.log10(0.7)
Z975 = 1.959963984540054
def parse_val_plus(tok):
    pos = tok.find("+", 1)
    return float(tok[:pos]), float(tok[pos + 1:])
def parse_table(lines):
    rows = []
    for ln in lines:
        p = ln.split()
        gid = p[0]
        if "+" in p[1]:
            zv, zup = parse_val_plus(p[1])
            zdn = abs(float(p[2]))
            idx = 3
        else:
            zv = float(p[1])
            zup = None
            zdn = None
            idx = 2
        n_phot = int(p[idx])
        chi2_sed = float(p[idx + 1])
        cx, cup = parse_val_plus(p[idx + 2])
        cdn = abs(float(p[idx + 3]))
        lx, lup = parse_val_plus(p[idx + 4])
        ldn = abs(float(p[idx + 5]))
        rows.append((gid, zv, zup, zdn, n_phot, chi2_sed, cx, cup, cdn, lx, lup, ldn))
    return rows
def logsumexp(vals):
    clean = [v for v in vals if v > -math.inf]
    if not clean:
        return -math.inf
    m = max(clean)
    return m + math.log(sum(math.exp(v - m) for v in clean))
def norm_pdf(z):
    if abs(z) > 38.0:
        return 0.0
    return INV_SQRT_2PI * math.exp(-0.5 * z * z)
def log_ndtr(z):
    if z > 8.0:
        return math.log1p(-0.5 * math.erfc(z / SQRT2))
    if z >= -25.0:
        v = 0.5 * math.erfc(-z / SQRT2)
        if v > 0.0:
            return math.log(v)
    mz = -z
    cf = mz
    for k in range(35, 0, -1):
        cf = mz + k / cf
    return -0.5 * z * z - 0.5 * LOG_2PI - math.log(cf)
def log_gauss_interval(z1, z2):
    if z1 >= z2:
        return -math.inf
    if z2 <= 0.0:
        l2 = log_ndtr(z2)
        l1 = log_ndtr(z1)
        return l2 + math.log1p(-math.exp(l1 - l2))
    if z1 >= 0.0:
        l1 = log_ndtr(-z1)
        l2 = log_ndtr(-z2)
        return l1 + math.log1p(-math.exp(l2 - l1))
    p = 1.0 - 0.5 * math.erfc(z2 / SQRT2) - 0.5 * math.erfc(-z1 / SQRT2)
    return math.log(p)
def brent_root(fn, a, b, tol=1e-13, max_iter=150):
    fa = fn(a)
    fb = fn(b)
    if fa == 0.0:
        return a
    if fb == 0.0:
        return b
    c = a
    fc = fa
    d = b - a
    e = d
    for _ in range(max_iter):
        if (fb > 0.0 and fc > 0.0) or (fb < 0.0 and fc < 0.0):
            c = a
            fc = fa
            d = b - a
            e = d
        if abs(fc) < abs(fb):
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        tol1 = 2.0 * 2.220446049250313e-16 * abs(b) + 0.5 * tol
        xm = 0.5 * (c - b)
        if abs(xm) <= tol1 or fb == 0.0:
            return b
        if abs(e) >= tol1 and abs(fa) > abs(fb):
            s = fb / fa
            if a == c:
                p = 2.0 * xm * s
                q = 1.0 - s
            else:
                q = fa / fc
                r = fb / fc
                p = s * (2.0 * xm * q * (q - r) - (b - a) * (r - 1.0))
                q = (q - 1.0) * (r - 1.0) * (s - 1.0)
            if p > 0.0:
                q = -q
            p = abs(p)
            if 2.0 * p < min(3.0 * xm * q - abs(tol1 * q), abs(e * q)):
                e = d
                d = p / q
            else:
                d = xm
                e = d
        else:
            d = xm
            e = d
        a = b
        fa = fb
        if abs(d) > tol1:
            b += d
        else:
            b += tol1 if xm > 0.0 else -tol1
        fb = fn(b)
    return b
def inv_log_survival(log_p):
    return brent_root(lambda z: log_ndtr(-z) - log_p, -10.0, 50.0, 1e-13)
def leggauss_nodes(n=32):
    xs = []
    ws = []
    m = (n + 1) // 2
    for i in range(1, m + 1):
        z = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(30):
            p1 = 1.0
            p2 = 0.0
            for j in range(1, n + 1):
                p3 = p2
                p2 = p1
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j
            pp = n * (z * p1 - p2) / (z * z - 1.0)
            dz = p1 / pp
            z -= dz
            if abs(dz) < 1e-15:
                break
        w = 2.0 / ((1.0 - z * z) * pp * pp)
        xs.append(-z)
        ws.append(w)
        if i != n + 1 - i:
            xs.append(z)
            ws.append(w)
    pairs = sorted(zip(xs, ws), key=lambda t: t[0])
    return [t[0] for t in pairs], [t[1] for t in pairs]
GL32_X, GL32_W = leggauss_nodes(32)
class SplitGaussianProduct:
    def __init__(self, triples, div=2.0, extra_ind=0.0):
        self.n = len(triples)
        self.xi = [t[0] for t in triples]
        self.sup = [math.hypot(t[1] / div, extra_ind) for t in triples]
        self.sdn = [math.hypot(t[2] / div, extra_ind) for t in triples]
        self.knots = sorted(set(self.xi))
        self.bounds = [-math.inf] + self.knots + [math.inf]
        self.m = len(self.bounds) - 1
        self.mu = []
        self.sig = []
        self.dd = []
        self.x_mode = 0.0
        self.chi2_min = math.inf
        for k in range(self.m):
            a = self.bounds[k]
            b = self.bounds[k + 1]
            if math.isinf(a):
                mid = b - 1.0
            elif math.isinf(b):
                mid = a + 1.0
            else:
                mid = 0.5 * (a + b)
            aa = 0.0
            bb = 0.0
            for i in range(self.n):
                s = self.sdn[i] if mid < self.xi[i] else self.sup[i]
                w = 1.0 / (s * s)
                aa += w
                bb += w * self.xi[i]
            mu_k = bb / aa
            sig_k = 1.0 / math.sqrt(aa)
            d_k = 0.0
            for i in range(self.n):
                s = self.sdn[i] if mid < self.xi[i] else self.sup[i]
                d_k += ((self.xi[i] - mu_k) / s) ** 2
            self.mu.append(mu_k)
            self.sig.append(sig_k)
            self.dd.append(d_k)
            if a - 1e-14 <= mu_k <= b + 1e-14:
                self.x_mode = min(max(mu_k, a), b)
                self.chi2_min = d_k
        self.log_pref = []
        self.log_mass = []
        for k in range(self.m):
            lp = -0.5 * (self.dd[k] - self.chi2_min) + 0.5 * LOG_2PI + math.log(self.sig[k])
            z1 = (self.bounds[k] - self.mu[k]) / self.sig[k]
            z2 = (self.bounds[k + 1] - self.mu[k]) / self.sig[k]
            self.log_pref.append(lp)
            self.log_mass.append(lp + log_gauss_interval(z1, z2))
        self.log_z = logsumexp(self.log_mass)
        self.mean_x = 0.0
        for k in range(self.m):
            z1 = (self.bounds[k] - self.mu[k]) / self.sig[k]
            z2 = (self.bounds[k + 1] - self.mu[k]) / self.sig[k]
            p_ab = math.exp(log_gauss_interval(z1, z2))
            p1 = 0.0 if math.isinf(z1) else norm_pdf(z1)
            p2 = 0.0 if math.isinf(z2) else norm_pdf(z2)
            wk = math.exp(self.log_pref[k] - self.log_z)
            self.mean_x += wk * (self.mu[k] * p_ab + self.sig[k] * (p1 - p2))
    def raw_chi2(self, x):
        tot = 0.0
        for i in range(self.n):
            s = self.sdn[i] if x < self.xi[i] else self.sup[i]
            d = (x - self.xi[i]) / s
            tot += d * d
        return tot
    def log_cdf(self, x):
        logs = []
        for k in range(self.m):
            a = self.bounds[k]
            if x <= a:
                break
            ub = min(x, self.bounds[k + 1])
            z1 = (a - self.mu[k]) / self.sig[k]
            z2 = (ub - self.mu[k]) / self.sig[k]
            logs.append(self.log_pref[k] + log_gauss_interval(z1, z2))
        return logsumexp(logs) - self.log_z
    def quantile(self, q):
        lq = math.log(q)
        return brent_root(lambda x: self.log_cdf(x) - lq, -10.0, 10.0, 1e-13)
    # Method A: Exact piecewise Gaussian p(0) + integral of exact closed-form 22-piece dp/dtau
    def dp_dtau_exact(self, x0, x_med, c, tau):
        y0 = x_med + (x0 - x_med) / c
        ttau = tau / c
        tot = 0.0
        for k in range(self.m):
            a = self.bounds[k]
            b = self.bounds[k + 1]
            mu_k = self.mu[k]
            sig_k = self.sig[k]
            v1 = sig_k * sig_k
            v2 = ttau * ttau
            vc = 1.0 / (1.0 / v1 + 1.0 / v2)
            sc = math.sqrt(vc)
            mc = vc * (mu_k / v1 + y0 / v2)
            log_ov = -0.5 * ((mu_k - y0) ** 2) / (v1 + v2) - 0.5 * math.log(2.0 * math.pi * (v1 + v2))
            za = (a - mc) / sc
            zb = (b - mc) / sc
            pa = 0.0 if math.isinf(za) else norm_pdf(za)
            pb = 0.0 if math.isinf(zb) else norm_pdf(zb)
            p_ab = math.exp(log_gauss_interval(za, zb))
            term = sc * (pa - pb) + (mc - y0) * p_ab
            wt = math.exp(self.log_pref[k] - self.log_z + log_ov)
            tot += wt * term / (c * ttau)
        return tot
    def log_tail_analytical_ode(self, x0, x_med, c, tau):
        y0 = x_med + (x0 - x_med) / c
        lp0 = self.log_cdf(y0)
        if tau == 0.0:
            return lp0
        p_acc = math.exp(lp0)
        t_edges = [1e-9, min(1e-6, tau * 0.01)]
        cur = t_edges[-1]
        ratio = (tau / cur) ** (1.0 / 24.0)
        for step in range(24):
            nxt = tau if step == 23 else cur * ratio
            t_edges.append(nxt)
            cur = nxt
        for idx in range(len(t_edges) - 1):
            ta = t_edges[idx]
            tb = t_edges[idx + 1]
            half = 0.5 * (tb - ta)
            mid = 0.5 * (ta + tb)
            seg = 0.0
            for gx, gw in zip(GL32_X, GL32_W):
                seg += gw * self.dp_dtau_exact(x0, x_med, c, mid + half * gx)
            p_acc += half * seg
        return math.log(p_acc)
    # Method B: Independent direct numerical quadrature on raw_chi2(x) aligned to C1 knots
    def log_tail_direct_numeric(self, x0, x_med, c, tau):
        y0 = x_med + (x0 - x_med) / c
        base_pts = [-4.5, -3.5, -2.5, -1.5, 1.5, 2.5, 3.5] + self.knots
        grid = sorted(set(base_pts))
        norm_logs = []
        for idx in range(len(grid) - 1):
            ea = grid[idx]
            eb = grid[idx + 1]
            half = 0.5 * (eb - ea)
            mid = 0.5 * (ea + eb)
            for gx, gw in zip(GL32_X, GL32_W):
                xx = mid + half * gx
                norm_logs.append(-0.5 * (self.raw_chi2(xx) - self.chi2_min) + math.log(gw * half))
        log_z_num = logsumexp(norm_logs)
        if tau == 0.0:
            lo = y0 - 3.5
            sub = sorted(set([lo, y0] + [pt for pt in grid if lo < pt < y0]))
            tail_logs = []
            for idx in range(len(sub) - 1):
                ea = sub[idx]
                eb = sub[idx + 1]
                half = 0.5 * (eb - ea)
                mid = 0.5 * (ea + eb)
                for gx, gw in zip(GL32_X, GL32_W):
                    xx = mid + half * gx
                    tail_logs.append(-0.5 * (self.raw_chi2(xx) - self.chi2_min) + math.log(gw * half))
            return logsumexp(tail_logs) - log_z_num
        ttau = tau / c
        sub = sorted(set(grid + [y0 - 6.0 * ttau, y0, y0 + 6.0 * ttau]))
        tail_logs = []
        for idx in range(len(sub) - 1):
            ea = sub[idx]
            eb = sub[idx + 1]
            half = 0.5 * (eb - ea)
            mid = 0.5 * (ea + eb)
            for gx, gw in zip(GL32_X, GL32_W):
                xx = mid + half * gx
                lp = -0.5 * (self.raw_chi2(xx) - self.chi2_min) + log_ndtr((y0 - xx) / ttau) + math.log(gw * half)
                tail_logs.append(lp)
        return logsumexp(tail_logs) - log_z_num
    def z_score(self, x0, x_med, c, tau):
        return inv_log_survival(self.log_tail_analytical_ode(x0, x_med, c, tau))
    def crit_tau(self, x0, x_med, c, target_z):
        if self.z_score(x0, x_med, c, 0.0) <= target_z:
            return 0.0
        return brent_root(lambda t: self.z_score(x0, x_med, c, t) - target_z, 0.0, 2.5, 1e-12)
    def certify_single_crossing(self, x0, x_med, c):
        y0 = x_med + (x0 - x_med) / c
        uk = [0.0]
        for xv in self.xi:
            if y0 - xv > 0.0:
                uk.append(y0 - xv)
            if xv - y0 > 0.0:
                uk.append(xv - y0)
        uk = sorted(set(uk)) + [math.inf]
        roots = []
        for idx in range(len(uk) - 1):
            ua = uk[idx]
            ub = uk[idx + 1]
            umid = ua + 1.0 if math.isinf(ub) else 0.5 * (ua + ub)
            al = 0.0
            be = 0.0
            ga = 0.0
            for i in range(self.n):
                sm = self.sdn[i] if (y0 - umid) < self.xi[i] else self.sup[i]
                sp = self.sdn[i] if (y0 + umid) < self.xi[i] else self.sup[i]
                wm = 1.0 / (sm * sm)
                wp = 1.0 / (sp * sp)
                d = y0 - self.xi[i]
                al += wm - wp
                be += -2.0 * (wm + wp) * d
                ga += (wm - wp) * d * d
            if abs(al) < 1e-14:
                if abs(be) > 1e-14:
                    r = -ga / be
                    if r > 1e-12 and ua - 1e-12 <= r <= ub + 1e-12:
                        roots.append(r)
            else:
                disc = be * be - 4.0 * al * ga
                if disc >= 0.0:
                    sd = math.sqrt(disc)
                    for sgn in (-1.0, 1.0):
                        r = (-be + sgn * sd) / (2.0 * al)
                        hi = math.inf if math.isinf(ub) else ub + 1e-11
                        if r > 1e-12 and ua - 1e-11 <= r <= hi:
                            roots.append(r)
        uniq = []
        for r in sorted(roots):
            if not uniq or abs(r - uniq[-1]) > 1e-7:
                uniq.append(r)
        return self.mean_x - y0, uniq
def run_verification():
    rows = parse_table(RAW_LINES)
    n_spec = sum(1 for r in rows if r[2] is None)
    n_phot = sum(1 for r in rows if r[2] is not None)
    cig_triples = [(r[6], r[7], r[8]) for r in rows]
    l26_triples = [(r[9], r[10], r[11]) for r in rows]
    print("JA02/01 STANDALONE VERIFICATION REPORT")
    print(f"Targets: {len(rows)} (spec-z: {n_spec}, photo-z: {n_phot}) | Sum(single-fit chi2_SED) = {sum(r[5] for r in rows):.1f}")
    qs_grid = (0.023, 0.159, 0.500, 0.841, 0.977)
    taus_grid = (0.000, 0.025, 0.050, 0.075, 0.100, 0.150)
    for label, trp, dv in (("CIGALE_div2", cig_triples, 2.0), ("CIGALE_div1.96", cig_triples, Z975), ("L26_div2", l26_triples, 2.0)):
        mdl = SplitGaussianProduct(trp, div=dv)
        xq = [mdl.quantile(q) for q in qs_grid]
        xm = xq[2]
        sc = math.sqrt(mdl.chi2_min / (mdl.n - 1))
        xqs = [xm + sc * (v - xm) for v in xq]
        print(f"=== {label}: mode={mdl.x_mode:.6f} ({10.0**mdl.x_mode:.4f} Gyr) chi2_min={mdl.chi2_min:.6f} scale={sc:.6f} ===")
        print("  Uncorr log10 q:", " ".join(f"{v:.6f}" for v in xq))
        print("  Uncorr Gyr   q:", " ".join(f"{10.0**v:.4f}" for v in xq))
        print("  Scaled log10 q:", " ".join(f"{v:.6f}" for v in xqs))
        print("  Scaled Gyr   q:", " ".join(f"{10.0**v:.4f}" for v in xqs))
        for cname, cval in (("Uncorrected(c=1)", 1.0), ("DispersionScaled", sc), ("InflateOnly(max1)", max(1.0, sc))):
            dm, rts = mdl.certify_single_crossing(X0_BENCH, xm, cval)
            t47 = mdl.crit_tau(X0_BENCH, xm, cval, 4.7)
            t30 = mdl.crit_tau(X0_BENCH, xm, cval, 3.0)
            print(f"  -- {cname} c={cval:.6f} | E[X]-y0={dm:+.6f} u_cross={[round(r,4) for r in rts]} | tau4.7={t47:.6f} tau3.0={t30:.6f} --")
            max_rel = 0.0
            for tv in taus_grid:
                lpa = mdl.log_tail_analytical_ode(X0_BENCH, xm, cval, tv)
                lpb = mdl.log_tail_direct_numeric(X0_BENCH, xm, cval, tv)
                pa = math.exp(lpa)
                pb = math.exp(lpb)
                rel = abs(pa - pb) / pa
                if rel > max_rel:
                    max_rel = rel
                zv = inv_log_survival(lpa)
                print(f"     tau={tv:.3f}: p_ana={pa:.6e} p_num={pb:.6e} rel_err={rel:.2e} Z={zv:.6f}")
            print(f"     max_rel_err_across_tau = {max_rel:.2e}")
    cig_main = SplitGaussianProduct(cig_triples, div=2.0)
    xm_main = cig_main.quantile(0.5)
    sc_main = math.sqrt(cig_main.chi2_min / 20.0)
    z1_010 = cig_main.z_score(X0_BENCH, xm_main, 1.0, 0.10)
    z2_010 = cig_main.z_score(X0_BENCH, xm_main, sc_main, 0.10)
    q3_raw = cig_main.quantile(math.exp(log_ndtr(-3.0)))
    d_crit1 = X0_BENCH - q3_raw
    d_crit2 = X0_BENCH - (xm_main + sc_main * (q3_raw - xm_main))
    ind_mdl = SplitGaussianProduct(cig_triples, div=2.0, extra_ind=0.10)
    z_ind010 = ind_mdl.z_score(X0_BENCH, ind_mdl.quantile(0.5), 1.0, 0.0)
    t_ind_crit = brent_root(lambda ti: SplitGaussianProduct(cig_triples, 2.0, ti).z_score(X0_BENCH, SplitGaussianProduct(cig_triples, 2.0, ti).quantile(0.5), 1.0, 0.0) - 3.0, 0.0, 3.0, 1e-10)
    sig_cf = (xm_main - X0_BENCH) / 4.7
    z_cf010 = (xm_main - X0_BENCH) / math.hypot(sig_cf, 0.10)
    print(f"=== Three-Model & Counterfactual Check (CIGALE div=2): fixed_shift_crit3=({d_crit1:.4f}, {d_crit2:.4f} dex) | ind_Z(0.10)={z_ind010:.4f} ind_crit3={t_ind_crit:.4f} dex | matched4.7_Z(0.10)={z_cf010:.4f} ===")
    print("=== Leave-One-Out 21-Target Audit (div=2, dof=19) ===")
    for idx in range(21):
        gid = rows[idx][0]
        sub_c = cig_triples[:idx] + cig_triples[idx + 1:]
        mc = SplitGaussianProduct(sub_c, div=2.0)
        xmc = mc.quantile(0.5)
        scc = math.sqrt(mc.chi2_min / 19.0)
        zcu = mc.z_score(X0_BENCH, xmc, 1.0, 0.10)
        zcs = mc.z_score(X0_BENCH, xmc, scc, 0.10)
        t3cu = mc.crit_tau(X0_BENCH, xmc, 1.0, 3.0)
        t3cs = mc.crit_tau(X0_BENCH, xmc, scc, 3.0)
        sub_l = l26_triples[:idx] + l26_triples[idx + 1:]
        ml = SplitGaussianProduct(sub_l, div=2.0)
        xml = ml.quantile(0.5)
        scl = math.sqrt(ml.chi2_min / 19.0)
        zlu = ml.z_score(X0_BENCH, xml, 1.0, 0.10)
        zls = ml.z_score(X0_BENCH, xml, scl, 0.10)
        print(f"  Drop {gid:10s}: CIG_med={10.0**xmc:.4f} chi2={mc.chi2_min:6.3f} Z10=({zcu:.4f},{zcs:.4f}) tau3=({t3cu:.4f},{t3cs:.4f}) | L26_med={10.0**xml:.4f} Z10=({zlu:.4f},{zls:.4f})")
    verdict = "SUPPORTED" if (z1_010 < 3.0 and z2_010 < 3.0) else "REFUTED"
    print(f"PRIMARY_CHECK: Z_uncorr(0.10)={z1_010:.6f}, Z_scaled(0.10)={z2_010:.6f} -> VERDICT: {verdict}")
if __name__ == "__main__":
    run_verification()
