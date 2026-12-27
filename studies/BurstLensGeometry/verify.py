import heapq
import math

RLO = 1.0 - 1.0e-14
RHI = 1.0 + 1.0e-14
TWO_PI = 2.0 * math.pi


def olo(v):
    return v * RLO if v >= 0.0 else v * RHI


def ohi(v):
    return v * RHI if v >= 0.0 else v * RLO


class Iv:
    def __init__(self, lo, hi=None):
        self.lo = float(lo)
        self.hi = float(lo if hi is None else hi)

    def __add__(self, o):
        b = o if isinstance(o, Iv) else Iv(o)
        return Iv(olo(self.lo + b.lo), ohi(self.hi + b.hi))

    def __sub__(self, o):
        b = o if isinstance(o, Iv) else Iv(o)
        return Iv(olo(self.lo - b.hi), ohi(self.hi - b.lo))

    def __mul__(self, o):
        b = o if isinstance(o, Iv) else Iv(o)
        p = (self.lo * b.lo, self.lo * b.hi, self.hi * b.lo, self.hi * b.hi)
        return Iv(olo(min(p)), ohi(max(p)))

    def __truediv__(self, o):
        b = o if isinstance(o, Iv) else Iv(o)
        if b.lo <= 0.0 <= b.hi:
            raise ZeroDivisionError("Interval crosses zero")
        return self * Iv(olo(1.0 / b.hi), ohi(1.0 / b.lo))

    def sq(self):
        if self.lo >= 0.0:
            return Iv(olo(self.lo * self.lo), ohi(self.hi * self.hi))
        if self.hi <= 0.0:
            return Iv(olo(self.hi * self.hi), ohi(self.lo * self.lo))
        m = max(-self.lo, self.hi)
        return Iv(0.0, ohi(m * m))

    def sqrt(self):
        return Iv(olo(math.sqrt(max(0.0, self.lo))), ohi(math.sqrt(max(0.0, self.hi))))


def iv_cos(iv):
    a, b = iv.lo, iv.hi
    if b - a >= TWO_PI:
        return Iv(-1.0, 1.0)
    k = math.floor(a / TWO_PI)
    a0, b0 = a - k * TWO_PI, b - k * TWO_PI
    ca, cb = math.cos(a), math.cos(b)
    lo, hi = min(ca, cb), max(ca, cb)
    for m in (0.0, TWO_PI, 2.0 * TWO_PI):
        if a0 <= m <= b0:
            hi = 1.0
    for m in (math.pi, 3.0 * math.pi):
        if a0 <= m <= b0:
            lo = -1.0
    return Iv(max(-1.0, olo(lo)), min(1.0, ohi(hi)))


def iv_sin(iv):
    return iv_cos(Iv(olo(iv.lo - 0.5 * math.pi), ohi(iv.hi - 0.5 * math.pi)))


C_KMS = 299792.458
AU_KM = 149597870.700
MPC_KM = AU_KM * (648000.0 / math.pi) * 1.0e6
ARCSEC_RAD = math.pi / (180.0 * 3600.0)
DAY_SEC = 86400.0

DT_A_DAYS = 29.2347971
DT_A_SEC = DT_A_DAYS * DAY_SEC
DT_B_SEC = 2525886.467
DT_B_ERR = 0.004
DT_B_DAYS = DT_B_SEC / DAY_SEC
DT_XCHK_SEC = 2525886.481


def simpson_I(z, om, n=1000):
    if z == 0.0:
        return Iv(0.0, 0.0)
    h = z / n
    s = 1.0 + 1.0 / math.sqrt(om * (1.0 + z) ** 3 + (1.0 - om))
    for i in range(1, n):
        zp = i * h
        s += (4.0 if i % 2 else 2.0) / math.sqrt(om * (1.0 + zp) ** 3 + (1.0 - om))
    val = (h / 3.0) * s
    rem = ((z ** 5) / (180.0 * (n ** 4))) * 59.0625 + 1.0e-14 * val
    return Iv(val - rem, val + rem)


def simpson_dI_dOm(z, om, n=1000):
    h = z / n

    def fn(zp):
        e2 = om * (1.0 + zp) ** 3 + (1.0 - om)
        return -0.5 * ((1.0 + zp) ** 3 - 1.0) / (e2 * math.sqrt(e2))

    s = fn(0.0) + fn(z)
    for i in range(1, n):
        s += (4.0 if i % 2 else 2.0) * fn(i * h)
    val = (h / 3.0) * s
    rem = ((z ** 5) / (180.0 * (n ** 4))) * (1265.625 / (2.0 * om)) + 1.0e-14 * abs(val)
    return Iv(val - rem, val + rem)


def cert_Om_monotone(zL, zS, om_a=0.27, om_b=0.33, n_sub=32):
    worst = -1.0e99
    st = (om_b - om_a) / n_sub
    for k in range(n_sub):
        lo_m, hi_m = om_a + k * st, om_a + (k + 1) * st
        gL_up = simpson_dI_dOm(zL, hi_m).hi / (simpson_I(zL, lo_m).hi ** 2)
        gS_lo = simpson_dI_dOm(zS, lo_m).lo / (simpson_I(zS, hi_m).lo ** 2)
        worst = max(worst, ohi(gL_up - gS_lo))
    return worst


def T_cosmo_iv(H0, om, zL, zS):
    IL, IS = simpson_I(zL, om), simpson_I(zS, om)
    sc = (MPC_KM / H0) * (ARCSEC_RAD * ARCSEC_RAD) / DAY_SEC
    return ((IL * IS) / (IS - IL)) * Iv(olo(sc), ohi(sc))


def dtau_pt(x1, y1, x2, y2, kmin, kmax, gmax):
    dr2 = (x1 * x1 + y1 * y1) - (x2 * x2 + y2 * y2)
    kf = (1.0 - kmin) if dr2 >= 0.0 else (1.0 - kmax)
    q = math.hypot(x1 - x2, y1 - y2) * math.hypot(x1 + x2, y1 + y2)
    return 0.5 * kf * dr2 + 0.5 * gmax * q


def cert_boundary_only(t1, t2, eps, kmin, kmax, gmax):
    if eps == 0.0:
        return True
    x1, y1 = Iv(t1[0] - eps, t1[0] + eps), Iv(t1[1] - eps, t1[1] + eps)
    x2, y2 = Iv(t2[0] - eps, t2[0] + eps), Iv(t2[1] - eps, t2[1] + eps)
    r1, r2 = (x1.sq() + y1.sq()).sqrt(), (x2.sq() + y2.sq()).sqrt()
    dm = ((x1 - x2).sq() + (y1 - y2).sq()).sqrt()
    dp = ((x1 + x2).sq() + (y1 + y2).sq()).sqrt()
    if dm.lo <= 0.0 or dp.lo <= 0.0:
        return False
    mk = min(1.0 - kmin, 1.0 - kmax)
    fac = ohi(dm.hi / dp.lo + dp.hi / dm.lo)
    g1_lb = olo(mk * r1.lo - gmax * ohi(r1.hi * fac))
    g2_lb = olo(mk * r2.lo - gmax * ohi(r2.hi * fac))
    return (g1_lb > 0.0) and (g2_lb > 0.0)


def bnb_disks(t1, t2, eps, kmin, kmax, gmax, T_iv, tol=1.0e-9, max_it=2500):
    if eps == 0.0:
        v = dtau_pt(t1[0], t1[1], t2[0], t2[1], kmin, kmax, gmax)
        return v * T_iv.lo, v * T_iv.hi, (0.0, 0.0), (0.0, 0.0), True
    b_ok = cert_boundary_only(t1, t2, eps, kmin, kmax, gmax)
    if not b_ok:
        best_lb, bd1, bd2 = -1.0e99, (0.0, 0.0), (0.0, 0.0)
        pq4, uid = [], 0

        def box4_ub(a1, b1, c1, d1, a2, b2, c2, d2):
            X1, Y1 = Iv(t1[0] + a1, t1[0] + b1), Iv(t1[1] + c1, t1[1] + d1)
            X2, Y2 = Iv(t2[0] + a2, t2[0] + b2), Iv(t2[1] + c2, t2[1] + d2)
            dr2_hi = ((X1.sq() + Y1.sq()) - (X2.sq() + Y2.sq())).hi
            kup = max(ohi((1.0 - kmin) * dr2_hi), ohi((1.0 - kmax) * dr2_hi))
            q_hi = (((X1 - X2).sq() + (Y1 - Y2).sq()).sqrt() * ((X1 + X2).sq() + (Y1 + Y2).sq()).sqrt()).hi
            return ohi(ohi(0.5 * kup + 0.5 * gmax * q_hi) * T_iv.hi)

        pq4.append((-box4_ub(-eps, eps, -eps, eps, -eps, eps, -eps, eps), 0, -eps, eps, -eps, eps, -eps, eps, -eps, eps))
        for _ in range(max_it):
            if not pq4 or -pq4[0][0] - best_lb <= tol:
                break
            _, _, a1, b1, c1, d1, a2, b2, c2, d2 = heapq.heappop(pq4)
            sp = (b1 - a1, d1 - c1, b2 - a2, d2 - c2)
            ix = sp.index(max(sp))
            if ix == 0:
                m = 0.5 * (a1 + b1)
                ch = ((a1, m, c1, d1, a2, b2, c2, d2), (m, b1, c1, d1, a2, b2, c2, d2))
            elif ix == 1:
                m = 0.5 * (c1 + d1)
                ch = ((a1, b1, c1, m, a2, b2, c2, d2), (a1, b1, m, d1, a2, b2, c2, d2))
            elif ix == 2:
                m = 0.5 * (a2 + b2)
                ch = ((a1, b1, c1, d1, a2, m, c2, d2), (a1, b1, c1, d1, m, b2, c2, d2))
            else:
                m = 0.5 * (c2 + d2)
                ch = ((a1, b1, c1, d1, a2, b2, c2, m), (a1, b1, c1, d1, a2, b2, m, d2))
            for ba1, bb1, bc1, bd1_v, ba2, bb2, bc2, bd2_v in ch:
                if Iv(ba1, bb1).sq().lo + Iv(bc1, bd1_v).sq().lo > ohi(eps * eps):
                    continue
                if Iv(ba2, bb2).sq().lo + Iv(bc2, bd2_v).sq().lo > ohi(eps * eps):
                    continue
                mx1, my1 = 0.5 * (ba1 + bb1), 0.5 * (bc1 + bd1_v)
                mx2, my2 = 0.5 * (ba2 + bb2), 0.5 * (bc2 + bd2_v)
                n1, n2 = math.hypot(mx1, my1), math.hypot(mx2, my2)
                if n1 > eps:
                    mx1, my1 = mx1 * (eps / n1) * RLO, my1 * (eps / n1) * RLO
                if n2 > eps:
                    mx2, my2 = mx2 * (eps / n2) * RLO, my2 * (eps / n2) * RLO
                v = dtau_pt(t1[0] + mx1, t1[1] + my1, t2[0] + mx2, t2[1] + my2, kmin, kmax, gmax) * T_iv.lo
                if v > best_lb:
                    best_lb, bd1, bd2 = v, (mx1, my1), (mx2, my2)
                ub = box4_ub(ba1, bb1, bc1, bd1_v, ba2, bb2, bc2, bd2_v)
                if ub >= best_lb:
                    uid += 1
                    heapq.heappush(pq4, (-ub, uid, ba1, bb1, bc1, bd1_v, ba2, bb2, bc2, bd2_v))
        return best_lb, (-pq4[0][0] if pq4 else best_lb), bd1, bd2, False
    r10, p10 = math.hypot(t1[0], t1[1]), math.atan2(t1[1], t1[0])
    r20, p20 = math.hypot(t2[0], t2[1]), math.atan2(t2[1], t2[0])
    c1_base = Iv(r10 * r10 + eps * eps)
    c2_base = Iv(r20 * r20 + eps * eps)

    def box_ub(a1a, a1b, a2a, a2b):
        A1, A2 = Iv(a1a, a1b), Iv(a2a, a2b)
        r1_sq = c1_base + Iv(2.0 * eps * r10) * iv_cos(Iv(olo(a1a - p10), ohi(a1b - p10)))
        r2_sq = c2_base + Iv(2.0 * eps * r20) * iv_cos(Iv(olo(a2a - p20), ohi(a2b - p20)))
        dr2_hi = (r1_sq - r2_sq).hi
        kup = max(ohi((1.0 - kmin) * dr2_hi), ohi((1.0 - kmax) * dr2_hi))
        x1, y1 = Iv(t1[0]) + Iv(eps) * iv_cos(A1), Iv(t1[1]) + Iv(eps) * iv_sin(A1)
        x2, y2 = Iv(t2[0]) + Iv(eps) * iv_cos(A2), Iv(t2[1]) + Iv(eps) * iv_sin(A2)
        q_hi = (((x1 - x2).sq() + (y1 - y2).sq()).sqrt() * ((x1 + x2).sq() + (y1 + y2).sq()).sqrt()).hi
        return ohi(ohi(0.5 * kup + 0.5 * gmax * q_hi) * T_iv.hi)

    best_lb = -1.0e99
    bd1, bd2 = (0.0, 0.0), (0.0, 0.0)
    pq = []
    st = TWO_PI / 8.0
    uid = 0
    for i in range(8):
        for j in range(8):
            a1a, a1b, a2a, a2b = i * st, (i + 1) * st, j * st, (j + 1) * st
            m1, m2 = 0.5 * (a1a + a1b), 0.5 * (a2a + a2b)
            d1, d2 = (eps * math.cos(m1), eps * math.sin(m1)), (eps * math.cos(m2), eps * math.sin(m2))
            v = dtau_pt(t1[0] + d1[0], t1[1] + d1[1], t2[0] + d2[0], t2[1] + d2[1], kmin, kmax, gmax) * T_iv.lo
            if v > best_lb:
                best_lb, bd1, bd2 = v, d1, d2
            uid += 1
            heapq.heappush(pq, (-box_ub(a1a, a1b, a2a, a2b), uid, a1a, a1b, a2a, a2b))
    for _ in range(max_it):
        nub, _, a1a, a1b, a2a, a2b = pq[0]
        if -nub - best_lb <= tol:
            break
        heapq.heappop(pq)
        if (a1b - a1a) >= (a2b - a2a):
            m = 0.5 * (a1a + a1b)
            ch = ((a1a, m, a2a, a2b), (m, a1b, a2a, a2b))
        else:
            m = 0.5 * (a2a + a2b)
            ch = ((a1a, a1b, a2a, m), (a1a, a1b, m, a2b))
        for c1a, c1b, c2a, c2b in ch:
            m1, m2 = 0.5 * (c1a + c1b), 0.5 * (c2a + c2b)
            d1, d2 = (eps * math.cos(m1), eps * math.sin(m1)), (eps * math.cos(m2), eps * math.sin(m2))
            v = dtau_pt(t1[0] + d1[0], t1[1] + d1[1], t2[0] + d2[0], t2[1] + d2[1], kmin, kmax, gmax) * T_iv.lo
            if v > best_lb:
                best_lb, bd1, bd2 = v, d1, d2
            ub = box_ub(c1a, c1b, c2a, c2b)
            if ub >= best_lb:
                uid += 1
                heapq.heappush(pq, (-ub, uid, c1a, c1b, c2a, c2b))
    return best_lb, -pq[0][0], bd1, bd2, b_ok


def bnb_circle1d(mode, t1, t2, eps, kmin, kmax, gmax, T_iv, tol=1.0e-10):
    if eps == 0.0:
        v = dtau_pt(t1[0], t1[1], t2[0], t2[1], kmin, kmax, gmax)
        return v * T_iv.lo, v * T_iv.hi, (0.0, 0.0)
    r10, p10 = math.hypot(t1[0], t1[1]), math.atan2(t1[1], t1[0])
    r2_sq0 = t2[0] * t2[0] + t2[1] * t2[1]
    dm0 = (t1[0] - t2[0], t1[1] - t2[1])
    dm_n, dm_p = math.hypot(dm0[0], dm0[1]), math.atan2(dm0[1], dm0[0])
    dr0 = r10 * r10 - r2_sq0

    def pt_val(d):
        if mode == "center":
            return dtau_pt(t1[0] - d[0], t1[1] - d[1], t2[0] - d[0], t2[1] - d[1], kmin, kmax, gmax) * T_iv.lo
        return dtau_pt(t1[0] + d[0], t1[1] + d[1], t2[0], t2[1], kmin, kmax, gmax) * T_iv.lo

    def seg_ub(aa, ab):
        A = Iv(aa, ab)
        dx, dy = Iv(eps) * iv_cos(A), Iv(eps) * iv_sin(A)
        if mode == "center":
            dr2_hi = (Iv(dr0) - Iv(2.0 * eps * dm_n) * iv_cos(Iv(olo(aa - dm_p), ohi(ab - dm_p)))).hi
            dp_x, dp_y = Iv(t1[0] + t2[0]) - Iv(2.0) * dx, Iv(t1[1] + t2[1]) - Iv(2.0) * dy
            q_hi = ohi(dm_n * (dp_x.sq() + dp_y.sq()).sqrt().hi)
        else:
            dr2_hi = (Iv(dr0 + eps * eps) + Iv(2.0 * eps * r10) * iv_cos(Iv(olo(aa - p10), ohi(ab - p10)))).hi
            x1, y1 = Iv(t1[0]) + dx, Iv(t1[1]) + dy
            q_hi = (((x1 - Iv(t2[0])).sq() + (y1 - Iv(t2[1])).sq()).sqrt() * ((x1 + Iv(t2[0])).sq() + (y1 + Iv(t2[1])).sq()).sqrt()).hi
        kup = max(ohi((1.0 - kmin) * dr2_hi), ohi((1.0 - kmax) * dr2_hi))
        return ohi(ohi(0.5 * kup + 0.5 * gmax * q_hi) * T_iv.hi)

    best_lb, bd = -1.0e99, (0.0, 0.0)
    pq, st, uid = [], TWO_PI / 16.0, 0
    for i in range(16):
        aa, ab = i * st, (i + 1) * st
        m = 0.5 * (aa + ab)
        d = (eps * math.cos(m), eps * math.sin(m))
        v = pt_val(d)
        if v > best_lb:
            best_lb, bd = v, d
        uid += 1
        heapq.heappush(pq, (-seg_ub(aa, ab), uid, aa, ab))
    for _ in range(1500):
        nub, _, aa, ab = pq[0]
        if -nub - best_lb <= tol:
            break
        heapq.heappop(pq)
        mid = 0.5 * (aa + ab)
        for ca, cb in ((aa, mid), (mid, ab)):
            m = 0.5 * (ca + cb)
            d = (eps * math.cos(m), eps * math.sin(m))
            v = pt_val(d)
            if v > best_lb:
                best_lb, bd = v, d
            ub = seg_ub(ca, cb)
            if ub >= best_lb:
                uid += 1
                heapq.heappush(pq, (-ub, uid, ca, cb))
    return best_lb, -pq[0][0], bd


def bnb_lm_10mas(t1, t2, d_lm, eps_im, kmin, kmax, gmax, T_iv, tol=1.0e-6, max_it=1800):
    def box3_ub(la, lb, a1a, a1b, a2a, a2b):
        AL, A1, A2 = Iv(la, lb), Iv(a1a, a1b), Iv(a2a, a2b)
        lx, ly = Iv(d_lm) * iv_cos(AL), Iv(d_lm) * iv_sin(AL)
        x1, y1 = Iv(t1[0]) - lx + Iv(eps_im) * iv_cos(A1), Iv(t1[1]) - ly + Iv(eps_im) * iv_sin(A1)
        x2, y2 = Iv(t2[0]) - lx + Iv(eps_im) * iv_cos(A2), Iv(t2[1]) - ly + Iv(eps_im) * iv_sin(A2)
        dr2_hi = ((x1.sq() + y1.sq()) - (x2.sq() + y2.sq())).hi
        kup = max(ohi((1.0 - kmin) * dr2_hi), ohi((1.0 - kmax) * dr2_hi))
        q_hi = (((x1 - x2).sq() + (y1 - y2).sq()).sqrt() * ((x1 + x2).sq() + (y1 + y2).sq()).sqrt()).hi
        return ohi(ohi(0.5 * kup + 0.5 * gmax * q_hi) * T_iv.hi)

    best_lb, pq, st, uid = -1.0e99, [], TWO_PI / 4.0, 0
    for i in range(4):
        for j in range(4):
            for k in range(4):
                la, lb, a1a, a1b, a2a, a2b = i * st, (i + 1) * st, j * st, (j + 1) * st, k * st, (k + 1) * st
                ml, m1, m2 = 0.5 * (la + lb), 0.5 * (a1a + a1b), 0.5 * (a2a + a2b)
                v = dtau_pt(
                    t1[0] - d_lm * math.cos(ml) + eps_im * math.cos(m1),
                    t1[1] - d_lm * math.sin(ml) + eps_im * math.sin(m1),
                    t2[0] - d_lm * math.cos(ml) + eps_im * math.cos(m2),
                    t2[1] - d_lm * math.sin(ml) + eps_im * math.sin(m2),
                    kmin, kmax, gmax
                ) * T_iv.lo
                best_lb = max(best_lb, v)
                uid += 1
                heapq.heappush(pq, (-box3_ub(la, lb, a1a, a1b, a2a, a2b), uid, la, lb, a1a, a1b, a2a, a2b))
    for _ in range(max_it):
        nub, _, la, lb, a1a, a1b, a2a, a2b = pq[0]
        if -nub - best_lb <= tol:
            break
        heapq.heappop(pq)
        sp = (lb - la, a1b - a1a, a2b - a2a)
        ix = sp.index(max(sp))
        if ix == 0:
            m = 0.5 * (la + lb)
            ch = ((la, m, a1a, a1b, a2a, a2b), (m, lb, a1a, a1b, a2a, a2b))
        elif ix == 1:
            m = 0.5 * (a1a + a1b)
            ch = ((la, lb, a1a, m, a2a, a2b), (la, lb, m, a1b, a2a, a2b))
        else:
            m = 0.5 * (a2a + a2b)
            ch = ((la, lb, a1a, a1b, a2a, m), (la, lb, a1a, a1b, m, a2b))
        for cla, clb, c1a, c1b, c2a, c2b in ch:
            ml, m1, m2 = 0.5 * (cla + clb), 0.5 * (c1a + c1b), 0.5 * (c2a + c2b)
            v = dtau_pt(
                t1[0] - d_lm * math.cos(ml) + eps_im * math.cos(m1),
                t1[1] - d_lm * math.sin(ml) + eps_im * math.sin(m1),
                t2[0] - d_lm * math.cos(ml) + eps_im * math.cos(m2),
                t2[1] - d_lm * math.sin(ml) + eps_im * math.sin(m2),
                kmin, kmax, gmax
            ) * T_iv.lo
            best_lb = max(best_lb, v)
            ub = box3_ub(cla, clb, c1a, c1b, c2a, c2b)
            if ub >= best_lb:
                uid += 1
                heapq.heappush(pq, (-ub, uid, cla, clb, c1a, c1b, c2a, c2b))
    return best_lb, -pq[0][0]


def elem_ub(t1, t2, eps, kmin, kmax, gmax, T_hi):
    r1, r2 = math.hypot(t1[0], t1[1]), math.hypot(t2[0], t2[1])
    dr2 = (r1 + eps) ** 2 - max(0.0, r2 - eps) ** 2
    kt = (1.0 - kmin) * dr2 if dr2 >= 0.0 else (1.0 - kmax) * dr2
    qu = (math.hypot(t1[0] - t2[0], t1[1] - t2[1]) + 2.0 * eps) * (math.hypot(t1[0] + t2[0], t1[1] + t2[1]) + 2.0 * eps)
    return ohi((0.5 * kt + 0.5 * gmax * qu) * T_hi)


def bisect_iv(fn_iv, target, hi0=0.115, steps=36):
    if fn_iv(0.0)[1] >= target:
        return 0.0, 0.0
    lo, hi = 0.0, hi0
    while fn_iv(hi)[0] < target:
        hi *= 1.5
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        lb, ub = fn_iv(mid)[:2]
        if ub < target:
            lo = mid
        elif lb >= target:
            hi = mid
        else:
            break
    return lo, hi


def bisect_f(fn, lo, hi, steps=54):
    flo = fn(lo)
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        fm = fn(mid)
        if (flo <= 0.0 and fm <= 0.0) or (flo >= 0.0 and fm >= 0.0):
            lo, flo = mid, fm
        else:
            hi = mid
    return 0.5 * (lo + hi)


def sie_ap(tx, ty, b, q, phi):
    c, s = math.cos(phi), math.sin(phi)
    xp, yp = c * tx + s * ty, -s * tx + c * ty
    sq, pq = math.sqrt(1.0 - q * q), math.hypot(q * xp, yp)
    pf = b * math.sqrt(q) / sq
    axp = pf * math.atan2(sq * xp, pq)
    rt = max(-1.0 + 1.0e-15, min(1.0 - 1.0e-15, sq * yp / pq))
    ayp = pf * 0.5 * math.log((1.0 + rt) / (1.0 - rt))
    return c * axp - s * ayp, s * axp + c * ayp, xp * axp + yp * ayp


def verify_sie(t1, t2, q, kap, g1, g2, b0, phi_deg0):
    bv, pv = b0, math.radians(phi_deg0)

    def res(b, p):
        a1x, a1y, _ = sie_ap(t1[0], t1[1], b, q, p)
        a2x, a2y, _ = sie_ap(t2[0], t2[1], b, q, p)
        b1x = t1[0] - a1x - ((kap + g1) * t1[0] + g2 * t1[1])
        b1y = t1[1] - a1y - (g2 * t1[0] + (kap - g1) * t1[1])
        b2x = t2[0] - a2x - ((kap + g1) * t2[0] + g2 * t2[1])
        b2y = t2[1] - a2y - (g2 * t2[0] + (kap - g1) * t2[1])
        return b1x - b2x, b1y - b2y, b1x, b1y

    for _ in range(28):
        rx, ry, _, _ = res(bv, pv)
        if math.hypot(rx, ry) < 1.0e-14:
            break
        e = 1.0e-8
        rxb, ryb, _, _ = res(bv + e, pv)
        rxp, ryp, _, _ = res(bv, pv + e)
        j11, j21, j12, j22 = (rxb - rx) / e, (ryb - ry) / e, (rxp - rx) / e, (ryp - ry) / e
        dt = j11 * j22 - j12 * j21
        bv += (-rx * j22 + ry * j12) / dt
        pv += (-j11 * ry + j21 * rx) / dt
    rx, ry, bx, by = res(bv, pv)

    def eval_pt(pt):
        ax, ay, p1 = sie_ap(pt[0], pt[1], bv, q, pv)
        pq = 0.5 * ((kap + g1) * pt[0] ** 2 + 2.0 * g2 * pt[0] * pt[1] + (kap - g1) * pt[1] ** 2)
        tau = 0.5 * ((pt[0] - bx) ** 2 + (pt[1] - by) ** 2) - (p1 + pq)
        h = 1.0e-7
        px = sie_ap(pt[0] + h, pt[1], bv, q, pv)
        mx = sie_ap(pt[0] - h, pt[1], bv, q, pv)
        py = sie_ap(pt[0], pt[1] + h, bv, q, pv)
        my = sie_ap(pt[0], pt[1] - h, bv, q, pv)
        a11 = 1.0 - ((px[0] - mx[0]) / (2.0 * h) + kap + g1)
        a21 = -((px[1] - mx[1]) / (2.0 * h) + g2)
        a12 = -((py[0] - my[0]) / (2.0 * h) + g2)
        a22 = 1.0 - ((py[1] - my[1]) / (2.0 * h) + kap - g1)
        det = a11 * a22 - a12 * a21
        return tau, 1.0 / det, det, a11 + a22

    t1v, m1, d1, tr1 = eval_pt(t1)
    t2v, m2, d2, tr2 = eval_pt(t2)
    return bv, math.degrees(pv) % 180.0, math.hypot(rx, ry), t2v - t1v, m1, m2, d1, tr1, d2, tr2


def main():
    print("=== 1. CONSTANTS & DUAL TIME-DELAY TARGETS ===")
    print(f"MPC_KM = {MPC_KM:.10e} km")
    print(f"Target A (table days)   : {DT_A_DAYS:.7f} d = {DT_A_SEC:.6f} s")
    print(f"Target B (TDB seconds)  : {DT_B_DAYS:.10f} d = {DT_B_SEC:.3f} +- {DT_B_ERR:.3f} s")
    print(f"Difference (A - B)      : {(DT_A_DAYS - DT_B_DAYS):.3e} d ({(DT_A_SEC - DT_B_SEC)*1000.0:+.3f} ms)")
    print(f"Valency Hub cross-check : {DT_XCHK_SEC / DAY_SEC:.10f} d = {DT_XCHK_SEC:.3f} s")

    print("\n=== 2. CERTIFIED COSMOLOGICAL TIME-DISTANCE FACTOR (D_dt / c) ===")
    print(f"max(g_L - g_S) on Om in (0.27,0.33): main_max={cert_Om_monotone(0.769,1.5):+.6f}, main_min={cert_Om_monotone(0.635,3.0):+.6f}, zS1.2={cert_Om_monotone(0.769,1.2):+.6f}")
    T_max = T_cosmo_iv(67.0, 0.27, 0.769, 1.5)
    T_min = T_cosmo_iv(74.0, 0.33, 0.635, 3.0)
    T_fid = T_cosmo_iv(70.0, 0.30, 0.702, 2.0)
    T_z12 = T_cosmo_iv(67.0, 0.27, 0.769, 1.2)
    T_z40 = T_cosmo_iv(74.0, 0.33, 0.635, 4.0)
    for lbl, tv in (("T_max_main (67,0.27,0.769,1.5)", T_max), ("T_min_main (74,0.33,0.635,3.0)", T_min),
                    ("T_fiducial (70,0.30,0.702,2.0)", T_fid), ("T_max_z1.2 (67,0.27,0.769,1.2)", T_z12),
                    ("T_min_z4.0 (74,0.33,0.635,4.0)", T_z40)):
        print(f"  {lbl} : ({tv.lo:.8f}, {tv.hi:.8f}) d/arcsec^2")

    im1, im2_v, im2_w = (0.379, 0.969), (0.170, -0.181), (0.170, -0.106)
    lv, lf, lls = (0.454, 0.293), (0.503, 0.355), (0.505, 0.307)
    sub = lambda a, b: (round(a[0] - b[0], 6), round(a[1] - b[1], 6))
    dsets = (
        ("Primary (UVOT-U, VLT-z' SW, VLT-z' NE)", sub(im1, lv), sub(im2_v, lv)),
        ("Alt-1 (Img2 UVOT-White, Lens VLT-z' NE)", sub(im1, lv), sub(im2_w, lv)),
        ("Alt-2 (Img2 VLT-z' SW, Lens VLT-FORS2)", sub(im1, lf), sub(im2_v, lf)),
        ("Alt-3 (Img2 UVOT-White, Lens VLT-FORS2)", sub(im1, lf), sub(im2_w, lf)),
        ("Alt-4 (Img2 VLT-z' SW, Lens DESI-LS-DR10)", sub(im1, lls), sub(im2_v, lls)),
    )

    print("\n=== 3. CERTIFIED 10 MAS UPPER BOUNDS & MINIMUM PERTURBATIONS ===")
    for nm, t1, t2 in dsets:
        r1, r2 = math.hypot(t1[0], t1[1]), math.hypot(t2[0], t2[1])
        dt0 = dtau_pt(t1[0], t1[1], t2[0], t2[1], -0.05, 0.10, 0.03) * T_max.hi
        clb, cub, _ = bnb_circle1d("center", t1, t2, 0.010, -0.05, 0.10, 0.03, T_max)
        dlb, dub, _, _, bok = bnb_disks(t1, t2, 0.010, -0.05, 0.10, 0.03, T_max)
        eub = elem_ub(t1, t2, 0.010, -0.05, 0.10, 0.03, T_max.hi)
        loA, hiA = bisect_iv(lambda e: bnb_disks(t1, t2, e, -0.05, 0.10, 0.03, T_max), DT_A_DAYS, 0.115)
        loB, hiB = bisect_iv(lambda e: bnb_disks(t1, t2, e, -0.05, 0.10, 0.03, T_max), DT_B_DAYS, 0.115)
        elb = bisect_f(lambda e: elem_ub(t1, t2, e, -0.05, 0.10, 0.03, T_max.hi) - DT_A_DAYS, 0.0, 0.35)
        lo1, hi1 = bisect_iv(lambda e: bnb_circle1d("img1", t1, t2, e, -0.05, 0.10, 0.03, T_max), DT_A_DAYS, 0.22)
        loc, hic = bisect_iv(lambda e: bnb_circle1d("center", t1, t2, e, -0.05, 0.10, 0.03, T_max), DT_A_DAYS, 0.15)
        _, _, d1w, d2w, _ = bnb_disks(t1, t2, hiA, -0.05, 0.10, 0.03, T_max)
        verdict = "EXCLUDED" if dub < DT_B_DAYS - 3.0 * DT_B_ERR / DAY_SEC else "NOT EXCLUDED"
        print(f"{nm}: t1=({t1[0]:+.3f},{t1[1]:+.3f}) r1={r1:.6f} arcsec, t2=({t2[0]:+.3f},{t2[1]:+.3f}) r2={r2:.6f} arcsec")
        print(f"  0mas UB={dt0:.6f} d | 10mas center=({clb:.6f},{cub:.6f}) d | 10mas disks=({dlb:.8f},{dub:.8f}) d ({dub*DAY_SEC:.2f} s) bnd={bok} -> {verdict}")
        print(f"  10mas elem analytic UB={eub:.6f} d | min eps_inf(A)=({loA*1e3:.6f},{hiA*1e3:.6f}) mas | min eps_inf(B)=({loB*1e3:.6f},{hiB*1e3:.6f}) mas | elem LB={elb*1e3:.6f} mas")
        print(f"  min eps_img1=({lo1*1e3:.6f},{hi1*1e3:.6f}) mas | min eps_center=({loc*1e3:.6f},{hic*1e3:.6f}) mas | witness d1=({d1w[0]*1e3:+.4f},{d1w[1]*1e3:+.4f}) d2=({d2w[0]*1e3:+.4f},{d2w[1]*1e3:+.4f}) mas")

    print("\n=== 4. PHYSICAL 2-IMAGE SIE WITNESS VERIFICATION ===")
    t1p, t2p = dsets[0][1], dsets[0][2]
    for lbl, ew, qw, bg, pg in (("10mas witness", 0.010, 0.78, 0.643, 21.7), ("29.2347971d witness", 0.0388592945, 0.70, 0.634, 15.0)):
        _, _, d1w, d2w, _ = bnb_disks(t1p, t2p, ew, -0.05, 0.10, 0.03, T_max)
        p1, p2 = (t1p[0] + d1w[0], t1p[1] + d1w[1]), (t2p[0] + d2w[0], t2p[1] + d2w[1])
        dqx, dqy = (p1[0] ** 2 - p1[1] ** 2) - (p2[0] ** 2 - p2[1] ** 2), 2.0 * (p1[0] * p1[1] - p2[0] * p2[1])
        dqn = math.hypot(dqx, dqy)
        bs, ps, berr, dts, m1, m2, d1, tr1, d2, tr2 = verify_sie(p1, p2, qw, -0.05, -0.03 * dqx / dqn, -0.03 * dqy / dqn, bg, pg)
        wmk = dtau_pt(p1[0], p1[1], p2[0], p2[1], -0.05, 0.10, 0.03) * T_max.lo
        print(f"  {lbl}: b_SIE={bs:.6f} arcsec, phi={ps:.3f} deg, |dbeta|={berr:.2e}, mu1={m1:+.4f}(det={d1:+.3f},tr={tr1:+.3f}), mu2={m2:+.4f}(det={d2:+.3f},tr={tr2:+.3f}), |mu1/mu2|={abs(m1/m2):.4f}, dt_SIE={dts*T_max.lo:.8f} d vs WMK={wmk:.8f} d")

    print("\n=== 5. OBSERVER TABLE: MINIMUM IMAGE 1 RADIUS r1_min(zS) ===")
    r2b = math.hypot(t2p[0], t2p[1])
    for zs in (1.2, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0):
        Tzm, Tzf = T_cosmo_iv(67.0, 0.27, 0.769, zs).hi, T_cosmo_iv(70.0, 0.30, 0.702, zs).lo
        rfx = math.sqrt((2.0 * DT_A_DAYS / Tzm + 1.02 * r2b * r2b) / 1.08)
        r10 = math.sqrt((2.0 * DT_A_DAYS / Tzm + 1.02 * (r2b - 0.010) ** 2) / 1.08)
        rfd = math.sqrt((2.0 * DT_A_DAYS / Tzf + 0.98 * r2b * r2b) / 1.02)
        print(f"  zS={zs:4.2f}: r1_min_allPA(r2_fix)={rfx:.6f} arcsec | r1_min_allPA(r2+-10mas)={r10:.6f} arcsec | r1_min_fid={rfd:.6f} arcsec")

    print("\n=== 6. SENSITIVITY SUITE ===")
    for sl, Ts, gms in (("Sens-A (zS=1.2..4, gam<=0.03)", T_z12, 0.03), ("Sens-B (zS=1.5..3, gam<=0.10)", T_max, 0.10), ("Sens-C (zS=1.2..4, gam<=0.10)", T_z12, 0.10)):
        lbs, ubs, _, _, _ = bnb_disks(t1p, t2p, 0.010, -0.05, 0.10, gms, Ts)
        los, his = bisect_iv(lambda e: bnb_disks(t1p, t2p, e, -0.05, 0.10, gms, Ts), DT_A_DAYS, 0.04)
        print(f"  {sl}: 10mas=({lbs:.6f},{ubs:.6f}) d | min eps_inf=({los*1e3:.5f},{his*1e3:.5f}) mas")
    dtau10 = bnb_disks(t1p, t2p, 0.010, -0.05, 0.10, 0.03, Iv(1.0, 1.0))[1]
    zc = bisect_f(lambda z: dtau10 * T_cosmo_iv(67.0, 0.27, 0.769, z).hi - DT_A_DAYS, 0.85, 2.0)
    gc = bisect_f(lambda g: bnb_disks(t1p, t2p, 0.010, -0.05, 0.10, g, T_max)[1] - DT_A_DAYS, 0.03, 0.40)
    r1_10, r2_10 = math.hypot(t1p[0], t1p[1]) + 0.010, math.hypot(t2p[0], t2p[1]) - 0.010
    qd10 = (math.hypot(t1p[0] - t2p[0], t1p[1] - t2p[1]) + 0.020) * (math.hypot(t1p[0] + t2p[0], t1p[1] + t2p[1]) + 0.020)
    pl_fn = lambda gp: (0.5 * 1.05 * (r1_10 ** 2 - r2_10 ** 2) - ((2.0 - gp) / (3.0 - gp)) * (1.05 * (r1_10 + r2_10) / (r1_10 ** (2.0 - gp) + r2_10 ** (2.0 - gp))) * (r1_10 ** (3.0 - gp) - r2_10 ** (3.0 - gp)) + 0.5 * 0.03 * qd10) * T_max.hi
    gpc = bisect_f(lambda gp: pl_fn(gp) - DT_A_DAYS, 2.01, 2.80)
    print(f"  Critical thresholds at 10mas: zS_crit(gam<=0.03)={zc:.6f} | gamma_crit(zS>=1.5)={gc:.6f} | powerlaw_gamma_crit={gpc:.6f}")
    for gp in (1.5, 1.8, 2.2, 2.4, 2.5):
        print(f"  Circular power-law gamma_pl={gp:.2f}: conservative 10mas UB={pl_fn(gp):.4f} d")
    lolm, hilm = bisect_iv(lambda d: bnb_lm_10mas(t1p, t2p, d, 0.010, -0.05, 0.10, 0.03, T_max), DT_A_DAYS, 0.06, 22)
    kpc_fid = (C_KMS / 70.0) * simpson_I(0.702, 0.30).lo / 1.702 * 1000.0 * ARCSEC_RAD
    print(f"  Certified min light-mass offset (with 10mas disks, VLT-z' lens)=({lolm*1e3:.3f},{hilm*1e3:.3f}) mas ({lolm*kpc_fid*1e3:.1f}..{hilm*kpc_fid*1e3:.1f} pc fid)")


if __name__ == "__main__":
    main()
