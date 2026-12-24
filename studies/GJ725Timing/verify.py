import datetime
from fractions import Fraction


def ymd_to_jd0(year, month, day):
    d = datetime.date(year, month, day)
    d0 = datetime.date(2000, 1, 1)
    return Fraction(24515445, 10) + (d - d0).days


def jd_to_utc_str(jd_val):
    jd_base = Fraction(24515445, 10)
    total_ms = int(round(float((jd_val - jd_base) * 86400000)))
    dt = datetime.datetime(2000, 1, 1) + datetime.timedelta(milliseconds=total_ms)
    return dt.strftime("%Y-%m-%d %H:%M:%S.%f")[:-3]


def enumerate_2027_culminations():
    jd_start = ymd_to_jd0(2027, 1, 1)
    jd_end = ymd_to_jd0(2028, 1, 1)
    ra_deg = Fraction(18, 1) * 15 + Fraction(42, 4) + Fraction("46.704386") / 240
    lon_deg = Fraction("6.87")
    gmst0 = Fraction("280.46061837")
    gmst_rate = Fraction("360.98564736629")
    jd_epoch = Fraction(2451545, 1)
    culms = []
    for k in range(9880, 10265):
        jdk = jd_epoch + (ra_deg + 360 * k - gmst0 - lon_deg) / gmst_rate
        if jd_start <= jdk <= jd_end:
            culms.append((k, jdk))
    return culms, gmst_rate


def get_active_strips(culms, t0_lo, t0_hi, p_lo, p_hi, hm):
    n_min = int((culms[0][1] - hm - t0_hi) // p_hi) - 2
    n_max = int((culms[-1][1] + hm - t0_lo) // p_lo) + 2
    strips = []
    for n in range(n_min, n_max + 1):
        for k, tk in culms:
            if t0_hi + n * p_hi >= tk - hm and t0_lo + n * p_lo <= tk + hm:
                strips.append((n, k, tk))
    return strips


def eval_1d_t0_at_p(p_val, t0_lo, t0_hi, strips, hm):
    intervals = []
    pts = {t0_lo, t0_hi}
    for n, k, tk in strips:
        a = tk - hm - n * p_val
        b = tk + hm - n * p_val
        if b < t0_lo or a > t0_hi:
            continue
        ac = a if a > t0_lo else t0_lo
        bc = b if b < t0_hi else t0_hi
        intervals.append((ac, bc, n))
        pts.add(ac)
        pts.add(bc)
    spts = sorted(pts)
    min_cov = 10 ** 9
    max_cov = -1
    best_t0 = t0_lo
    best_w = Fraction(0, 1)
    zero_span = Fraction(0, 1)
    for pt in spts:
        c = len({n for a, b, n in intervals if a <= pt <= b})
        if c < min_cov:
            min_cov = c
            best_t0 = pt
            best_w = Fraction(0, 1)
        if c > max_cov:
            max_cov = c
    for i in range(len(spts) - 1):
        mid = (spts[i] + spts[i + 1]) / 2
        w = spts[i + 1] - spts[i]
        c = len({n for a, b, n in intervals if a <= mid <= b})
        if c == 0:
            zero_span += w
        if c < min_cov or (c == min_cov and w > best_w):
            min_cov = c
            best_t0 = mid
            best_w = w
        if c > max_cov:
            max_cov = c
    return min_cov, max_cov, best_t0, best_w, zero_span


def exact_fiber_2d(culms, t0_lo, t0_hi, p_lo, p_hi, hm):
    strips = get_active_strips(culms, t0_lo, t0_hi, p_lo, p_hi, hm)
    lines = [(0, t0_lo), (0, t0_hi)]
    for n, k, tk in strips:
        lines.append((n, tk - hm))
        lines.append((n, tk + hm))
    crit_p = {p_lo, p_hi}
    for i in range(len(lines)):
        n1, c1 = lines[i]
        for j in range(i + 1, len(lines)):
            n2, c2 = lines[j]
            if n1 != n2:
                pc = (c1 - c2) / (n1 - n2)
                if p_lo < pc < p_hi:
                    tc = c1 - n1 * pc
                    if t0_lo <= tc <= t0_hi:
                        crit_p.add(pc)
    sp = sorted(crit_p)
    g_min = 10 ** 9
    g_max = -1
    witness = None
    p_span_zero = Fraction(0, 1)
    p_span_one = Fraction(0, 1)
    for pv in sp:
        mn, mx, bt0, bw, _ = eval_1d_t0_at_p(pv, t0_lo, t0_hi, strips, hm)
        if mn < g_min:
            g_min = mn
            witness = (pv, bt0, bw, Fraction(0, 1))
        if mx > g_max:
            g_max = mx
    for i in range(len(sp) - 1):
        pmid = (sp[i] + sp[i + 1]) / 2
        dp = sp[i + 1] - sp[i]
        mn, mx, bt0, bw, _ = eval_1d_t0_at_p(pmid, t0_lo, t0_hi, strips, hm)
        if mn == 0:
            p_span_zero += dp
        elif mn == 1:
            p_span_one += dp
        if mn < g_min or (mn == g_min and witness is not None and bw > witness[2]):
            g_min = mn
            witness = (pmid, bt0, bw, dp)
        if mx > g_max:
            g_max = mx
    return {
        "strips": len(strips),
        "crit_p": len(sp),
        "min": g_min,
        "max": g_max,
        "p_span_zero": p_span_zero,
        "p_span_one": p_span_one,
        "witness": witness,
    }


def dual_fiber_over_t0(culms, t0_lo, t0_hi, p_lo, p_hi, hm):
    strips = get_active_strips(culms, t0_lo, t0_hi, p_lo, p_hi, hm)
    slines = []
    for n, k, tk in strips:
        slines.append((n, tk - hm))
        slines.append((n, tk + hm))
    crit_t0 = {t0_lo, t0_hi}
    for n, c in slines:
        for pb in (p_lo, p_hi):
            tb = c - n * pb
            if t0_lo < tb < t0_hi:
                crit_t0.add(tb)
    for i in range(len(slines)):
        n1, c1 = slines[i]
        for j in range(i + 1, len(slines)):
            n2, c2 = slines[j]
            if n1 != n2:
                pc = (c1 - c2) / (n1 - n2)
                if p_lo <= pc <= p_hi:
                    tc = c1 - n1 * pc
                    if t0_lo < tc < t0_hi:
                        crit_t0.add(tc)
    st0 = sorted(crit_t0)

    def min_p_at_t0(tv):
        ivs = []
        pts = {p_lo, p_hi}
        for n, k, tk in strips:
            a = (tk - hm - tv) / n
            b = (tk + hm - tv) / n
            if b < p_lo or a > p_hi:
                continue
            ac = a if a > p_lo else p_lo
            bc = b if b < p_hi else p_hi
            ivs.append((ac, bc, n))
            pts.add(ac)
            pts.add(bc)
        spts = sorted(pts)
        best = 10 ** 9
        max_z = Fraction(0, 1)
        for p in spts:
            c = len({n for a, b, n in ivs if a <= p <= b})
            if c < best:
                best = c
        for m in range(len(spts) - 1):
            mid = (spts[m] + spts[m + 1]) / 2
            c = len({n for a, b, n in ivs if a <= mid <= b})
            if c < best:
                best = c
            if c == 0 and (spts[m + 1] - spts[m]) > max_z:
                max_z = spts[m + 1] - spts[m]
        return best, max_z

    sup_min = -1
    min_z_dp = Fraction(10 ** 9, 1)
    for tv in st0:
        b, z = min_p_at_t0(tv)
        if b > sup_min:
            sup_min = b
        if z < min_z_dp:
            min_z_dp = z
    for i in range(len(st0) - 1):
        tmid = (st0[i] + st0[i + 1]) / 2
        b, z = min_p_at_t0(tmid)
        if b > sup_min:
            sup_min = b
        if z < min_z_dp:
            min_z_dp = z
    return len(st0), sup_min, min_z_dp


def split_poly_by_line(poly, n, c):
    vals = [v[0] + n * v[1] - c for v in poly]
    if not (any(x > 0 for x in vals) and any(x < 0 for x in vals)):
        return [poly]
    neg_p = []
    pos_p = []
    m = len(poly)
    for i in range(m):
        v1, val1 = poly[i], vals[i]
        v2, val2 = poly[(i + 1) % m], vals[(i + 1) % m]
        if val1 <= 0:
            neg_p.append(v1)
        if val1 >= 0:
            pos_p.append(v1)
        if (val1 < 0 and val2 > 0) or (val1 > 0 and val2 < 0):
            lam = (-val1) / (val2 - val1)
            vi = (v1[0] + lam * (v2[0] - v1[0]), v1[1] + lam * (v2[1] - v1[1]))
            neg_p.append(vi)
            pos_p.append(vi)
    return [neg_p, pos_p]


def exact_2d_cell_areas(culms, t0_lo, t0_hi, p_lo, p_hi, hm):
    strips = get_active_strips(culms, t0_lo, t0_hi, p_lo, p_hi, hm)
    ulines = sorted(
        {(n, tk - hm) for n, k, tk in strips} | {(n, tk + hm) for n, k, tk in strips}
    )
    polys = [[(t0_lo, p_lo), (t0_hi, p_lo), (t0_hi, p_hi), (t0_lo, p_hi)]]
    for n, c in ulines:
        nxt = []
        for poly in polys:
            nxt.extend(split_poly_by_line(poly, n, c))
        polys = nxt
    area_map = {}
    verts = set()
    for poly in polys:
        m = len(poly)
        s = Fraction(0, 1)
        for i in range(m):
            x1, y1 = poly[i]
            x2, y2 = poly[(i + 1) % m]
            s += x1 * y2 - x2 * y1
            verts.add(poly[i])
        ar = abs(s) / 2
        ct0 = sum(v[0] for v in poly) / m
        cp = sum(v[1] for v in poly) / m
        cov = len({n for n, k, tk in strips if abs((ct0 + n * cp) - tk) <= hm})
        area_map[cov] = area_map.get(cov, Fraction(0, 1)) + ar
    min_vcov = min(
        len({n for n, k, tk in strips if abs((vt + n * vp) - tk) <= hm})
        for vt, vp in verts
    )
    return len(polys), len(verts), min_vcov, area_map


def main():
    culms, gmst_rate = enumerate_2027_culminations()
    sid_day = Fraction(360, 1) / gmst_rate
    p_res = Fraction(45, 4) * sid_day
    jd_ref = ymd_to_jd0(2020, 12, 11)
    jd_2027_s = ymd_to_jd0(2027, 1, 1)
    jd_2028_s = ymd_to_jd0(2028, 1, 1)
    t0_min = jd_ref + Fraction(-17, 480)
    t0_max = jd_ref + Fraction(497, 480)
    p_min = Fraction("11.2150")
    p_max = Fraction("11.2252")
    p_mid = Fraction("11.2201")
    hm_main = Fraction(9, 160)
    hm_ctrl = Fraction(47, 480)
    assert 2 * hm_ctrl < sid_day

    day_buckets = {}
    for k, tk in culms:
        d_idx = int(tk - jd_2027_s)
        day_buckets.setdefault(d_idx, []).append((k, tk))
    dbl_days = [
        (datetime.date(2027, 1, 1) + datetime.timedelta(days=d), v)
        for d, v in sorted(day_buckets.items())
        if len(v) > 1
    ]

    print("GJ 725A 2027 UPPER-CULMINATION GEOMETRIC COVERAGE VERIFICATION")
    print("2027 culminations count:", len(culms))
    print("First 2027 culmination :", culms[0][0], jd_to_utc_str(culms[0][1]), "UTC")
    print("Last 2027 culmination  :", culms[-1][0], jd_to_utc_str(culms[-1][1]), "UTC")
    for dt_d, evs in dbl_days:
        print(
            "Double culmination day :",
            dt_d.isoformat(),
            evs[0][0],
            jd_to_utc_str(evs[0][1]),
            "and",
            evs[1][0],
            jd_to_utc_str(evs[1][1]),
        )
    print("Sidereal day (hours)   :", f"{float(sid_day * 24):.9f}")
    print("45:4 resonance P (days):", f"{float(p_res):.10f}")

    r_main = exact_fiber_2d(culms, t0_min, t0_max, p_min, p_max, hm_main)
    print("MAIN_HYPOTHESIS_MIN_COV:", r_main["min"], "MAX_COV:", r_main["max"])
    print(
        "MAIN_STRIPS:",
        r_main["strips"],
        "CRIT_P:",
        r_main["crit_p"],
        "ZERO_P_FRAC:",
        f"{float(r_main['p_span_zero'] / (p_max - p_min) * 100):.2f}%",
        "ONE_P_FRAC:",
        f"{float(r_main['p_span_one'] / (p_max - p_min) * 100):.2f}%",
    )

    ncells, nverts, mvcov, amap = exact_2d_cell_areas(
        culms, t0_min, t0_max, p_min, p_max, hm_main
    )
    tot_area = (t0_max - t0_min) * (p_max - p_min)
    assert sum(amap.values()) == tot_area
    print(
        "EXACT_2D_CELLS:",
        ncells,
        "VERTICES:",
        nverts,
        "MIN_VERTEX_COV:",
        mvcov,
        "AREA_COV_0:",
        f"{float(amap.get(0, 0) / tot_area * 100):.4f}%",
        "AREA_COV_1:",
        f"{float(amap.get(1, 0) / tot_area * 100):.4f}%",
    )

    r_ctrl = exact_fiber_2d(culms, t0_min, t0_max, p_min, p_max, hm_ctrl)
    print(
        "CONTROL_90MIN_MIN_COV:",
        r_ctrl["min"],
        "MAX_COV:",
        r_ctrl["max"],
        "ZERO_P_FRAC:",
        f"{float(r_ctrl['p_span_zero'] / (p_max - p_min) * 100):.2f}%",
    )

    mn_fc, mx_fc, _, bw_fc, z_fc = eval_1d_t0_at_p(
        p_mid,
        t0_min,
        t0_max,
        get_active_strips(culms, t0_min, t0_max, p_mid, p_mid, hm_main),
        hm_main,
    )
    print(
        "FIXED_P_11.2201_MIN_COV:",
        mn_fc,
        "MAX_COV:",
        mx_fc,
        "ZERO_T0_FRAC:",
        f"{float(z_fc / (t0_max - t0_min) * 100):.2f}%",
        "MAX_ZERO_GAP_MIN:",
        f"{float(bw_fc * 1440):.3f}",
    )

    nt0_m, sup_m, min_zdp = dual_fiber_over_t0(
        culms, t0_min, t0_max, p_min, p_max, hm_main
    )
    _, sup_c, _ = dual_fiber_over_t0(culms, t0_min, t0_max, p_min, p_max, hm_ctrl)
    print(
        "DUAL_ALL_SINGLE_T0_SUP_MIN_MAIN:",
        sup_m,
        "SUP_MIN_CTRL:",
        sup_c,
        "CRIT_T0:",
        nt0_m,
        "MIN_ZERO_DP_SEC:",
        f"{float(min_zdp * 86400):.2f}",
    )

    dt15 = Fraction(15, 1440)
    t_noon = jd_ref + Fraction(1, 2)
    mn_n15, mx_n15, _, _, _ = eval_1d_t0_at_p(
        p_mid,
        t_noon - dt15,
        t_noon + dt15,
        get_active_strips(culms, t_noon - dt15, t_noon + dt15, p_mid, p_mid, hm_main),
        hm_main,
    )
    print("STRESS_NOON_PM15M_FIXED_P_MIN_COV:", mn_n15, "MAX_COV:", mx_n15)

    t0_w = jd_ref + Fraction(15 * 3600 + 52 * 60, 86400)
    p_w = Fraction("11.219283")
    print("STRONGEST_DECIMAL_WITNESS: t0 = 2020-12-11 15:52:00.000 UTC, P = 11.219283 d")
    min_abs_h = 10 ** 9
    w_cov_main = 0
    w_cov_ctrl = 0
    for n in range(197, 231):
        te = t0_w + n * p_w
        bk, btk = min(culms, key=lambda x: abs(te - x[1]))
        dh = float((te - btk) * 24)
        if abs(te - btk) <= hm_main:
            w_cov_main += 1
        if abs(te - btk) <= hm_ctrl:
            w_cov_ctrl += 1
        if jd_2027_s <= te < jd_2028_s:
            if abs(dh) < min_abs_h:
                min_abs_h = abs(dh)
            m_min = (abs(dh) - 1.35) * 60
            print(
                f"ORBIT n={n} | emit={jd_to_utc_str(te)} | culm_k={bk} ({jd_to_utc_str(btk)}) | dt={dh:+.4f}h | margin135={m_min:+.2f}m"
            )
    print(
        "WITNESS_COV_MAIN:",
        w_cov_main,
        "WITNESS_COV_CTRL:",
        w_cov_ctrl,
        "MIN_ABS_DT_H:",
        f"{min_abs_h:.6f}",
    )


if __name__ == "__main__":
    main()
