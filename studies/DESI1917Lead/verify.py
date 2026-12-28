from decimal import Decimal, getcontext
from fractions import Fraction
import itertools

getcontext().prec = 60

AW = {
    'H': Fraction('1.008'),
    'Sr': Fraction('87.62'),
    'Ba': Fraction('137.327'),
    'La': Fraction('138.90547'),
    'Eu': Fraction('151.964'),
    'Pb': Fraction('207.2'),
}

RAW_YIELDS = [
    (1, 1, '1e-3', '9.85e-14', '1.16e-14', '3.21e-16', '2.93e-17', '6.74e-17'),
    (2, 3, '1e-4', '4.65e-11', '1.44e-10', '6.40e-12', '2.96e-13', '3.09e-10'),
    (3, 2, '1e-4', '1.69e-11', '5.91e-11', '2.72e-12', '1.26e-13', '1.09e-10'),
    (4, 1, '1e-4', '6.42e-12', '1.85e-11', '8.17e-13', '3.37e-14', '1.67e-11'),
    (5, 1, '5e-5', '5.12e-12', '1.39e-11', '6.08e-13', '2.35e-14', '1.02e-11'),
    (6, 1, '1e-5', '5.80e-13', '2.70e-13', '8.76e-15', '1.96e-16', '1.45e-14'),
    (7, 1, '1e-6', '1.82e-14', '2.63e-15', '1.71e-16', '2.51e-17', '0'),
]

def f2d(frac):
    return Decimal(frac.numerator) / Decimal(frac.denominator)

def pow10(x):
    return (Decimal(x) * Decimal(10).ln()).exp()

def log10_d(x):
    return Decimal(x).log10()

def build_rows():
    out = {}
    for idx, pulses, mp_s, sr, ba, la, eu, pb in RAW_YIELDS:
        r = {
            'id': idx,
            'pulses': pulses,
            'Mp': Fraction(mp_s),
            'm_Sr': Fraction(sr),
            'm_Ba': Fraction(ba),
            'm_La': Fraction(la),
            'm_Eu': Fraction(eu),
            'm_Pb': Fraction(pb),
        }
        for el in ('Sr', 'Ba', 'La', 'Eu', 'Pb'):
            r['n_' + el] = r['m_' + el] / AW[el]
        r['s'] = r['n_Sr'] / r['n_Ba']
        r['p'] = r['n_Pb'] / r['n_Ba']
        out[idx] = r
    return out

def max_mh_no_ext_sr(rows, asr_lo_s, asr_hi_s, aba_lo_s, aba_hi_s):
    ysr_b = [pow10(Decimal(asr_lo_s) - 12), pow10(Decimal(asr_hi_s) - 12)]
    yba_b = [pow10(Decimal(aba_lo_s) - 12), pow10(Decimal(aba_hi_s) - 12)]
    eps = Decimal('1e-48')
    best_mh = Decimal('-1')
    best_info = None
    for i in range(1, 8):
        nb, ns = f2d(rows[i]['n_Ba']), f2d(rows[i]['n_Sr'])
        nh_lo = max(nb / yba_b[1], ns / ysr_b[1])
        nh_hi = min(nb / yba_b[0], ns / ysr_b[0])
        if nh_lo <= nh_hi + eps:
            mh = f2d(AW['H']) * nh_hi
            if mh > best_mh:
                best_mh = mh
                best_info = ((i,), (Decimal(1),))
    for i, j in itertools.combinations(range(1, 8), 2):
        nbi, nsi = f2d(rows[i]['n_Ba']), f2d(rows[i]['n_Sr'])
        nbj, nsj = f2d(rows[j]['n_Ba']), f2d(rows[j]['n_Sr'])
        for yba in yba_b:
            for ysr in ysr_b:
                r_tar = ysr / yba
                den = (r_tar * nbi - nsi) - (r_tar * nbj - nsj)
                if abs(den) > eps:
                    ai = -(r_tar * nbj - nsj) / den
                    aj = Decimal(1) - ai
                    if ai >= -eps and aj >= -eps:
                        ai_c, aj_c = max(Decimal(0), ai), max(Decimal(0), aj)
                        nb_m = ai_c * nbi + aj_c * nbj
                        ns_m = ai_c * nsi + aj_c * nsj
                        nh = nb_m / yba
                        if ysr_b[0] - eps <= ns_m / nh <= ysr_b[1] + eps:
                            mh = f2d(AW['H']) * nh
                            if mh > best_mh:
                                best_mh = mh
                                best_info = ((i, j), (ai_c, aj_c))
    return best_mh, best_info

def main():
    rows = build_rows()
    print('=== 1. EXACT RATIONAL PARTICLE RATIOS (N_Sr/N_Ba, N_Pb/N_Ba) ===')
    for i in range(1, 8):
        r = rows[i]
        print(f"Row {i}: s={r['s']} ({f2d(r['s']):.10f}), p={r['p']} ({f2d(r['p']):.10f})")

    hull = [3, 4, 5, 6, 7]
    print('\n=== 2. EXACT DUAL CERTIFICATES FOR LOWER ENVELOPE ===')
    for k in range(len(hull) - 1):
        a, b = hull[k], hull[k + 1]
        sa, pa = rows[a]['s'], rows[a]['p']
        sb, pb = rows[b]['s'], rows[b]['p']
        lam = (pa - pb) / (sb - sa)
        mu = pa + lam * sa
        for i in range(1, 8):
            if rows[i]['p'] - (mu - lam * rows[i]['s']) < 0:
                raise AssertionError('Dual feasibility failed')
        print(f'Segment ({a},{b}): mu={mu} ({f2d(mu):.10f}), lam={lam} ({f2d(lam):.10f}) VERIFIED')

    y_ba_b = [pow10(Decimal('-0.76') - 12), pow10(Decimal('-0.46') - 12)]
    y_sr_b = [pow10(Decimal('-0.70') - 12), pow10(Decimal('-0.44') - 12)]
    eps = Decimal('1e-48')
    verts = []
    for bi, yba in enumerate(y_ba_b):
        aba = Decimal('-0.76') if bi == 0 else Decimal('-0.46')
        for si, ysr in enumerate(y_sr_b):
            asr = Decimal('-0.70') if si == 0 else Decimal('-0.44')
            for i in range(1, 8):
                ui = yba / f2d(rows[i]['n_Ba'])
                uext = ysr - ui * f2d(rows[i]['n_Sr'])
                if uext >= -eps:
                    uv = {i: ui}
                    ypb = ui * f2d(rows[i]['n_Pb'])
                    apb = Decimal(12) + log10_d(ypb) if ypb > 0 else Decimal('-Infinity')
                    verts.append(('C1+ext', asr, aba, (i,), apb, uv, max(Decimal(0), uext), yba, ysr))
            for i, j in itertools.combinations(range(1, 8), 2):
                det = rows[i]['n_Ba'] * rows[j]['n_Sr'] - rows[j]['n_Ba'] * rows[i]['n_Sr']
                if det != 0:
                    dm = f2d(det)
                    ui = (yba * f2d(rows[j]['n_Sr']) - f2d(rows[j]['n_Ba']) * ysr) / dm
                    uj = (f2d(rows[i]['n_Ba']) * ysr - yba * f2d(rows[i]['n_Sr'])) / dm
                    if ui >= -eps and uj >= -eps:
                        ui_c, uj_c = max(Decimal(0), ui), max(Decimal(0), uj)
                        uv = {i: ui_c, j: uj_c}
                        ypb = ui_c * f2d(rows[i]['n_Pb']) + uj_c * f2d(rows[j]['n_Pb'])
                        apb = Decimal(12) + log10_d(ypb) if ypb > 0 else Decimal('-Infinity')
                        verts.append(('C2', asr, aba, (i, j), apb, uv, Decimal(0), yba, ysr))
    for i in range(1, 8):
        s_val = f2d(rows[i]['s'])
        for bi, yba in enumerate(y_ba_b):
            aba = Decimal('-0.76') if bi == 0 else Decimal('-0.46')
            ysr = s_val * yba
            if y_sr_b[0] - eps <= ysr <= y_sr_b[1] + eps:
                asr = Decimal(12) + log10_d(ysr)
                ui = yba / f2d(rows[i]['n_Ba'])
                ypb = ui * f2d(rows[i]['n_Pb'])
                apb = Decimal(12) + log10_d(ypb) if ypb > 0 else Decimal('-Infinity')
                verts.append(('E_Ba', asr, aba, (i,), apb, {i: ui}, Decimal(0), yba, ysr))
        for si, ysr in enumerate(y_sr_b):
            asr = Decimal('-0.70') if si == 0 else Decimal('-0.44')
            yba = ysr / s_val
            if y_ba_b[0] - eps <= yba <= y_ba_b[1] + eps:
                aba = Decimal(12) + log10_d(yba)
                ui = yba / f2d(rows[i]['n_Ba'])
                ypb = ui * f2d(rows[i]['n_Pb'])
                apb = Decimal(12) + log10_d(ypb) if ypb > 0 else Decimal('-Infinity')
                verts.append(('E_Sr', asr, aba, (i,), apb, {i: ui}, Decimal(0), yba, ysr))

    verts.sort(key=lambda x: x[4])
    vmin = verts[0]
    vmax = verts[-1]
    s5, p5 = rows[5]['s'], rows[5]['p']
    s6, p6 = rows[6]['s'], rows[6]['p']
    lam56 = (p5 - p6) / (s6 - s5)
    mu56 = p5 + lam56 * s5
    dual_min = Decimal('-0.76') + log10_d(f2d(mu56) - f2d(lam56) * pow10(Decimal('0.32')))
    print('\n=== 3. MAIN HYPOTHESIS VERTEX ENUMERATION & DUAL MATCH ===')
    print(f'Total 10D polytope vertices enumerated: {len(verts)}')
    print(f'Primal min A(Pb): {vmin[4]:.12f} at A(Sr)={vmin[1]:.2f}, A(Ba)={vmin[2]:.2f}, rows={vmin[3]}')
    print(f'Dual   min A(Pb): {dual_min:.12f} (gap = {abs(vmin[4] - dual_min):.2e})')
    print(f'Max    A(Pb)    : {vmax[4]:.12f}')
    verdict = 'SUPPORTED' if vmin[4] > Decimal('-1.50') else 'REFUTED'
    print(f'Primary Hypothesis Verdict (min A(Pb) > -1.50): {verdict}')
    u5_opt, u6_opt = vmin[5][5], vmin[5][6]
    th5 = u5_opt * f2d(rows[5]['n_Ba']) / vmin[7]
    th6 = u6_opt * f2d(rows[6]['n_Ba']) / vmin[7]
    nh_1m = Decimal(1) / f2d(AW['H'])
    a5_1m, a6_1m = u5_opt * nh_1m, u6_opt * nh_1m
    mh_opt = Decimal(1) / (a5_1m + a6_1m)
    print(f'Witness Ba shares: theta_5={th5:.12f}, theta_6={th6:.12f}')
    print(f'Witness events per 1 Msun H: alpha_5={a5_1m:.12f}, alpha_6={a6_1m:.12f} (unit-event M_H={mh_opt:.12f} Msun)')

    la_opt = Decimal(12) + log10_d(sum(u * f2d(rows[k]['n_La']) for k, u in vmin[5].items()))
    eu_opt = Decimal(12) + log10_d(sum(u * f2d(rows[k]['n_Eu']) for k, u in vmin[5].items()))
    la_vals = [Decimal(12) + log10_d(sum(u * f2d(rows[k]['n_La']) for k, u in v[5].items())) for v in verts]
    eu_vals = [Decimal(12) + log10_d(sum(u * f2d(rows[k]['n_Eu']) for k, u in v[5].items())) for v in verts]
    print(f'Diagnostic A(La): witness={la_opt:.8f}, range=({min(la_vals):.8f}, {max(la_vals):.8f}) vs limit < -0.67')
    print(f'Diagnostic A(Eu): witness={eu_opt:.8f}, range=({min(eu_vals):.8f}, {max(eu_vals):.8f}) vs limit < -0.87')

    print('\n=== 4. MAXIMUM PROGENITOR Ba FRACTION f(L) & SENSITIVITY ===')
    hull_rev = [7, 6, 5, 4, 3]
    dual_pairs = []
    for k in range(len(hull_rev) - 1):
        a, b = hull_rev[k], hull_rev[k + 1]
        sa, pa = rows[a]['s'], rows[a]['p']
        sb, pb = rows[b]['s'], rows[b]['p']
        det = sa * pb - sb * pa
        alp = (pb - pa) / det
        bet = (sa - sb) / det
        for i in range(1, 8):
            if alp * rows[i]['s'] + bet * rows[i]['p'] < 1:
                raise AssertionError('f(L) dual failed')
        dual_pairs.append((a, b, alp, bet))
        print(f'f(L) basis ({a},{b}): alpha={alp} ({f2d(alp):.10f}), beta={bet} ({f2d(bet):.10f}) VERIFIED')

    lc1_1s = Decimal('-0.44') + log10_d(f2d(rows[6]['p'] / rows[6]['s']))
    fc1_1s = pow10(Decimal('0.32')) / f2d(rows[6]['s'])
    print(f'Main 1-sigma breakpoint L_c1={lc1_1s:.10f}, f(L_c1)={fc1_1s:.10f}')

    regimes = [
        ('1-sigma (MAIN)', '-0.44', '-0.76'),
        ('Center', '-0.57', '-0.61'),
        ('2-sigma', '-0.31', '-0.91'),
        ('Sr NLTE +0.15 (1-sigma)', '-0.29', '-0.76'),
        ('Sr NLTE +0.15 (Center)', '-0.42', '-0.61'),
        ('Ba +0.20 (1-sigma)', '-0.44', '-0.56'),
        ('Ba +0.20 (Center)', '-0.57', '-0.41'),
        ('Ba -0.20 (1-sigma)', '-0.44', '-0.96'),
        ('Ba -0.20 (Center)', '-0.57', '-0.81'),
    ]
    for label, asr_s, aba_s in regimes:
        asr_d, aba_d = Decimal(asr_s), Decimal(aba_s)
        r_cap = pow10(asr_d - aba_d)
        f_zero = min(Decimal(1), r_cap / f2d(rows[7]['s']))
        ths = {}
        for ft_s in ('1.0', '0.9', '0.5'):
            ft = Decimal(ft_s)
            if ft <= f_zero:
                ths[ft_s] = '-inf'
            elif ft > r_cap / f2d(rows[3]['s']):
                ths[ft_s] = 'INFEASIBLE'
            else:
                for a, b, alp, bet in dual_pairs:
                    ga = r_cap / f2d(rows[a]['s'])
                    gb = r_cap / f2d(rows[b]['s'])
                    if ga <= ft <= gb + eps:
                        p_req = (ft - f2d(alp) * r_cap) / f2d(bet)
                        ths[ft_s] = f'{aba_d + log10_d(p_req):.8f}'
                        break
        st = 'SUPPORTED' if ths['1.0'] not in ('-inf', 'INFEASIBLE') and Decimal(ths['1.0']) > Decimal('-1.50') else 'REFUTED'
        print(f"{label:24s} ; f(-inf)={f_zero:.6f} ; L100={ths['1.0']:>11s} ; L90={ths['0.9']:>11s} ; L50={ths['0.5']:>11s} ; {st}")

    a65, b65 = dual_pairs[1][2], dual_pairs[1][3]
    f_m15 = f2d(a65) * pow10(Decimal('0.32')) + f2d(b65) * pow10(Decimal('-1.50') - Decimal('-0.76'))
    print(f'Main 1-sigma f(L=-1.50) = {f_m15:.10f}')

    print('\n=== 5. CRITICAL FLIP POINTS & SELECTIVE Pb LOSS ===')
    t_pb = pow10(Decimal('-1.50'))
    asr_flip = log10_d((f2d(mu56) * pow10(Decimal('-0.76')) - t_pb) / f2d(lam56))
    aba_flip = log10_d((t_pb + f2d(lam56) * pow10(Decimal('-0.44'))) / f2d(mu56))
    lo_k, hi_k = Decimal('1.0'), Decimal('1.5')
    for _ in range(160):
        mid = (lo_k + hi_k) / 2
        asr_m = Decimal('-0.57') + Decimal('0.13') * mid
        aba_m = Decimal('-0.61') - Decimal('0.15') * mid
        val = f2d(mu56) * pow10(aba_m) - f2d(lam56) * pow10(asr_m)
        if val > t_pb:
            lo_k = mid
        else:
            hi_k = mid
    k_star = (lo_k + hi_k) / 2
    loss_1s = vmin[4] - Decimal('-1.50')
    eta_1s = pow10(-loss_1s)
    c_min = Decimal('-0.61') + log10_d(f2d(mu56) - f2d(lam56) * pow10(Decimal('0.04')))
    loss_c = c_min - Decimal('-1.50')
    eta_c = pow10(-loss_c)
    print(f'1-sigma pure Sr shift to flip: +{asr_flip - Decimal("-0.44"):.10f} dex (aSr_max={asr_flip:.10f})')
    print(f'1-sigma pure Ba shift to flip: {aba_flip - Decimal("-0.76"):.10f} dex (aBa_min={aba_flip:.10f})')
    print(f'Uniform error multiplier k_star: {k_star:.10f} sigma')
    print(f'Infeasibility boundary log10(s_3): {log10_d(f2d(rows[3]["s"])):.10f}')
    print(f'Selective Pb loss (1-sigma): {loss_1s:.10f} dex (loss >= {(Decimal(1) - eta_1s) * 100:.6f}%)')
    print(f'Selective Pb loss (Center) : {loss_c:.10f} dex (loss >= {(Decimal(1) - eta_c) * 100:.6f}%)')

    print('\n=== 6. STRICT UPPER BOUND ON MIXED HYDROGEN MASS M_H PER UNIT EVENT ===')
    mh_a_1s = f2d(AW['H']) * f2d(rows[2]['n_Ba']) / pow10(Decimal('-0.76') - 12)
    mh_a_c = f2d(AW['H']) * f2d(rows[2]['n_Ba']) / pow10(Decimal('-0.61') - 12)
    xh_magg = (Decimal(4) / Decimal('1.22') - Decimal(1)) / Decimal(3)
    mh_b_1s, info_b_1s = max_mh_no_ext_sr(rows, '-0.70', '-0.44', '-0.76', '-0.46')
    mh_b_c, info_b_c = max_mh_no_ext_sr(rows, '-0.57', '-0.57', '-0.61', '-0.61')
    print(f'Convention A (ext Sr >= 0) max M_H: 1-sigma={mh_a_1s:.10f} Msun, center={mh_a_c:.10f} Msun (Row 2)')
    print(f'Total gas M_gas (1-sigma): X_H=0.75 -> {mh_a_1s / Decimal("0.75"):.10f} Msun; mu=1.22 -> {mh_a_1s / xh_magg:.10f} Msun')
    print(f'Convention B (no ext Sr)   max M_H: 1-sigma={mh_b_1s:.10f} Msun, rows={info_b_1s[0]} ; center={mh_b_c:.10f} Msun, rows={info_b_c[0]}')
    for i in range(1, 8):
        mhi = f2d(AW['H']) * f2d(rows[i]['n_Ba']) / pow10(Decimal('-0.76') - 12)
        print(f'  Single-event Row {i} M_H(A_Ba=-0.76) = {mhi:.10f} Msun')

if __name__ == '__main__':
    main()
