# Standalone verification for Research JA01 / 01 (Python 3 standard library only)
import math
from decimal import Decimal
# Fixed physical constants and unit conversions
MPC_KM = 3.0856775814913673e19
JULIAN_YEAR_S = 31557600.0
GYR_S = JULIAN_YEAR_S * 1.0e9
H100_INV_GYR = (MPC_KM / 100.0) / GYR_S
COEFF_GYR = (2.0 / 3.0) * H100_INV_GYR
# Verbatim 21-galaxy dataset from arXiv:2612.18530 Appendix A Table 1 (p. 4)
RAW_TABLE = [
    'C-11184 6.68+0.05 -0.08 9 3.5 -0.22+1.23 -0.73 0.27+0.77 -1.01',
    'C-13050 5.62 8 17.8 0.64+0.38 -0.55 0.08+0.96 -2.38',
    'C-14924 8.35 9 13.7 0.75+0.28 -0.91 0.62+0.42 -0.74',
    'C-16624 8.56+0.56 -0.45 6 5.6 -0.01+1.00 -0.83 -0.06+1.06 -2.24',
    'C-28984 7.09 7 5.2 0.49+0.52 -0.61 0.15+0.89 -1.20',
    'C-35300 7.77 7 6.8 0.46+0.55 -0.60 -0.12+1.13 -2.18',
    'C-38094 6.98 9 12.6 0.52+0.51 -0.93 -0.18+1.02 -0.51',
    'C-39575 7.99 7 10.5 0.20+0.80 -1.13 -0.18+1.15 -2.12',
    'J-0165305 7.36+0.12 -0.19 13 48.6 -0.12+1.08 -0.84 -0.07+1.11 -2.23',
    'J-0204022 6.99+0.44 -0.15 20 35.8 -0.08+1.06 -0.82 -0.72+1.67 -1.59',
    'J-0210600 6.31 26 101.9 0.49+0.52 -0.46 0.11+0.93 -2.41',
    'J-0211388 8.38 20 37.4 0.79+0.24 -0.52 0.63+0.41 -2.93',
    'J-0214552 5.67+0.36 -0.08 22 35.6 0.43+0.59 -0.88 -1.60+2.64 -0.70',
    'J-1001830 6.67 13 12.0 -0.14+1.12 -0.81 -0.31+1.29 -1.99',
    'J-1004685 7.42 14 9.4 0.55+0.48 -0.52 -0.35+1.38 -0.73',
    'J-1010260 8.28 13 15.7 0.16+0.85 -3.10 0.37+0.68 -2.67',
    'J-1010816 6.76 16 19.1 0.40+0.61 -0.54 0.40+0.59 -0.64',
    'J-1032447 7.09 15 26.4 0.29+0.61 -0.36 0.12+0.92 -2.42',
    'J-1042550 7.21+0.32 -0.13 10 20.2 -0.18+1.14 -0.50 0.11+0.93 -2.41',
    'J-1043804 5.71+0.36 -0.12 13 53.9 0.56+0.44 -1.04 -0.66+1.43 -1.64',
    'J-1050323 6.90+0.03 -0.05 13 17.5 0.08+0.92 -0.50 0.98+0.06 -0.39',
]
def half_ulp(num_str):
    d = Decimal(num_str)
    return Decimal('0.5') * (Decimal(10) ** d.as_tuple().exponent)
def t_max_gyr(z_val, omega_val):
    return COEFF_GYR / (math.sqrt(omega_val) * ((1.0 + z_val) ** 1.5))
def omega_crit(z_val, t_low_gyr):
    return (COEFF_GYR / (t_low_gyr * ((1.0 + z_val) ** 1.5))) ** 2
def parse_rows():
    out = []
    for line in RAW_TABLE:
        p = line.split()
        gid = p[0]
        if '+' in p[1]:
            zn_s, zu_s = p[1].split('+')
            zd_s = p[2].lstrip('-')
            idx = 3
            has_z_err = True
        else:
            zn_s, zu_s, zd_s = p[1], '0', '0'
            idx = 2
            has_z_err = False
        n_phot = int(p[idx])
        chi2 = float(p[idx + 1])
        cc_s, cu_s = p[idx + 2].split('+')
        cd_s = p[idx + 3].lstrip('-')
        lc_s, lu_s = p[idx + 4].split('+')
        ld_s = p[idx + 5].lstrip('-')
        z_use_d = Decimal(zn_s) - (Decimal(zd_s) if has_z_err else Decimal(0))
        dz_d = half_ulp(zn_s) + (half_ulp(zd_s) if has_z_err else Decimal(0))
        c_low_d = Decimal(cc_s) - Decimal(cd_s)
        dc_d = half_ulp(cc_s) + half_ulp(cd_s)
        l_low_d = Decimal(lc_s) - Decimal(ld_s)
        dl_d = half_ulp(lc_s) + half_ulp(ld_s)
        out.append({
            'id': gid,
            'has_z_err': has_z_err,
            'z_nom': float(Decimal(zn_s)),
            'z_use': float(z_use_d),
            'z_lo': float(z_use_d - dz_d),
            'z_hi': float(z_use_d + dz_d),
            'n_phot': n_phot,
            'chi2': chi2,
            'c_log_low': float(c_low_d),
            'c_log_lo': float(c_low_d - dc_d),
            'c_log_hi': float(c_low_d + dc_d),
            'l_log_low': float(l_low_d),
            'l_log_lo': float(l_low_d - dl_d),
            'l_log_hi': float(l_low_d + dl_d),
        })
    return out
def eval_density(rows, wb):
    res = {'nom': ([], [], []), 'hard': ([], [], []), 'easy': ([], [], []), 'ties': 0}
    for r in rows:
        tc0 = 10.0 ** r['c_log_low']
        tl0 = 10.0 ** r['l_log_low']
        tm0 = t_max_gyr(r['z_use'], wb)
        tc_lo, tc_hi = 10.0 ** r['c_log_lo'], 10.0 ** r['c_log_hi']
        tl_lo, tl_hi = 10.0 ** r['l_log_lo'], 10.0 ** r['l_log_hi']
        tm_hi = t_max_gyr(r['z_lo'], wb)
        tm_lo = t_max_gyr(r['z_hi'], wb)
        pairs = [(tc0, tm0), (tl0, tm0), (tc_lo, tm_hi), (tl_lo, tm_hi), (tc_hi, tm_lo), (tl_hi, tm_lo)]
        for t_val, tm_val in pairs:
            if abs(t_val - tm_val) <= 1.0e-15:
                res['ties'] += 1
        modes = [('nom', tc0, tl0, tm0), ('hard', tc_lo, tl_lo, tm_hi), ('easy', tc_hi, tl_hi, tm_lo)]
        for mode, tc, tl, tm in modes:
            bc = tc > tm
            bl = tl > tm
            if bc:
                res[mode][0].append(r['id'])
            if bl:
                res[mode][1].append(r['id'])
            if bc and bl:
                res[mode][2].append(r['id'])
    return res
def main():
    rows = parse_rows()
    print(f'CONSTANTS: H100_INV_GYR={H100_INV_GYR:.12f} COEFF_GYR={COEFF_GYR:.12f}')
    print('--- 21-GALAXY DUAL-FIT TABLE AT OMEGA_B = 0.020 ---')
    hdr = (
        'ID         z_use  N  chi2   t_max_020  '
        't_low_C    w_crit_C   w_min_C    w_max_C    w_adv_C    C_gt  '
        't_low_L    w_crit_L     w_min_L      w_max_L      w_adv_L      L_gt'
    )
    print(hdr)
    for r in rows:
        tm = t_max_gyr(r['z_use'], 0.020)
        tc0 = 10.0 ** r['c_log_low']
        tl0 = 10.0 ** r['l_log_low']
        wc0 = omega_crit(r['z_use'], tc0)
        wc_min = omega_crit(r['z_hi'], 10.0 ** r['c_log_hi'])
        wc_max = omega_crit(r['z_lo'], 10.0 ** r['c_log_lo'])
        wc_adv = wc_max if tc0 > tm else wc_min
        wl0 = omega_crit(r['z_use'], tl0)
        wl_min = omega_crit(r['z_hi'], 10.0 ** r['l_log_hi'])
        wl_max = omega_crit(r['z_lo'], 10.0 ** r['l_log_lo'])
        wl_adv = wl_max if tl0 > tm else wl_min
        print(
            f"{r['id']:10s} {r['z_use']:5.2f} {r['n_phot']:2d} {r['chi2']:5.1f} {tm:9.6f}  "
            f"{tc0:9.6f} {wc0:10.6f} {wc_min:10.6f} {wc_max:10.6f} {wc_adv:10.6f} {str(tc0 > tm):5s} "
            f"{tl0:9.6f} {wl0:12.6f} {wl_min:12.6f} {wl_max:12.6f} {wl_adv:12.6f} {str(tl0 > tm):5s}"
        )
    print('--- BENCHMARK DENSITIES & +-0.5 ULP ROUNDING AUDIT ---')
    for wb in [0.018, 0.020, 0.0224, 0.143]:
        ev = eval_density(rows, wb)
        print(f'OMEGA={wb:.4f} TIES={ev["ties"]}')
        for mode in ['nom', 'hard', 'easy']:
            c_s, l_s, b_s = ev[mode]
            print(f'  {mode:4s}: CIGALE={c_s}({len(c_s)}) L26={l_s}({len(l_s)}) BOTH={b_s}({len(b_s)})')
    print('--- THRESHOLDS & EARLY-EPOCH PRIOR TIME (OMEGA_B = 0.020) ---')
    for r in rows:
        tm = t_max_gyr(r['z_use'], 0.020)
        tc0 = 10.0 ** r['c_log_low']
        tl0 = 10.0 ** r['l_log_low']
        for tag, t_low, log_low in [('CIGALE', tc0, r['c_log_low']), ('L26', tl0, r['l_log_low'])]:
            if t_low > tm:
                dt = t_low - tm
                dlog = log_low - math.log10(tm)
                z_th = (COEFF_GYR / (math.sqrt(0.020) * t_low)) ** (2.0 / 3.0) - 1.0
                dz_th = z_th - r['z_use']
                dt_20 = dt + t_max_gyr(20.0, 0.020)
                dt_1100 = dt + t_max_gyr(1100.0, 0.020)
                dt_bbn = dt + t_max_gyr(1.0e8, 0.020)
                print(
                    f"{r['id']} ({tag}): t_thresh<={tm:.6f} Gyr (log10<={math.log10(tm):.6f}), "
                    f"shift_dt>={dt:.6f} Gyr, shift_dlog10>={dlog:.6f} dex, "
                    f"z_thresh<={z_th:.6f} (dz<={dz_th:.6f}), "
                    f"dt_early(z20)>={dt_20:.6f}, dt_early(z1100)>={dt_1100:.6f}, dt_early(z1e8)>={dt_bbn:.6f} Gyr"
                )
    ev020 = eval_density(rows, 0.020)
    same_sets = (ev020['nom'] == ev020['hard'] == ev020['easy']) and (ev020['ties'] == 0)
    c_n, l_n, b_n = ev020['nom']
    any_single = (len(c_n) + len(l_n)) > 0
    no_both = len(b_n) == 0
    if not same_sets:
        verdict = 'UNRESOLVED'
    elif any_single and no_both:
        verdict = 'SUPPORTED'
    else:
        verdict = 'REFUTED'
    print(f'VERDICT: {verdict}')
if __name__ == '__main__':
    main()
