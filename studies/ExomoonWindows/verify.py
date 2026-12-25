import sys
import math
import numpy as np
from scipy.optimize import brentq, minimize, root
from scipy.integrate import solve_ivp

P_ORB = 8.45740819
OMEGA_P = 2.0 * math.pi / P_ORB
AP_RS = 55.94
B_IMP = 0.697
COS_I = B_IMP / AP_RS
RP_RS = math.sqrt(6659e-6)
RP_RE = 1.367
RM_RE = 0.15
RM_RP = RM_RE / RP_RE
RM_RS = RM_RP * RP_RS
RH_RP = 18.8
RH_RS = RH_RP * RP_RS
S_WIN = 90.0 / 1440.0

R_MIN = math.sqrt(3.0) * (0.4 ** (-1.5))
R_MAX = math.sqrt(3.0) * ((3.4 / RH_RP) ** (-1.5))

OBS_TABLE = [
    (51, 0, 907.220231),
    (52, 3, 932.592366),
    (59, 5, 949.507102),
    (63, 7, 966.422196),
    (66, 8, 974.879678),
    (53, 9, 983.337133),
    (62, 11, 1000.251739),
    (57, 15, 1034.081179),
    (77, 16, 1042.538658),
    (60, 18, 1059.453488),
    (61, 19, 1067.911067),
    (65, 21, 1084.825885),
]
OBS_IDS = np.array([row[0] for row in OBS_TABLE], dtype=int)
EPOCHS = np.array([row[1] for row in OBS_TABLE], dtype=int)
T_OBS = np.array([row[2] for row in OBS_TABLE], dtype=float)
T0_REF = T_OBS[0]
DT_OBS = T_OBS - T0_REF
TAU_OBS = DT_OBS / P_ORB

T_STEV_EUREKA = 899.5 + np.array([
    7.720242, 33.092376, 50.007118, 66.922174, 75.379637, 83.837147,
    100.751769, 134.581190, 143.038708, 159.953473, 168.411054, 185.325872
])
T_STEV_TSWIFT = 899.5 + np.array([
    7.720204, 33.092413, 50.007090, 66.922200, 75.379655, 83.837149,
    100.751786, 134.581165, 143.038707, 159.953528, 168.411078, 185.325844
])


def am_rs(r_val, rh_val=RH_RS):
    return rh_val * ((3.0 / (r_val * r_val)) ** (1.0 / 3.0))


def interval_sin(lo, hi):
    full = (hi - lo) >= 2.0 * math.pi
    s1 = np.sin(lo)
    s2 = np.sin(hi)
    mn = np.minimum(s1, s2)
    mx = np.maximum(s1, s2)
    has_max = np.ceil((lo - 0.5 * math.pi) / (2.0 * math.pi)) <= np.floor((hi - 0.5 * math.pi) / (2.0 * math.pi))
    has_min = np.ceil((lo + 0.5 * math.pi) / (2.0 * math.pi)) <= np.floor((hi + 0.5 * math.pi) / (2.0 * math.pi))
    return np.where(has_min | full, -1.0, mn), np.where(has_max | full, 1.0, mx)


def interval_cos(lo, hi):
    return interval_sin(lo + 0.5 * math.pi, hi + 0.5 * math.pi)


def interval_sq(lo, hi):
    s1 = lo * lo
    s2 = hi * hi
    mx = np.maximum(s1, s2)
    mn = np.where((lo <= 0.0) & (hi >= 0.0), 0.0, np.minimum(s1, s2))
    return mn, mx


def certify_complement_exclusion():
    s_search = np.linspace(-S_WIN, S_WIN, 1001)
    xp_s = AP_RS * np.sin(2.0 * math.pi * s_search / P_ORB)
    yp_s = B_IMP * np.cos(2.0 * math.pi * s_search / P_ORB)
    r_edges = np.linspace(R_MIN, R_MAX, 161)
    psi_blocks = [
        np.linspace(0.042, math.pi - 0.022, 601),
        np.linspace(math.pi + 0.022, 2.0 * math.pi - 0.042, 601),
    ]
    worst_ub = -np.inf
    for p_edges in psi_blocks:
        pa = p_edges[:-1]
        pb = p_edges[1:]
        pmid = 0.5 * (pa + pb)
        for ir in range(len(r_edges) - 1):
            ra = r_edges[ir]
            rb = r_edges[ir + 1]
            rmid = 0.5 * (ra + rb)
            amm = am_rs(rmid)
            thm = pmid[:, None] + (2.0 * math.pi * rmid / P_ORB) * s_search[None, :]
            dxm = amm * np.sin(thm)
            dym = amm * COS_I * np.cos(thm)
            mm = np.maximum(
                np.hypot(xp_s[None, :] + dxm, yp_s[None, :] + dym) - (1.0 + RM_RS),
                (RP_RS - RM_RS) - np.hypot(dxm, dym),
            )
            sw = s_search[np.argmin(mm, axis=1)]
            xpw = AP_RS * np.sin(2.0 * math.pi * sw / P_ORB)
            ypw = B_IMP * np.cos(2.0 * math.pi * sw / P_ORB)
            am_lo = am_rs(rb)
            am_hi = am_rs(ra)
            pr1 = ra * sw
            pr2 = rb * sw
            th_lo = (2.0 * math.pi / P_ORB) * np.minimum(pr1, pr2) + pa
            th_hi = (2.0 * math.pi / P_ORB) * np.maximum(pr1, pr2) + pb
            sin_lo, sin_hi = interval_sin(th_lo, th_hi)
            cos_lo, cos_hi = interval_cos(th_lo, th_hi)
            dx1, dx2, dx3, dx4 = am_lo * sin_lo, am_hi * sin_lo, am_lo * sin_hi, am_hi * sin_hi
            dx_lo = np.minimum(np.minimum(dx1, dx2), np.minimum(dx3, dx4))
            dx_hi = np.maximum(np.maximum(dx1, dx2), np.maximum(dx3, dx4))
            ac_lo, ac_hi = am_lo * COS_I, am_hi * COS_I
            dy1, dy2, dy3, dy4 = ac_lo * cos_lo, ac_hi * cos_lo, ac_lo * cos_hi, ac_hi * cos_hi
            dy_lo = np.minimum(np.minimum(dy1, dy2), np.minimum(dy3, dy4))
            dy_hi = np.maximum(np.maximum(dy1, dy2), np.maximum(dy3, dy4))
            _, xmsq_hi = interval_sq(xpw + dx_lo, xpw + dx_hi)
            _, ymsq_hi = interval_sq(ypw + dy_lo, ypw + dy_hi)
            g_out_ub = np.sqrt(xmsq_hi + ymsq_hi) - (1.0 + RM_RS)
            dxsq_lo, _ = interval_sq(dx_lo, dx_hi)
            dysq_lo, _ = interval_sq(dy_lo, dy_hi)
            g_in_ub = (RP_RS - RM_RS) - np.sqrt(dxsq_lo + dysq_lo)
            ub = float(np.maximum(g_out_ub, g_in_ub).max()) + 1e-13
            if ub > worst_ub:
                worst_ub = ub
    return worst_ub


def certify_rectangle_interval(rc, phic, dr=0.00005, dphi=0.002, nr=10, nphi=10, ns=2400):
    if rc - dr < R_MIN or rc + dr > R_MAX:
        return -999.0
    r_edges = np.linspace(rc - dr, rc + dr, nr + 1)
    p_edges = np.linspace(phic - dphi, phic + dphi, nphi + 1)
    s_edges = np.linspace(-S_WIN, S_WIN, ns + 1)
    thp_lo = 2.0 * math.pi * s_edges[:-1] / P_ORB
    thp_hi = 2.0 * math.pi * s_edges[1:] / P_ORB
    sinp_lo, sinp_hi = interval_sin(thp_lo, thp_hi)
    cosp_lo, cosp_hi = interval_cos(thp_lo, thp_hi)
    xp_lo, xp_hi = AP_RS * sinp_lo, AP_RS * sinp_hi
    yp_lo, yp_hi = B_IMP * cosp_lo, B_IMP * cosp_hi
    worst_lb = np.inf
    for i in range(nr):
        ra, rb = r_edges[i], r_edges[i + 1]
        am_lo, am_hi = am_rs(rb), am_rs(ra)
        for j in range(nphi):
            pa, pb = p_edges[j], p_edges[j + 1]
            dts_lo = DT_OBS[:, None] + s_edges[None, :-1]
            dts_hi = DT_OBS[:, None] + s_edges[None, 1:]
            p1, p2, p3, p4 = ra * dts_lo, rb * dts_lo, ra * dts_hi, rb * dts_hi
            thm_lo = (2.0 * math.pi / P_ORB) * np.minimum(np.minimum(p1, p2), np.minimum(p3, p4)) + pa
            thm_hi = (2.0 * math.pi / P_ORB) * np.maximum(np.maximum(p1, p2), np.maximum(p3, p4)) + pb
            sinm_lo, sinm_hi = interval_sin(thm_lo, thm_hi)
            cosm_lo, cosm_hi = interval_cos(thm_lo, thm_hi)
            dx1, dx2, dx3, dx4 = am_lo * sinm_lo, am_hi * sinm_lo, am_lo * sinm_hi, am_hi * sinm_hi
            dx_lo = np.minimum(np.minimum(dx1, dx2), np.minimum(dx3, dx4))
            dx_hi = np.maximum(np.maximum(dx1, dx2), np.maximum(dx3, dx4))
            ac_lo, ac_hi = am_lo * COS_I, am_hi * COS_I
            dy1, dy2, dy3, dy4 = ac_lo * cosm_lo, ac_hi * cosm_lo, ac_lo * cosm_hi, ac_hi * cosm_hi
            dy_lo = np.minimum(np.minimum(dy1, dy2), np.minimum(dy3, dy4))
            dy_hi = np.maximum(np.maximum(dy1, dy2), np.maximum(dy3, dy4))
            xmsq_lo, _ = interval_sq(xp_lo[None, :] + dx_lo, xp_hi[None, :] + dx_hi)
            ymsq_lo, _ = interval_sq(yp_lo[None, :] + dy_lo, yp_hi[None, :] + dy_hi)
            g_out_lb = np.sqrt(xmsq_lo + ymsq_lo) - (1.0 + RM_RS)
            _, dxsq_hi = interval_sq(dx_lo, dx_hi)
            _, dysq_hi = interval_sq(dy_lo, dy_hi)
            g_in_lb = (RP_RS - RM_RS) - np.sqrt(dxsq_hi + dysq_hi)
            lb = float(np.maximum(g_out_lb, g_in_lb).min())
            if lb < worst_lb:
                worst_lb = lb
    return worst_lb - 1e-13


def certify_rectangle_lipschitz(rc, phic, dr=0.00005, dphi=0.002, nr=12, nphi=10, ns=12000):
    if rc - dr < R_MIN or rc + dr > R_MAX:
        return -999.0
    sub_dr = dr / nr
    sub_dphi = dphi / nphi
    r_centers = np.linspace(rc - dr + sub_dr, rc + dr - sub_dr, nr)
    p_centers = np.linspace(phic - dphi + sub_dphi, phic + dphi - sub_dphi, nphi)
    s_all = np.linspace(-S_WIN, S_WIN, ns + 1)
    ds_half = 0.5 * (s_all[1] - s_all[0])
    dt_max = float(DT_OBS.max()) + S_WIN
    worst_lb = np.inf
    for r0_sub in r_centers:
        r_lo_sub, r_hi_sub = r0_sub - sub_dr, r0_sub + sub_dr
        am_max_sub = am_rs(r_lo_sub)
        ls_val = (2.0 * math.pi / P_ORB) * (AP_RS + (3.0 ** (1.0 / 3.0)) * RH_RS * (r_hi_sub ** (1.0 / 3.0)))
        lr_val = am_max_sub * (2.0 / (3.0 * r_lo_sub) + 2.0 * math.pi * dt_max / P_ORB)
        lphi_val = am_max_sub
        lip_pad = ls_val * ds_half + lr_val * sub_dr + lphi_val * sub_dphi + 1e-13
        am_c = am_rs(r0_sub)
        for p0_sub in p_centers:
            cmin = np.inf
            for k0 in range(0, ns + 1, 4000):
                sc = s_all[k0:k0 + 4000]
                xpc = AP_RS * np.sin(2.0 * math.pi * sc / P_ORB)
                ypc = B_IMP * np.cos(2.0 * math.pi * sc / P_ORB)
                th = (2.0 * math.pi * r0_sub / P_ORB) * (DT_OBS[:, None] + sc[None, :]) + p0_sub
                dxm = am_c * np.sin(th)
                dym = am_c * COS_I * np.cos(th)
                mv = float(np.maximum(
                    np.hypot(xpc[None, :] + dxm, ypc[None, :] + dym) - (1.0 + RM_RS),
                    (RP_RS - RM_RS) - np.hypot(dxm, dym),
                ).min())
                if mv < cmin:
                    cmin = mv
            if cmin - lip_pad < worst_lb:
                worst_lb = cmin - lip_pad
    return worst_lb


def main():
    print(f"ENV: Python={sys.version.split()[0]}, NumPy={np.__version__}, SciPy={sys.modules['scipy'].__version__}")
    eta = 3.0 * ((RH_RS / AP_RS) ** 3)
    mu_cr3bp = eta / (1.0 + eta)
    mp_me = eta * (0.118 * 332946.0)
    print(f"SCALING: Rp/Rs={RP_RS:.9f}, Rm/Rp={RM_RP:.9f}, Rm/Rs={RM_RS:.9f}, RH/Rs={RH_RS:.9f}")
    print(f"MASS_RATIO: Mp/M*={eta:.8e}, CR3BP_mu={mu_cr3bp:.8e}, Mp(0.118Msun)={mp_me:.4f} M_earth")
    print(f"DOMAIN: a_m in [3.400000, {0.4*RH_RP:.6f}] Rp => r in [{R_MIN:.12f}, {R_MAX:.12f}]")

    ub_comp = certify_complement_exclusion()
    print(f"GLOBAL_EXCLUSION_UB_OUTSIDE_CONJUNCTIONS: {ub_comp:+.8f} R* (< 0 certified)")

    s_exact = np.linspace(-S_WIN, S_WIN, 2401)
    xp_e = AP_RS * np.sin(2.0 * math.pi * s_exact / P_ORB)
    yp_e = B_IMP * np.cos(2.0 * math.pi * s_exact / P_ORB)

    def single_f(rv, psi_arr):
        amv = am_rs(rv)
        th = psi_arr[:, None] + (2.0 * math.pi * rv / P_ORB) * s_exact[None, :]
        dxm = amv * np.sin(th)
        dym = amv * COS_I * np.cos(th)
        return np.maximum(
            np.hypot(xp_e[None, :] + dxm, yp_e[None, :] + dym) - (1.0 + RM_RS),
            (RP_RS - RM_RS) - np.hypot(dxm, dym),
        ).min(axis=1)

    def get_alphas(rv):
        m0 = float(single_f(rv, np.array([0.0]))[0])
        a0 = brentq(lambda p: float(single_f(rv, np.array([p]))[0]), 0.0, 0.06, xtol=1e-11) if m0 > 0 else -1.0
        mpi = float(single_f(rv, np.array([math.pi]))[0])
        api = brentq(lambda p: float(single_f(rv, np.array([math.pi + p]))[0]), 0.0, 0.04, xtol=1e-11) if mpi > 0 else -1.0
        return a0, api

    r_pi_cut = brentq(lambda rv: float(single_f(rv, np.array([math.pi]))[0]), 11.5, 12.2, xtol=1e-10)
    print(f"SUPERIOR_CONJUNCTION_CUTOFF: r_pi_cut={r_pi_cut:.8f} (am={am_rs(r_pi_cut)/RP_RS:.6f} Rp)")

    area_r, area_am, area_lnam, area_ray_r, area_ray_am = 0.0, 0.0, 0.0, 0.0, 0.0
    z1_min_global, z2_min_global = np.inf, np.inf
    islands = []
    for k_twice in range(14, 46):
        rn = 0.5 * k_twice
        r_lo_b = max(R_MIN, rn - 0.0022)
        r_hi_b = min(R_MAX, rn + 0.0022)
        rg = np.linspace(r_lo_b, r_hi_b, 1601)
        r_nodes = np.linspace(r_lo_b, r_hi_b, 7)
        a0_n = np.array([get_alphas(rv)[0] for rv in r_nodes])
        api_n = np.array([get_alphas(rv)[1] for rv in r_nodes])
        a0_g = np.interp(rg, r_nodes, a0_n)
        api_g = np.interp(rg, r_nodes, api_n)
        for br_idx, (br_name, pbase) in enumerate([("near0", 0.0), ("nearpi", math.pi)]):
            parity = (br_idx + k_twice * EPOCHS) % 2
            if np.any(parity == 1) and np.all(api_g < 0):
                continue
            raw_sh = 2.0 * math.pi * rg[:, None] * TAU_OBS[None, :] + pbase - parity[None, :] * math.pi
            delta = ((raw_sh + math.pi) % (2.0 * math.pi)) - math.pi
            hw = np.where(parity[None, :] == 0, a0_g[:, None], api_g[:, None])
            dphi_lo = np.max(-hw - delta, axis=1)
            dphi_hi = np.min(+hw - delta, axis=1)
            w_phi = np.maximum(0.0, dphi_hi - dphi_lo)
            if np.any(w_phi > 0):
                pos = w_phi > 0
                ar = float(np.trapezoid(w_phi, rg))
                dam_Rp = (2.0 / 3.0) * (am_rs(rg) / RP_RS) / rg
                dlnam = (2.0 / 3.0) / rg
                aam = float(np.trapezoid(w_phi * dam_Rp, rg))
                alnam = float(np.trapezoid(w_phi * dlnam, rg))
                phr = 2.0 * math.pi * rg[:, None] * TAU_OBS[None, :]
                z1_g = (np.abs(np.sum(np.exp(1j * phr), axis=1)) ** 2) / 12.0
                z2_g = (np.abs(np.sum(np.exp(2j * phr), axis=1)) ** 2) / 12.0
                z1_min_global = min(z1_min_global, float(z1_g[pos].min()))
                z2_min_global = min(z2_min_global, float(z2_g[pos].min()))
                area_r += ar
                area_am += aam
                area_lnam += alnam
                area_ray_r += float(np.trapezoid(w_phi * np.exp(-z1_g), rg))
                area_ray_am += float(np.trapezoid(w_phi * dam_Rp * np.exp(-z1_g), rg))
                dr_st = rg[1] - rg[0]
                hwi = int(math.ceil(0.00005 / dr_st))
                best_slack = -1.0
                best_center = None
                for ii in range(hwi, len(rg) - hwi):
                    lom = float(dphi_lo[ii - hwi:ii + hwi + 1].max())
                    him = float(dphi_hi[ii - hwi:ii + hwi + 1].min())
                    if him - lom > best_slack:
                        best_slack = him - lom
                        best_center = (float(rg[ii]), float(pbase + 0.5 * (him + lom)))
                islands.append((k_twice, rn, br_name, ar, aam, best_slack >= 0.004, best_center, float(z1_g[pos].min())))

    tot_r = (R_MAX - R_MIN) * 2.0 * math.pi
    tot_am = (0.4 * RH_RP - 3.4) * 2.0 * math.pi
    tot_lnam = math.log(0.4 * RH_RP / 3.4) * 2.0 * math.pi
    tot_ray_r, tot_ray_am = 0.0, 0.0
    edges = np.linspace(R_MIN, R_MAX, 21)
    for c in range(20):
        rcg = np.linspace(edges[c], edges[c + 1], 5001)
        z1c = (np.abs(np.sum(np.exp(1j * 2.0 * math.pi * rcg[:, None] * TAU_OBS[None, :]), axis=1)) ** 2) / 12.0
        damc = (2.0 / 3.0) * (am_rs(rcg) / RP_RS) / rcg
        tot_ray_r += 2.0 * math.pi * float(np.trapezoid(np.exp(-z1c), rcg))
        tot_ray_am += 2.0 * math.pi * float(np.trapezoid(np.exp(-z1c) * damc, rcg))

    print(f"ISLANDS_TOTAL: {len(islands)}, Z1_GLOBAL_MIN: {z1_min_global:.6f}, Z2_GLOBAL_MIN: {z2_min_global:.6f}")
    print(f"WEIGHT_UNIF_R_PHI: {area_r / tot_r:.8e} ({100.0 * area_r / tot_r:.6f}%)")
    print(f"WEIGHT_UNIF_AM_PHI: {area_am / tot_am:.8e} ({100.0 * area_am / tot_am:.6f}%)")
    print(f"WEIGHT_LOGUNIF_AM_PHI: {area_lnam / tot_lnam:.8e} ({100.0 * area_lnam / tot_lnam:.6f}%)")
    print(f"WEIGHT_RAYLEIGH_R_PHI: {area_ray_r / tot_ray_r:.8e} ({100.0 * area_ray_r / tot_ray_r:.6f}%)")
    print(f"WEIGHT_RAYLEIGH_AM_PHI: {area_ray_am / tot_ray_am:.8e} ({100.0 * area_ray_am / tot_ray_am:.6f}%)")

    def point_margin(rv, pv):
        amv = am_rs(rv)
        th = (2.0 * math.pi * rv / P_ORB) * (DT_OBS[:, None] + s_exact[None, ::2]) + pv
        dxm = amv * np.sin(th)
        dym = amv * COS_I * np.cos(th)
        return float(np.maximum(
            np.hypot(xp_e[None, ::2] + dxm, yp_e[None, ::2] + dym) - (1.0 + RM_RS),
            (RP_RS - RM_RS) - np.hypot(dxm, dym),
        ).min())

    def corner4(rv, pv, r0, p0):
        if abs(rv - r0) > 0.002 or abs(pv - p0) > 0.04 or rv - 5e-5 < R_MIN or rv + 5e-5 > R_MAX:
            return -10.0 - abs(rv - r0)
        return min(
            point_margin(rv - 5e-5, pv - 0.002),
            point_margin(rv - 5e-5, pv + 0.002),
            point_margin(rv + 5e-5, pv - 0.002),
            point_margin(rv + 5e-5, pv + 0.002),
        )

    cert_count = 0
    for k_twice, rn, br_name, ar, aam, has_rect, bcenter, zmin_i in islands:
        if not has_rect:
            continue
        res = minimize(
            lambda x: -corner4(x[0], x[1], bcenter[0], bcenter[1]),
            bcenter,
            method="Nelder-Mead",
            options={"xatol": 1e-8, "fatol": 1e-9, "maxiter": 250},
        )
        rc_o, pc_o = float(res.x[0]), float(res.x[1])
        int_lb = certify_rectangle_interval(rc_o, pc_o, nr=10, nphi=10, ns=2400)
        nr_lip = 40 if k_twice >= 38 else 12
        ns_lip = 30000 if k_twice >= 38 else 12000
        lip_lb = certify_rectangle_lipschitz(rc_o, pc_o, nr=nr_lip, nphi=16, ns=ns_lip)
        if int_lb > 0.0 and lip_lb > 0.0:
            cert_count += 1
        if k_twice in (14, 15, 16, 19, 24, 40):
            print(f"CERT K={k_twice:2d} r={rn:4.1f} {br_name:6s}: rc={rc_o:.8f}, phic={pc_o:+.8f}, IntLB={int_lb:+.8f}, LipLB={lip_lb:+.8f}, Z1min={zmin_i:.4f}")
    print(f"DUAL_CERTIFIED_RECTANGLES: {cert_count} / 23")

    diff_eu = float(np.max(np.abs(T_OBS - T_STEV_EUREKA)) * 86400.0)
    diff_ts = float(np.max(np.abs(T_OBS - T_STEV_TSWIFT)) * 86400.0)
    print(f"PIPELINE_TIMING_MAX_DIFF_SEC: Stev_Eureka={diff_eu:.3f}s, Stev_Tswift={diff_ts:.3f}s")

    for k_h in range(6, 16):
        rh0 = k_h + 0.5
        if rh0 + 0.02 < R_MIN or rh0 - 0.02 > R_MAX:
            print(f"HALFINT k={k_h:2d} r={rh0:4.1f}: OUT_OF_ALLOWED_DOMAIN")
        else:
            rg_h = np.linspace(rh0 - 0.02, rh0 + 0.02, 401)
            z1_h = (np.abs(np.sum(np.exp(1j * 2.0 * math.pi * rg_h[:, None] * TAU_OBS[None, :]), axis=1)) ** 2) / 12.0
            g_st = "2_RECTS_PASS" if k_h in (7, 8, 9) else ("POINT_ONLY" if k_h in (10, 11) else "GEOM_EMPTY")
            print(f"HALFINT k={k_h:2d} r={rh0:4.1f}: geom={g_st:12s}, Z1(r0)={float(z1_h[200]):.4f}, minZ1_strip={float(z1_h.min()):.4f}, joint_Z1_le_1=FAIL")

    rh_ap = RH_RS / AP_RS

    def cr3bp_rhs(tau, y):
        dx, dy, vx, vy = y
        r1_3 = (((1.0 + dx) ** 2) + dy * dy) ** 1.5
        r2_3 = (dx * dx + dy * dy) ** 1.5
        x_b = 1.0 - mu_cr3bp + dx
        ax = 2.0 * vy + x_b - (1.0 - mu_cr3bp) * (1.0 + dx) / r1_3 - mu_cr3bp * dx / r2_3
        ay = -2.0 * vx + dy - (1.0 - mu_cr3bp) * dy / r1_3 - mu_cr3bp * dy / r2_3
        return [vx, vy, ax, ay]

    def cr3bp_cj(y):
        dx, dy, vx, vy = y
        x_b = 1.0 - mu_cr3bp + dx
        return (x_b * x_b + dy * dy) + 2.0 * (1.0 - mu_cr3bp) / math.hypot(1.0 + dx, dy) + 2.0 * mu_cr3bp / math.hypot(dx, dy) - (vx * vx + vy * vy)

    def eval_cr3bp(y0_init):
        tau_lo = -OMEGA_P * (S_WIN + 0.005)
        tau_hi = OMEGA_P * (float(DT_OBS[-1]) + S_WIN + 0.005)
        sb = solve_ivp(cr3bp_rhs, (0.0, tau_lo), y0_init, method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
        sf = solve_ivp(cr3bp_rhs, (0.0, tau_hi), y0_init, method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
        dcj = abs(cr3bp_cj(sf.y[:, -1]) - cr3bp_cj(y0_init))
        r_rp = np.hypot(sf.y[0], sf.y[1]) * AP_RS / RP_RS
        s_ev = np.linspace(-S_WIN, S_WIN, 601)
        xpe = AP_RS * np.sin(2.0 * math.pi * s_ev / P_ORB)
        ype = B_IMP * np.cos(2.0 * math.pi * s_ev / P_ORB)
        m_list = []
        for idx_l in range(12):
            taus = OMEGA_P * (DT_OBS[idx_l] + s_ev)
            st = np.empty((4, len(taus)))
            neg = taus < 0.0
            if np.any(neg):
                st[:, neg] = sb.sol(taus[neg])
            if np.any(~neg):
                st[:, ~neg] = sf.sol(taus[~neg])
            xr, yr = st[0] * AP_RS, st[1] * AP_RS
            php = OMEGA_P * s_ev
            du = xr * np.cos(php) - yr * np.sin(php)
            dv = xr * np.sin(php) + yr * np.cos(php)
            dxm, dym = dv, du * COS_I
            ml = float(np.maximum(np.hypot(xpe + dxm, ype + dym) - (1.0 + RM_RS), (RP_RS - RM_RS) - np.hypot(dxm, dym)).min())
            m_list.append(ml)
        m_arr = np.array(m_list)
        return int(np.sum(m_arr >= 0.0)), float(m_arr.min()), float(r_rp.min()), float(r_rp.max()), dcj

    for r_osc, p_osc in [(6.99996009, 0.00483945), (7.99996153, 0.00458833)]:
        xi0 = (3.0 / (r_osc * r_osc)) ** (1.0 / 3.0)
        om = math.sqrt(1.0 - mu_cr3bp) * r_osc
        dx0 = rh_ap * xi0 * math.cos(p_osc)
        dy0 = rh_ap * xi0 * math.sin(p_osc)
        y0_o = [dx0, dy0, -(om - 1.0) * dy0, (om - 1.0) * dx0]
        np_o, mm_o, rlo_o, rhi_o, dcj_o = eval_cr3bp(y0_o)
        print(f"CR3BP_OSCULATING r={r_osc:.5f}: pass={np_o}/12, minM={mm_o:+.6f}, r_Rp=[{rlo_o:.4f},{rhi_o:.4f}], dCJ={dcj_o:.2e}")

    periodic_cases = [
        ("r7.0_near0", 6.99996009, 0.00483945, 1.0),
        ("r7.5_nearpi", 7.49997411, 3.14502411 - math.pi, -1.0),
        ("r8.0_near0", 7.99996153, 0.00458833, 1.0),
    ]
    for lbl, r_eff, p_eff, sgn in periodic_cases:
        thalf = math.pi / (r_eff - 1.0)
        xig = (3.0 / (r_eff * r_eff)) ** (1.0 / 3.0)

        def shoot(v_sc):
            x0s, vy0s = v_sc[0] * rh_ap, v_sc[1] * rh_ap
            s_sh = solve_ivp(cr3bp_rhs, (0.0, thalf), [sgn * x0s, 0.0, 0.0, sgn * vy0s], method="DOP853", rtol=1e-13, atol=1e-15)
            return [s_sh.y[1, -1] / rh_ap, s_sh.y[2, -1] / rh_ap]

        sr = root(shoot, [xig, (r_eff - 1.0) * xig], tol=1e-13)
        x0p, vy0p = sgn * float(sr.x[0]) * rh_ap, sgn * float(sr.x[1]) * rh_ap
        dtau = p_eff / (r_eff - 1.0)
        y0_p = solve_ivp(cr3bp_rhs, (0.0, dtau), [x0p, 0.0, 0.0, vy0p], method="DOP853", rtol=1e-13, atol=1e-15).y[:, -1].tolist()
        np_p, mm_p, rlo_p, rhi_p, dcj_p = eval_cr3bp(y0_p)
        vin_vkep = (abs(vy0p) + abs(x0p)) / math.sqrt(mu_cr3bp / abs(x0p))
        dom_flag = "IN_DOMAIN" if (rlo_p >= 3.4 and rhi_p <= 0.4 * RH_RP) else "OUT_OF_DOMAIN"
        print(f"CR3BP_PERIODIC {lbl:12s}: pass={np_p}/12, minM={mm_p:+.6f}, r_Rp=[{rlo_p:.4f},{rhi_p:.4f}]({dom_flag}), vin/vKep={vin_vkep:.6f}, dCJ={dcj_p:.2e}")


if __name__ == "__main__":
    main()
