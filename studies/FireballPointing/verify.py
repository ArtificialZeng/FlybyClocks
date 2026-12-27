# Standalone verification program for Research PM01 / 01
# Environment & Dependencies: Python 3.8+ Standard Library only (math)
import math
# --- 1. Exact R^3 and SO(3) Spherical Geometry Primitives ---
def vadd(u, v):
    return [u[0] + v[0], u[1] + v[1], u[2] + v[2]]
def vsub(u, v):
    return [u[0] - v[0], u[1] - v[1], u[2] - v[2]]
def vscale(s, v):
    return [s * v[0], s * v[1], s * v[2]]
def vdot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]
def vcross(u, v):
    return [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]
def vnorm(v):
    return math.hypot(v[0], v[1], v[2])
def vunit(v):
    n = vnorm(v)
    return [v[0] / n, v[1] / n, v[2] / n]
def sph_dist(u, v):
    return math.atan2(vnorm(vcross(u, v)), vdot(u, v))
def mat_vec(m, v):
    return [vdot(m[0], v), vdot(m[1], v), vdot(m[2], v)]
def mat_mul(a, b):
    out = [[0.0, 0.0, 0.0] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            out[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j]
    return out
def mat_t(a):
    return [[a[j][i] for j in range(3)] for i in range(3)]
def mat_det(m):
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )
def orth_err_frob(r):
    rtr = mat_mul(mat_t(r), r)
    acc = 0.0
    for i in range(3):
        for j in range(3):
            target = 1.0 if i == j else 0.0
            diff = rtr[i][j] - target
            acc += diff * diff
    return math.sqrt(acc)
def rot_angle_rad(r):
    skew = [
        0.5 * (r[2][1] - r[1][2]),
        0.5 * (r[0][2] - r[2][0]),
        0.5 * (r[1][0] - r[0][1]),
    ]
    s_mag = vnorm(skew)
    c_val = 0.5 * (r[0][0] + r[1][1] + r[2][2] - 1.0)
    return math.atan2(s_mag, max(-1.0, min(1.0, c_val)))
def rz_vec(ang, v):
    c = math.cos(ang)
    s = math.sin(ang)
    return [c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]]
# --- 2. WGS84 Ellipsoid and Idealized Dual-Satellite Benchmark ---
WGS84_A = 6378.137
WGS84_INV_F = 298.257223563
WGS84_F = 1.0 / WGS84_INV_F
WGS84_E2 = WGS84_F * (2.0 - WGS84_F)
OMEGA_EARTH = 7.2921150e-5
def geodetic_to_ecef(lat_deg, lon_deg, h_km):
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    slat = math.sin(lat)
    clat = math.cos(lat)
    n_rad = WGS84_A / math.sqrt(1.0 - WGS84_E2 * slat * slat)
    x = (n_rad + h_km) * clat * math.cos(lon)
    y = (n_rad + h_km) * clat * math.sin(lon)
    z = (n_rad * (1.0 - WGS84_E2) + h_km) * slat
    return [x, y, z]
def sat_ecef(lon_deg, r_km=42164.0):
    lon = math.radians(lon_deg)
    return [r_km * math.cos(lon), r_km * math.sin(lon), 0.0]
def los_endpoints(p0, vel, sat, t_minus, t_plus):
    pm = vadd(p0, vscale(t_minus, vel))
    pp = vadd(p0, vscale(t_plus, vel))
    um = vunit(vsub(pm, sat))
    up = vunit(vsub(pp, sat))
    return um, up, sph_dist(um, up)
def los_angle_eci_line(p0, v_ecef0, sat, t_minus, t_plus):
    w_vec = [0.0, 0.0, OMEGA_EARTH]
    v_eci = vadd(v_ecef0, vcross(w_vec, p0))
    pm_ecef = rz_vec(-OMEGA_EARTH * t_minus, vadd(p0, vscale(t_minus, v_eci)))
    pp_ecef = rz_vec(-OMEGA_EARTH * t_plus, vadd(p0, vscale(t_plus, v_eci)))
    return sph_dist(vunit(vsub(pm_ecef, sat)), vunit(vsub(pp_ecef, sat)))
def optimal_so3_witness(cm, cp, um, up):
    e1c = vunit(vadd(cm, cp))
    e2c = vunit(vsub(cp, cm))
    e3c = vcross(e1c, e2c)
    e1u = vunit(vadd(um, up))
    e2u = vunit(vsub(up, um))
    e3u = vcross(e1u, e2u)
    fct = [e1c, e2c, e3c]
    fu = [[e1u[i], e2u[i], e3u[i]] for i in range(3)]
    return mat_mul(fu, fct)
def minimax_urad(pu, vu, tmu, tpu, pc, vc, tmc, tpc, sat):
    _, _, thu = los_endpoints(pu, vu, sat, tmu, tpu)
    _, _, thc = los_endpoints(pc, vc, sat, tmc, tpc)
    return 0.5 * abs(thu - thc) * 1.0e6
def bisect_root(fn, lo, hi, iters=90):
    flo = fn(lo)
    fhi = fn(hi)
    if flo * fhi > 0.0:
        raise ValueError("Root not bracketed")
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        fmid = fn(mid)
        if flo * fmid <= 0.0:
            hi = mid
            fhi = fmid
        else:
            lo = mid
            flo = fmid
    return 0.5 * (lo + hi)
# --- 3. Full Benchmark, Critical Thresholds, Sensitivity & Self-Check ---
def main():
    lat_pk = -41.9
    lon_pk = -54.7
    thresh = 112.0
    p_usg = geodetic_to_ecef(lat_pk, lon_pk, 90.5)
    p_c1 = geodetic_to_ecef(lat_pk, lon_pk, 99.9)
    p_c2 = geodetic_to_ecef(lat_pk, lon_pk, 96.0)
    v_usg = [3.6, -34.6, 59.8]
    v_c1 = [3.5, -28.3, 49.7]
    v_c2 = [3.5, -27.7, 49.4]
    s_goes = sat_ecef(-75.2, 42164.0)
    s_mtg = sat_ecef(0.0, 42164.0)
    stereo_deg = math.degrees(
        sph_dist(vunit(vsub(s_goes, p_usg)), vunit(vsub(s_mtg, p_usg)))
    )
    print("=== 1. BENCHMARK INPUTS & WGS84 GEOMETRY ===")
    print(f"USG peak ECEF (km)  : ({p_usg[0]:.6f}, {p_usg[1]:.6f}, {p_usg[2]:.6f}); speed={vnorm(v_usg):.6f} km/s")
    print(f"Civ1 peak ECEF (km) : ({p_c1[0]:.6f}, {p_c1[1]:.6f}, {p_c1[2]:.6f}); speed={vnorm(v_c1):.6f} km/s")
    print(f"Civ2 peak ECEF (km) : ({p_c2[0]:.6f}, {p_c2[1]:.6f}, {p_c2[2]:.6f}); speed={vnorm(v_c2):.6f} km/s")
    print(f"GOES ECEF (km)      : ({s_goes[0]:.6f}, {s_goes[1]:.6f}, {s_goes[2]:.6f}); range={vnorm(vsub(p_usg, s_goes)):.3f} km")
    print(f"MTG  ECEF (km)      : ({s_mtg[0]:.6f}, {s_mtg[1]:.6f}, {s_mtg[2]:.6f}); range={vnorm(vsub(p_usg, s_mtg)):.3f} km")
    print(f"Dual-satellite stereo baseline angle at USG peak : {stereo_deg:.6f} deg")
    print("=== 2. EXACT SPHERICAL BOUNDS & OPTIMAL SO(3) WITNESSES (T = 1.2 s) ===")
    sats = [("GOES (-75.2 deg E)", s_goes), ("MTG (0.0 deg E)", s_mtg)]
    mods = [("Civ1 (99.9 km)", p_c1, v_c1), ("Civ2 (96.0 km)", p_c2, v_c2)]
    results = {}
    for mkey, (mname, pc, vc) in enumerate(mods, start=1):
        results[mkey] = {}
        for skey, (sname, sat) in enumerate(sats):
            um, up, thu = los_endpoints(p_usg, v_usg, sat, -0.6, 0.6)
            cm, cp, thc = los_endpoints(pc, vc, sat, -0.6, 0.6)
            r_opt = optimal_so3_witness(cm, cp, um, up)
            dm = sph_dist(mat_vec(r_opt, cm), um) * 1.0e6
            dp = sph_dist(mat_vec(r_opt, cp), up) * 1.0e6
            w_max = max(dm, dp)
            lb = 0.5 * abs(thu - thc) * 1.0e6
            split = 0.25 * abs(thu - thc) * 1.0e6
            du0 = vsub(p_usg, sat)
            dc0 = vsub(pc, sat)
            thu_lin = 1.2 * vnorm(vcross(v_usg, vunit(du0))) / vnorm(du0)
            thc_lin = 1.2 * vnorm(vcross(vc, vunit(dc0))) / vnorm(dc0)
            lb_lin = 0.5 * abs(thu_lin - thc_lin) * 1.0e6
            o_err = orth_err_frob(r_opt)
            d_err = abs(mat_det(r_opt) - 1.0)
            assert o_err < 1.0e-12 and d_err < 1.0e-12
            assert abs(w_max - lb) < 1.0e-6 and abs(dm - dp) < 1.0e-6
            results[mkey][skey] = lb
            print(f"{mname} vs USG on {sname}:")
            print(f"  theta_U = {thu * 1.0e6:.9f} urad; theta_C = {thc * 1.0e6:.9f} urad; dtheta = {abs(thu - thc) * 1.0e6:.9f} urad")
            print(f"  One-sided minimax LB = {lb:.9f} urad; Witness max(d-, d+) = {w_max:.9f} urad")
            print(f"  Equal 2-party split  = {split:.9f} urad; Linear approx       = {lb_lin:.9f} urad")
            print(f"  SO(3) check: orth_err = {o_err:.3e}; det_err = {d_err:.3e}; rot_angle = {rot_angle_rad(r_opt) * 1.0e6:.3f} urad")
            for r_idx in range(3):
                row = r_opt[r_idx]
                print(f"    R row {r_idx}: ({row[0]:+.12f}, {row[1]:+.12f}, {row[2]:+.12f})")
    m1_worst = max(results[1][0], results[1][1])
    m2_worst = max(results[2][0], results[2][1])
    joint_min = min(m1_worst, m2_worst)
    verdict = "SUPPORTED" if joint_min > thresh else "REFUTED"
    print("=== 3. HYPOTHESIS DECISION ===")
    print(f"Model 1 worst-instrument minimax = {m1_worst:.9f} urad (split = {0.5 * m1_worst:.9f} urad)")
    print(f"Model 2 worst-instrument minimax = {m2_worst:.9f} urad (split = {0.5 * m2_worst:.9f} urad)")
    print(f"Smaller of two civilian models   = {joint_min:.9f} urad > {thresh:.3f} urad -> {verdict}")
    print("=== 4. CRITICAL DURATION T_CRIT & CRITICAL SPEED V_CRIT (AT 112 urad) ===")
    for mname, pc, vc, v_rep, sig_rep in [
        ("Civ1", p_c1, v_c1, 57.3, 2.0),
        ("Civ2", p_c2, v_c2, 56.7, 3.0),
    ]:
        uhat = vunit(vc)
        for sname, sat in sats:
            t_c1 = bisect_root(
                lambda t: minimax_urad(p_usg, v_usg, -0.5 * t, 0.5 * t, pc, vc, -0.5 * t, 0.5 * t, sat) - thresh,
                0.1,
                2.0,
            )
            t_cs = bisect_root(
                lambda t: 0.5 * minimax_urad(p_usg, v_usg, -0.5 * t, 0.5 * t, pc, vc, -0.5 * t, 0.5 * t, sat) - thresh,
                0.2,
                3.0,
            )
            v_cr = bisect_root(
                lambda spd: minimax_urad(p_usg, v_usg, -0.6, 0.6, pc, vscale(spd, uhat), -0.6, 0.6, sat) - thresh,
                55.0,
                69.0,
            )
            z_sig = (v_cr - v_rep) / sig_rep
            print(f"  {mname} on {sname}: T_crit(1-sided)={t_c1:.9f} s; T_crit(split)={t_cs:.9f} s; v_crit={v_cr:.6f} km/s (+{z_sig:.4f} sigma)")
    print("=== 5. SENSITIVITY SUITE & STRONGEST COUNTEREXAMPLE STRESS TEST ===")
    sens_cases = [
        ("Civ epoch +1 ms [-0.599, +0.601]", -0.6, 0.6, -0.599, 0.601, s_goes, s_mtg, v_c1, v_c2),
        ("Civ epoch -1 ms [-0.601, +0.599]", -0.6, 0.6, -0.601, 0.599, s_goes, s_mtg, v_c1, v_c2),
        ("USG epoch +1 ms [-0.599, +0.601]", -0.599, 0.601, -0.6, 0.6, s_goes, s_mtg, v_c1, v_c2),
        ("USG epoch -1 ms [-0.601, +0.599]", -0.601, 0.599, -0.6, 0.6, s_goes, s_mtg, v_c1, v_c2),
        ("Civ span +1 ms  [-0.600, +0.601]", -0.6, 0.6, -0.600, 0.601, s_goes, s_mtg, v_c1, v_c2),
        ("Civ span -1 ms  [-0.600, +0.599]", -0.6, 0.6, -0.600, 0.599, s_goes, s_mtg, v_c1, v_c2),
        ("Civ span +2 ms  [-0.601, +0.601]", -0.6, 0.6, -0.601, 0.601, s_goes, s_mtg, v_c1, v_c2),
        ("Civ span -2 ms  [-0.599, +0.599]", -0.6, 0.6, -0.599, 0.599, s_goes, s_mtg, v_c1, v_c2),
        ("Sat lon (-75.7E, +0.5E)         ", -0.6, 0.6, -0.6, 0.6, sat_ecef(-75.7), sat_ecef(0.5), v_c1, v_c2),
        ("Sat lon (-74.7E, -0.5E)         ", -0.6, 0.6, -0.6, 0.6, sat_ecef(-74.7), sat_ecef(-0.5), v_c1, v_c2),
        ("Peak at start   [0.0, +1.2]     ", 0.0, 1.2, 0.0, 1.2, s_goes, s_mtg, v_c1, v_c2),
        ("Peak at end     [-1.2, 0.0]     ", -1.2, 0.0, -1.2, 0.0, s_goes, s_mtg, v_c1, v_c2),
        ("Upper scalar (59.3 & 59.7 km/s) ", -0.6, 0.6, -0.6, 0.6, s_goes, s_mtg, vscale(59.3, vunit(v_c1)), vscale(59.7, vunit(v_c2))),
        ("Upper vector+sig (59.299/59.744)", -0.6, 0.6, -0.6, 0.6, s_goes, s_mtg, vscale(vnorm(v_c1) + 2.0, vunit(v_c1)), vscale(vnorm(v_c2) + 3.0, vunit(v_c2))),
        ("Exact scalar (57.3 & 56.7 km/s) ", -0.6, 0.6, -0.6, 0.6, s_goes, s_mtg, vscale(57.3, vunit(v_c1)), vscale(56.7, vunit(v_c2))),
    ]
    for label, tmu, tpu, tmc, tpc, sg, sm, vc1_s, vc2_s in sens_cases:
        e1g = minimax_urad(p_usg, v_usg, tmu, tpu, p_c1, vc1_s, tmc, tpc, sg)
        e1m = minimax_urad(p_usg, v_usg, tmu, tpu, p_c1, vc1_s, tmc, tpc, sm)
        e2g = minimax_urad(p_usg, v_usg, tmu, tpu, p_c2, vc2_s, tmc, tpc, sg)
        e2m = minimax_urad(p_usg, v_usg, tmu, tpu, p_c2, vc2_s, tmc, tpc, sm)
        best = min(max(e1g, e1m), max(e2g, e2m))
        assert best > thresh
        print(f"  {label}: Civ1(G={e1g:.4f}, M={e1m:.4f}); Civ2(G={e2g:.4f}, M={e2m:.4f}); min_max={best:.4f} urad")
    eci_g1 = 0.5 * abs(los_angle_eci_line(p_usg, v_usg, s_goes, -0.6, 0.6) - los_angle_eci_line(p_c1, v_c1, s_goes, -0.6, 0.6)) * 1.0e6
    eci_m1 = 0.5 * abs(los_angle_eci_line(p_usg, v_usg, s_mtg, -0.6, 0.6) - los_angle_eci_line(p_c1, v_c1, s_mtg, -0.6, 0.6)) * 1.0e6
    print(f"  ECI inertial straight-line check (Civ1): GOES={eci_g1:.9f} urad; MTG={eci_m1:.9f} urad")
    sg_adv = sat_ecef(-75.7)
    sm_adv = sat_ecef(0.5)
    vc2_up597 = vscale(59.7, vunit(v_c2))
    vc2_upvec = vscale(vnorm(v_c2) + 3.0, vunit(v_c2))
    ce_597_g = minimax_urad(p_usg, v_usg, -1.2, 0.0, p_c2, vc2_up597, -1.201, 0.001, sg_adv)
    ce_597_m = minimax_urad(p_usg, v_usg, -1.2, 0.0, p_c2, vc2_up597, -1.201, 0.001, sm_adv)
    ce_vec_g = minimax_urad(p_usg, v_usg, -1.2, 0.0, p_c2, vc2_upvec, -1.201, 0.001, sg_adv)
    ce_vec_m = minimax_urad(p_usg, v_usg, -1.2, 0.0, p_c2, vc2_upvec, -1.201, 0.001, sm_adv)
    ce_ext_g = minimax_urad(p_usg, v_usg, -1.199, -0.001, p_c2, vc2_upvec, -0.001, 1.201, sg_adv)
    ce_ext_m = minimax_urad(p_usg, v_usg, -1.199, -0.001, p_c2, vc2_upvec, -0.001, 1.201, sm_adv)
    assert max(ce_597_g, ce_597_m) > thresh and max(ce_vec_g, ce_vec_m) > thresh and max(ce_ext_g, ce_ext_m) > thresh
    print(f"  Compound counterexample (59.7 km/s, end peak, lon +/-0.5, +2ms)   : GOES={ce_597_g:.6f}, MTG={ce_597_m:.6f}, max={max(ce_597_g, ce_597_m):.6f} urad")
    print(f"  Compound counterexample (v2+3.0, end peak, lon +/-0.5, +2ms)      : GOES={ce_vec_g:.6f}, MTG={ce_vec_m:.6f}, max={max(ce_vec_g, ce_vec_m):.6f} urad")
    print(f"  Extreme mismatched-peak + double-2ms skew + v2+3.0 + lon +/-0.5   : GOES={ce_ext_g:.6f}, MTG={ce_ext_m:.6f}, max={max(ce_ext_g, ce_ext_m):.6f} urad")
    print("SELF-CHECK PASSED: All SO(3), exact spherical bound, and counterexample assertions verified.")
if __name__ == "__main__":
    main()
