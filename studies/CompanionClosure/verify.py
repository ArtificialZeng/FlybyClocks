# Standalone Offline Continuum Proof and Counterexample Verifier for UCAC2 9255556 (UC01)
# Dependencies: Python 3 standard library only (math)
import math
# ----------------------------------------------------------------------
# 1. Frozen Physical, Geometric, and Astrometric Model Parameters
# ----------------------------------------------------------------------
STATIONS_EN_M = {
    1: (-9.925, -20.335),
    2: (14.887, 30.502),
    3: (44.915, 66.183),
    4: (103.306, 43.999),
}
PHI_DEG = -24.62794830
DELTA_DEG = -(52.0 + 20.0 / 60.0 + 34.8 / 3600.0)
PHI_RAD = math.radians(PHI_DEG)
DELTA_RAD = math.radians(DELTA_DEG)
H_HOURS = (-2.0, 0.0, 2.0)
LAMBDAS_UM = (2.05, 2.20, 2.35)
MAS_TO_RAD = math.radians(1.0 / 3600000.0)
D_MIN_MAG = 3.7
D_MAX_MAG = 5.9
F_MIN = 10.0 ** (-0.4 * D_MAX_MAG)
F_MAX = 10.0 ** (-0.4 * D_MIN_MAG)
THRESHOLD_DEG = 0.10
FP_SAFETY_RAD = 1.0e-9
UNDIRECTED_EDGES = ((1, 2), (2, 3), (1, 3), (1, 4), (2, 4), (3, 4))
TRIANGLES = ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4))
# ----------------------------------------------------------------------
# 2. Sky-Plane Projection and First-Principles Spherical Astronomy Checks
# ----------------------------------------------------------------------
def sky_axes_en(h_hr, dec_rad=DELTA_RAD):
    h_rad = math.radians(h_hr * 15.0)
    e_ax = (math.cos(h_rad), -math.sin(PHI_RAD) * math.sin(h_rad))
    n_ax = (
        math.sin(dec_rad) * math.sin(h_rad),
        math.cos(PHI_RAD) * math.cos(dec_rad) + math.sin(PHI_RAD) * math.sin(dec_rad) * math.cos(h_rad),
    )
    return e_ax, n_ax
#
def project_baseline_m(i, j, e_ax, n_ax):
    b_e_ground = STATIONS_EN_M[j][0] - STATIONS_EN_M[i][0]
    b_n_ground = STATIONS_EN_M[j][1] - STATIONS_EN_M[i][1]
    return (
        b_e_ground * e_ax[0] + b_n_ground * e_ax[1],
        b_e_ground * n_ax[0] + b_n_ground * n_ax[1],
    )
#
def verify_projection_and_units():
    max_ortho_err = 0.0
    max_norm_err = 0.0
    max_closure_err = 0.0
    for h_hr in H_HOURS:
        h_rad = math.radians(h_hr * 15.0)
        s_3d = (
            -math.cos(DELTA_RAD) * math.sin(h_rad),
            -math.cos(DELTA_RAD) * math.cos(h_rad) * math.sin(PHI_RAD) + math.sin(DELTA_RAD) * math.cos(PHI_RAD),
            math.cos(DELTA_RAD) * math.cos(h_rad) * math.cos(PHI_RAD) + math.sin(DELTA_RAD) * math.sin(PHI_RAD),
        )
        e_3d = (
            math.cos(h_rad),
            -math.sin(PHI_RAD) * math.sin(h_rad),
            math.cos(PHI_RAD) * math.sin(h_rad),
        )
        n_3d = (
            math.sin(DELTA_RAD) * math.sin(h_rad),
            math.cos(PHI_RAD) * math.cos(DELTA_RAD) + math.sin(PHI_RAD) * math.sin(DELTA_RAD) * math.cos(h_rad),
            -math.sin(DELTA_RAD) * math.cos(h_rad) * math.cos(PHI_RAD) + math.cos(DELTA_RAD) * math.sin(PHI_RAD),
        )
        e_2d, n_2d = sky_axes_en(h_hr)
        assert abs(e_3d[0] - e_2d[0]) == 0.0 and abs(e_3d[1] - e_2d[1]) == 0.0
        assert abs(n_3d[0] - n_2d[0]) == 0.0 and abs(n_3d[1] - n_2d[1]) == 0.0
        for vec in (s_3d, e_3d, n_3d):
            nrm = math.sqrt(vec[0] * vec[0] + vec[1] * vec[1] + vec[2] * vec[2])
            max_norm_err = max(max_norm_err, abs(nrm - 1.0))
        for u, v in ((s_3d, e_3d), (s_3d, n_3d), (e_3d, n_3d)):
            dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2]
            max_ortho_err = max(max_ortho_err, abs(dot))
        for i, j, k in TRIANGLES:
            b_ij = project_baseline_m(i, j, e_2d, n_2d)
            b_jk = project_baseline_m(j, k, e_2d, n_2d)
            b_ki = project_baseline_m(k, i, e_2d, n_2d)
            err = math.hypot(b_ij[0] + b_jk[0] + b_ki[0], b_ij[1] + b_jk[1] + b_ki[1])
            max_closure_err = max(max_closure_err, err)
    assert max_norm_err < 1.0e-15, "3D unit vector norm check failed"
    assert max_ortho_err < 1.0e-15, "3D triad orthogonality check failed"
    assert max_closure_err < 1.0e-13, "Projected baseline triangle closure failed"
    return max_norm_err, max_ortho_err, max_closure_err
#
def build_snapshots(dec_rad=DELTA_RAD):
    snaps = []
    for h_hr in H_HOURS:
        e_ax, n_ax = sky_axes_en(h_hr, dec_rad)
        for lam_um in LAMBDAS_UM:
            lam_m = lam_um * 1.0e-6
            scale = -2.0 * math.pi * MAS_TO_RAD / lam_m
            k6 = []
            for i, j in UNDIRECTED_EDGES:
                b_sky = project_baseline_m(i, j, e_ax, n_ax)
                k6.append((scale * b_sky[0], scale * b_sky[1]))
            k_dir = {}
            for i in (1, 2, 3, 4):
                for j in (1, 2, 3, 4):
                    if i != j:
                        b_sky = project_baseline_m(i, j, e_ax, n_ax)
                        k_dir[(i, j)] = (scale * b_sky[0], scale * b_sky[1])
            snaps.append((h_hr, lam_um, tuple(k6), k_dir))
    return snaps
#
SNAPSHOTS = build_snapshots()
# ----------------------------------------------------------------------
# 3. Exact Complex Coherence and Closure-Phase Evaluator
# ----------------------------------------------------------------------
def eval_exact_closure_phases_deg(center_mas, offsets_mas, weights, d_mag, snap_idx, snaps=SNAPSHOTS, conj_sign=False):
    assert D_MIN_MAG - 1.0e-12 <= d_mag <= D_MAX_MAG + 1.0e-12, "Contrast D out of range"
    f_val = 10.0 ** (-0.4 * d_mag)
    assert len(offsets_mas) == len(weights) and len(weights) >= 1
    w_sum = 0.0
    pts = []
    for (de, dn), w in zip(offsets_mas, weights):
        assert w >= 0.0, "Negative weight forbidden"
        w_sum += w
        pts.append((center_mas[0] + de, center_mas[1] + dn))
    assert abs(w_sum - 1.0) <= 1.0e-11, f"Weights do not sum to 1: {w_sum}"
    sgn = -1.0 if conj_sign else 1.0
    k_dir = snaps[snap_idx][3]
    cps_deg = []
    for i, j, k in TRIANGLES:
        prod_re = 1.0
        prod_im = 0.0
        for edge in ((i, j), (j, k), (k, i)):
            ke, kn = k_dir[edge]
            z_re = 0.0
            z_im = 0.0
            for (xe, xn), w in zip(pts, weights):
                ph = sgn * (ke * xe + kn * xn)
                z_re += w * math.cos(ph)
                z_im += w * math.sin(ph)
            c_re = 1.0 + f_val * z_re
            c_im = f_val * z_im
            new_re = prod_re * c_re - prod_im * c_im
            new_im = prod_re * c_im + prod_im * c_re
            prod_re, prod_im = new_re, new_im
        cps_deg.append(math.degrees(math.atan2(prod_im, prod_re)))
    return cps_deg
# ----------------------------------------------------------------------
# 4. Exact Dyadic Outer Cover of Closed Euclidean Unit Disk
# ----------------------------------------------------------------------
def build_unit_disk_outer_cover(h_int=1.0 / 16.0, h_bdry=1.0 / 128.0):
    queue = []
    n0 = 8
    step = 2.0 / n0
    for i in range(n0):
        u0 = -1.0 + i * step
        u1 = u0 + step
        for j in range(n0):
            v0 = -1.0 + j * step
            v1 = v0 + step
            queue.append((u0, u1, v0, v1))
    squares = []
    while queue:
        u0, u1, v0, v1 = queue.pop()
        du_min = max(0.0, u0, -u1)
        dv_min = max(0.0, v0, -v1)
        if du_min * du_min + dv_min * dv_min > 1.0:
            continue
        h = 0.5 * max(u1 - u0, v1 - v0)
        du_max = max(abs(u0), abs(u1))
        dv_max = max(abs(v0), abs(v1))
        inside = (du_max * du_max + dv_max * dv_max <= 1.0)
        if (inside and h <= h_int) or (h <= h_bdry):
            squares.append((0.5 * (u0 + u1), 0.5 * (v0 + v1), h))
        else:
            um = 0.5 * (u0 + u1)
            vm = 0.5 * (v0 + v1)
            queue.append((u0, um, v0, vm))
            queue.append((u0, um, vm, v1))
            queue.append((um, u1, v0, vm))
            queue.append((um, u1, vm, v1))
    for m in range(360):
        ang = 2.0 * math.pi * m / 360.0
        ux, uy = math.cos(ang), math.sin(ang)
        covered = False
        for qx, qy, qh in squares:
            if abs(ux - qx) <= qh + 1.0e-15 and abs(uy - qy) <= qh + 1.0e-15:
                covered = True
                break
        assert covered, "Closed unit disk boundary coverage check failed"
    return tuple(squares)
#
DISK_COVER = build_unit_disk_outer_cover()
#
def build_dual_dictionaries():
    single_alphas = (
        (1.0, 0.0, 0.0, 0.0), (-1.0, 0.0, 0.0, 0.0),
        (0.0, 1.0, 0.0, 0.0), (0.0, -1.0, 0.0, 0.0),
        (0.0, 0.0, 1.0, 0.0), (0.0, 0.0, -1.0, 0.0),
        (0.0, 0.0, 0.0, 1.0), (0.0, 0.0, 0.0, -1.0),
    )
    ext_list = list(single_alphas)
    for i in range(4):
        for j in range(i + 1, 4):
            for s1 in (1.0, -1.0):
                for s2 in (1.0, -1.0):
                    for k in (1, 2, 3, 4, 5, 6, 7):
                        w = k / 8.0
                        v = [0.0, 0.0, 0.0, 0.0]
                        v[i] = s1 * w
                        v[j] = s2 * (1.0 - w)
                        ext_list.append(tuple(v))
    def to_betas(alphas):
        out = []
        for a0, a1, a2, a3 in alphas:
            l1 = abs(a0) + abs(a1) + abs(a2) + abs(a3)
            assert abs(l1 - 1.0) < 1.0e-12
            b = (a0 + a1, a0 + a3, -a0 + a2, -a1 - a2, a1 - a3, a2 + a3)
            out.append(b)
        return tuple(out)
    return to_betas(single_alphas), to_betas(ext_list)
#
BETAS_SINGLE, BETAS_EXT = build_dual_dictionaries()
STENCIL_25 = [(0.0, 0.0)]
for r_st, n_st in ((0.5, 8), (1.0, 16)):
    for m_st in range(n_st):
        ang_st = 2.0 * math.pi * m_st / n_st
        STENCIL_25.append((r_st * math.cos(ang_st), r_st * math.sin(ang_st)))
STENCIL_25 = tuple(STENCIL_25)
# ----------------------------------------------------------------------
# 5. Rigorous Continuum Lower-Bound Certifier (Adaptive Polar Quadtree)
# ----------------------------------------------------------------------
def certify_polar_box(rho_lo, rho_hi, pa_lo_deg, pa_hi_deg, r_disk_mas, betas_dict, snap_indices):
    rho_c = 0.5 * (rho_lo + rho_hi)
    d_rho = 0.5 * (rho_hi - rho_lo)
    th_lo = math.radians(pa_lo_deg)
    th_hi = math.radians(pa_hi_deg)
    th_c = 0.5 * (th_lo + th_hi)
    d_th = 0.5 * (th_hi - th_lo)
    r_box = math.sqrt(d_rho * d_rho + rho_hi * rho_c * d_th * d_th) + 1.0e-12
    r_ext = r_disk_mas + r_box
    c0_e = rho_c * math.sin(th_c)
    c0_n = rho_c * math.cos(th_c)
    best_st_val = -1.0e9
    best_s = snap_indices[0]
    best_b = betas_dict[0]
    st_pts = [(c0_e + r_ext * ux, c0_n + r_ext * uy) for ux, uy in STENCIL_25]
    for s_idx in snap_indices:
        k6 = SNAPSHOTS[s_idx][2]
        st_sins = []
        for xe, xn in st_pts:
            st_sins.append((
                math.sin(k6[0][0] * xe + k6[0][1] * xn),
                math.sin(k6[1][0] * xe + k6[1][1] * xn),
                math.sin(k6[2][0] * xe + k6[2][1] * xn),
                math.sin(k6[3][0] * xe + k6[3][1] * xn),
                math.sin(k6[4][0] * xe + k6[4][1] * xn),
                math.sin(k6[5][0] * xe + k6[5][1] * xn),
            ))
        for beta in betas_dict:
            b0, b1, b2, b3, b4, b5 = beta
            min_v = 1.0e9
            for sv in st_sins:
                val = b0 * sv[0] + b1 * sv[1] + b2 * sv[2] + b3 * sv[3] + b4 * sv[4] + b5 * sv[5]
                if val < min_v:
                    min_v = val
                    if min_v <= best_st_val:
                        break
            if min_v > best_st_val:
                best_st_val = min_v
                best_s = s_idx
                best_b = beta
    if best_st_val <= 0.0:
        return -1.0, best_s
    k6 = SNAPSHOTS[best_s][2]
    quad_unit = 0.0
    for u_idx in range(6):
        kl1 = abs(k6[u_idx][0]) + abs(k6[u_idx][1])
        quad_unit += abs(best_b[u_idx]) * kl1 * kl1
    quad_unit *= 0.5
    if r_disk_mas == 0.0:
        sub_list = ((0.0, 0.0, 1.0),)
    else:
        sub_list = DISK_COVER
    m_b = 1.0e9
    for ux, uy, hu in sub_list:
        qe = c0_e + r_ext * ux
        qn = c0_n + r_ext * uy
        h = r_ext * hu * (1.0 + 1.0e-12)
        f_val = 0.0
        dfe = 0.0
        dfn = 0.0
        for u_idx in range(6):
            bu = best_b[u_idx]
            if bu == 0.0:
                continue
            ke, kn = k6[u_idx]
            ph = ke * qe + kn * qn
            sp = math.sin(ph)
            cp = math.cos(ph)
            f_val += bu * sp
            bc = bu * cp
            dfe += bc * ke
            dfn += bc * kn
        lb_q = f_val - h * (abs(dfe) + abs(dfn)) - (h * h) * quad_unit - FP_SAFETY_RAD
        if lb_q < m_b:
            m_b = lb_q
            if m_b <= 0.0:
                return -1.0, best_s
    h_fmin = F_MIN * m_b - 1.5 * (F_MIN * F_MIN) / (1.0 - F_MIN) - FP_SAFETY_RAD
    h_fmax = F_MAX * m_b - 1.5 * (F_MAX * F_MAX) / (1.0 - F_MAX) - FP_SAFETY_RAD
    cp_rad_lb = min(h_fmin, h_fmax)
    if cp_rad_lb <= 0.0:
        return -1.0, best_s
    return math.degrees(cp_rad_lb), best_s
#
def prove_continuum_sector(
    label, r_disk_mas, target_deg, betas_dict, snap_indices,
    rho_bounds=(8.6, 19.6), pa_bounds=(260.0, 277.0), max_depth=7
):
    n_r0 = 22
    n_p0 = 17
    dr0 = (rho_bounds[1] - rho_bounds[0]) / n_r0
    dp0 = (pa_bounds[1] - pa_bounds[0]) / n_p0
    r_grid = [rho_bounds[0] + i * dr0 for i in range(n_r0)] + [rho_bounds[1]]
    p_grid = [pa_bounds[0] + j * dp0 for j in range(n_p0)] + [pa_bounds[1]]
    queue = []
    for i in range(n_r0):
        for j in range(n_p0):
            queue.append((r_grid[i], r_grid[i + 1], p_grid[j], p_grid[j + 1], 0))
    certified_count = 0
    uncovered_count = 0
    area_certified = 0.0
    global_lb = 1.0e9
    bottleneck = None
    while queue:
        r0, r1, p0, p1, depth = queue.pop()
        lb_deg, s_wit = certify_polar_box(r0, r1, p0, p1, r_disk_mas, betas_dict, snap_indices)
        if lb_deg > target_deg:
            certified_count += 1
            area_certified += (r1 - r0) * (p1 - p0)
            if lb_deg < global_lb:
                global_lb = lb_deg
                bottleneck = (r0, r1, p0, p1, s_wit)
        elif depth < max_depth:
            rm = 0.5 * (r0 + r1)
            pm = 0.5 * (p0 + p1)
            queue.append((r0, rm, p0, pm, depth + 1))
            queue.append((r0, rm, pm, p1, depth + 1))
            queue.append((rm, r1, p0, pm, depth + 1))
            queue.append((rm, r1, pm, p1, depth + 1))
        else:
            uncovered_count += 1
            if lb_deg < global_lb:
                global_lb = lb_deg
                bottleneck = (r0, r1, p0, p1, s_wit)
    expected_area = (rho_bounds[1] - rho_bounds[0]) * (pa_bounds[1] - pa_bounds[0])
    assert uncovered_count == 0, f"Uncovered boxes remain in {label}: {uncovered_count}"
    assert abs(area_certified - expected_area) < 1.0e-9, "Area partition mismatch"
    msg = (
        f"PROOF {label}: CERTIFIED | leaves={certified_count} | uncovered={uncovered_count} | "
        f"area={area_certified:.4f}/{expected_area:.4f} | global_LB={global_lb:.6f} deg | "
        f"bottleneck=({bottleneck[0]:.4f}..{bottleneck[1]:.4f} mas, "
        f"{bottleneck[2]:.4f}..{bottleneck[3]:.4f} deg, snap={bottleneck[4]})"
    )
    print(msg)
    return global_lb, certified_count, uncovered_count
# ----------------------------------------------------------------------
# 6. Explicit Adversarial Configurations and Ablation Counterexamples
# ----------------------------------------------------------------------
MAIN_WORST_CENTER = (11.2897, 260.9040)
MAIN_ADV_CONFIG = {
    0: (5.9, ((0.0847953, 0.2877665),), (1.0,)),
    1: (5.9, ((-0.0139921, 0.2996732), (-0.0325956, 0.2982237)), (0.9918811, 0.0081189)),
    2: (5.9, ((-0.2637954, -0.1428699),), (1.0,)),
    3: (5.9, ((0.2905965, 0.0745218),), (1.0,)),
    4: (5.9, ((0.1526057, -0.2582854), (0.1526055, -0.2582855)), (0.4458349, 0.5541651)),
    5: (5.9, ((-0.1801139, -0.2399142),), (1.0,)),
    6: (4.21598, ((-0.0803427, -0.1267441), (-0.0638727, -0.1358446), (-0.0996077, 0.1839465)), (0.5444928, 0.4480876, 0.0074196)),
    7: (5.9, ((-0.2950296, -0.0543813),), (1.0,)),
    8: (5.9, ((-0.2909496, -0.0731311),), (1.0,)),
}
#
R060_WORST_CENTER = (11.3470, 260.4240)
R060_ADV_CONFIG = {
    0: (5.9, ((0.2047648, 0.5639775), (0.2047650, 0.5639774)), (0.3069348, 0.6930652)),
    1: (5.9, ((-0.1747287, 0.5739941), (-0.2100757, 0.5620209)), (0.3786414, 0.6213586)),
    2: (5.9, ((0.1204841, 0.5877779), (-0.5858331, 0.1296106), (-0.5927577, 0.0929388)), (0.1005627, 0.7028430, 0.1965943)),
    3: (5.9, ((0.5663669, 0.1980589), (-0.3270480, -0.5030294)), (0.7193192, 0.2806808)),
    4: (5.9, ((-0.0651912, -0.5964473), (0.3864659, -0.4589591)), (0.1102730, 0.8897270)),
    5: (5.9, ((-0.3594319, -0.4804248),), (1.0,)),
    6: (4.21530, ((-0.0300813, -0.0518883), (-0.4762011, 0.0711364), (-0.1479461, -0.4556134), (-0.4163617, 0.3508907)), (0.7235810, 0.0045328, 0.2637405, 0.0081457)),
    7: (5.9, ((-0.5710434, -0.1841432), (-0.5712600, -0.1834702)), (0.8557312, 0.1442688)),
    8: (5.9, ((-0.5810277, -0.1496865),), (1.0,)),
}
#
CE_H0_EXT_CENTER = (15.4500, 264.8000)
CE_H0_EXT_CONFIG = {
    3: (5.9, ((0.28362502, 0.09775865), (0.28956144, 0.07841213)), (0.93521301, 0.06478699)),
    4: (5.9, ((0.29075967, 0.07388366), (-0.12230507, -0.27393695)), (0.69727963, 0.30272037)),
    5: (5.9, ((-0.29883833, -0.02637069), (-0.29884410, -0.02630941)), (0.08390767, 0.91609233)),
}
#
CE_LAM220_EXT_CENTER = (16.5000, 272.8000)
CE_LAM220_EXT_CONFIG = {
    1: (5.9, ((-0.09089403, -0.28589903),), (1.0,)),
    4: (5.9, ((0.11372651, 0.27760811), (-0.13909905, 0.26580338), (-0.15535487, 0.25664147)), (0.50861982, 0.23031847, 0.26106171)),
    7: (5.9, ((0.10564223, 0.28078408), (0.10534495, 0.28089575)), (0.63114265, 0.36885735)),
}
#
def verify_and_report_config(title, rho_pa, r_limit_mas, cfg_dict):
    rho, pa_deg = rho_pa
    assert 8.6 <= rho <= 19.6 and 260.0 <= pa_deg <= 277.0
    ce = rho * math.sin(math.radians(pa_deg))
    cn = rho * math.cos(math.radians(pa_deg))
    print(f"CONFIG {title}: center rho={rho:.4f} mas, PA={pa_deg:.4f} deg -> (E={ce:.6f}, N={cn:.6f}) mas, R_max={r_limit_mas:.2f} mas")
    overall_max = 0.0
    for s_idx in sorted(cfg_dict.keys()):
        d_mag, offsets, weights = cfg_dict[s_idx]
        f_val = 10.0 ** (-0.4 * d_mag)
        h_hr, lam_um = SNAPSHOTS[s_idx][0], SNAPSHOTS[s_idx][1]
        max_r = 0.0
        for de, dn in offsets:
            dist = math.hypot(de, dn)
            assert dist <= r_limit_mas + 1.0e-12, f"Point outside disk: {dist} > {r_limit_mas}"
            max_r = max(max_r, dist)
        cps = eval_exact_closure_phases_deg((ce, cn), offsets, weights, d_mag, s_idx)
        cps_conj = eval_exact_closure_phases_deg((ce, cn), offsets, weights, d_mag, s_idx, conj_sign=True)
        for v1, v2 in zip(cps, cps_conj):
            assert abs(abs(v1) - abs(v2)) < 1.0e-14
        snap_max = max(abs(v) for v in cps)
        overall_max = max(overall_max, snap_max)
        line = (
            f"  Snap {s_idx} (H={h_hr:+.0f}h, lam={lam_um:.2f}um): D={d_mag:.5f} mag (f={f_val:.8f}), "
            f"K={len(weights)}, max_r={max_r:.6f} mas, max|CP|={snap_max:.6f} deg, "
            f"CPs=({cps[0]:+.6f}, {cps[1]:+.6f}, {cps[2]:+.6f}, {cps[3]:+.6f})"
        )
        print(line)
        for idx_pt, ((de, dn), w) in enumerate(zip(offsets, weights)):
            print(f"    star {idx_pt + 1}: E={ce + de:+.7f} mas, N={cn + dn:+.7f} mas (dE={de:+.7f}, dN={dn:+.7f}), w={w:.8f}")
    print(f"  => {title} MAX ABSOLUTE CLOSURE PHASE = {overall_max:.6f} deg")
    return overall_max
# ----------------------------------------------------------------------
# 7. Finite-Bandwidth Top-Hat Integration and Declination Sensitivity
# ----------------------------------------------------------------------
def check_bandwidth_and_declination():
    rho, pa_deg = MAIN_WORST_CENTER
    ce = rho * math.sin(math.radians(pa_deg))
    cn = rho * math.cos(math.radians(pa_deg))
    n_quad = 11
    for r_spec in (20.0, 500.0, 4000.0):
        max_smear = 0.0
        for s_idx in range(9):
            h_hr, lam0_um = SNAPSHOTS[s_idx][0], SNAPSHOTS[s_idx][1]
            e_ax, n_ax = sky_axes_en(h_hr)
            d_mag, offsets, weights = MAIN_ADV_CONFIG[s_idx]
            f_val = 10.0 ** (-0.4 * d_mag)
            pts = [(ce + de, cn + dn) for de, dn in offsets]
            for i, j, k in TRIANGLES:
                prod_re, prod_im = 1.0, 0.0
                for edge in ((i, j), (j, k), (k, i)):
                    b_sky = project_baseline_m(edge[0], edge[1], e_ax, n_ax)
                    avg_re, avg_im = 0.0, 0.0
                    for q in range(n_quad):
                        u_q = -0.5 + (q + 0.5) / n_quad
                        lam_m = lam0_um * 1.0e-6 * (1.0 + u_q / r_spec)
                        sc = -2.0 * math.pi * MAS_TO_RAD / lam_m
                        ke, kn = sc * b_sky[0], sc * b_sky[1]
                        z_re, z_im = 0.0, 0.0
                        for (xe, xn), w in zip(pts, weights):
                            ph = ke * xe + kn * xn
                            z_re += w * math.cos(ph)
                            z_im += w * math.sin(ph)
                        avg_re += (1.0 + f_val * z_re) / n_quad
                        avg_im += (f_val * z_im) / n_quad
                    n_re = prod_re * avg_re - prod_im * avg_im
                    n_im = prod_re * avg_im + prod_im * avg_re
                    prod_re, prod_im = n_re, n_im
                cp_deg = abs(math.degrees(math.atan2(prod_im, prod_re)))
                if cp_deg > max_smear:
                    max_smear = cp_deg
        print(f"BANDWIDTH_CHECK R_spec={r_spec:6.1f}: max_36 |CP| at main saddle = {max_smear:.6f} deg")
    for d_arcsec in (-0.50, -0.05, 0.05, 0.50):
        snaps_alt = build_snapshots(math.radians(DELTA_DEG + d_arcsec / 3600.0))
        max_alt = 0.0
        for s_idx in range(9):
            d_mag, offsets, weights = MAIN_ADV_CONFIG[s_idx]
            cps = eval_exact_closure_phases_deg((ce, cn), offsets, weights, d_mag, s_idx, snaps=snaps_alt)
            max_alt = max(max_alt, max(abs(v) for v in cps))
        print(f"DECLINATION_CHECK d_delta={d_arcsec:+.2f} arcsec: max_36 |CP| at main saddle = {max_alt:.8f} deg")
# ----------------------------------------------------------------------
# 8. Main Execution Entry Point
# ----------------------------------------------------------------------
def main():
    print("=== UCAC2 9255556 (UC01) GEOMETRIC CLOSURE-PHASE VERIFICATION ===")
    print(f"Frozen flux-ratio range: D in [{D_MIN_MAG}, {D_MAX_MAG}] mag -> f in [{F_MIN:.8f}, {F_MAX:.8f}]")
    n_err, o_err, c_err = verify_projection_and_units()
    print(f"SELF_CHECK 3D projection & closure: max_norm_err={n_err:.2e}, max_ortho_err={o_err:.2e}, max_tri_err={c_err:.2e} m")
    print(f"SELF_CHECK unit-disk outer Euclidean cover: {len(DISK_COVER)} dyadic sub-squares verified on closed disk")
    all_9 = (0, 1, 2, 3, 4, 5, 6, 7, 8)
    lb_main_1, _, _ = prove_continuum_sector("MAIN_R0.30_SINGLE_TRI", 0.30, 0.307, BETAS_SINGLE, all_9)
    lb_main_c, _, _ = prove_continuum_sector("MAIN_R0.30_CONVEX_DUAL", 0.30, 0.309, BETAS_EXT, all_9)
    lb_rave, _, _ = prove_continuum_sector(
        "ALT_SECTOR_RAVE_ENVELOPE_R0.30", 0.30, 0.295, BETAS_EXT, all_9,
        rho_bounds=(7.8, 20.0), pa_bounds=(258.0, 278.0)
    )
    lb_all5, _, _ = prove_continuum_sector(
        "ALT_SECTOR_ALL5_ENVELOPE_R0.30", 0.30, 0.280, BETAS_EXT, all_9,
        rho_bounds=(5.8, 21.0), pa_bounds=(251.0, 279.0)
    )
    lb_pt, _, _ = prove_continuum_sector("CONTROL_POINT_R0.00", 0.00, 0.428, BETAS_SINGLE, all_9)
    lb_r060, _, _ = prove_continuum_sector("CONTROL_2X_RADIUS_R0.60", 0.60, 0.174, BETAS_EXT, all_9)
    lb_pt_220, _, _ = prove_continuum_sector("CONTROL_POINT_R0.00_LAM220_ONLY", 0.00, 0.156, BETAS_SINGLE, (1, 4, 7))
    assert lb_main_1 > THRESHOLD_DEG and lb_main_c > THRESHOLD_DEG
    assert lb_rave > THRESHOLD_DEG and lb_all5 > THRESHOLD_DEG
    assert lb_pt > THRESHOLD_DEG and lb_r060 > THRESHOLD_DEG and lb_pt_220 > THRESHOLD_DEG
    ub_main = verify_and_report_config("MAIN_STRONGEST_ADVERSARY_R0.30", MAIN_WORST_CENTER, 0.30, MAIN_ADV_CONFIG)
    pt_cfg = {s: (5.9, ((0.0, 0.0),), (1.0,)) for s in all_9}
    ub_pt = verify_and_report_config("CONTROL_POINT_WORST_R0.00", (16.9470, 277.0000), 0.00, pt_cfg)
    ub_r060 = verify_and_report_config("CONTROL_2X_RADIUS_ADVERSARY_R0.60", R060_WORST_CENTER, 0.60, R060_ADV_CONFIG)
    ce_h0_pt_cfg = {s: (5.9, ((0.0, 0.0),), (1.0,)) for s in (3, 4, 5)}
    v_ce_h0_pt = verify_and_report_config("COUNTEREXAMPLE_H0_ONLY_POINT_R0.00", (15.4000, 264.7000), 0.00, ce_h0_pt_cfg)
    v_ce_h0_ext = verify_and_report_config("COUNTEREXAMPLE_H0_ONLY_EXT_R0.30", CE_H0_EXT_CENTER, 0.30, CE_H0_EXT_CONFIG)
    v_ce_l220_ext = verify_and_report_config("COUNTEREXAMPLE_LAM220_ONLY_EXT_R0.30", CE_LAM220_EXT_CENTER, 0.30, CE_LAM220_EXT_CONFIG)
    assert v_ce_h0_pt <= THRESHOLD_DEG and v_ce_h0_ext <= THRESHOLD_DEG and v_ce_l220_ext <= THRESHOLD_DEG
    check_bandwidth_and_declination()
    print(f"FINAL_SUMMARY: HYPOTHESIS SUPPORTED | continuum_LB={lb_main_c:.6f} deg | adversarial_UB={ub_main:.6f} deg | threshold={THRESHOLD_DEG:.2f} deg")
    sum_ctrl = (
        f"CONTROLS_SUMMARY: point_R0=[{lb_pt:.6f}, {ub_pt:.6f}] deg | "
        f"double_R0.60=[{lb_r060:.6f}, {ub_r060:.6f}] deg | "
        f"H0_only_CE={v_ce_h0_ext:.6f} deg (pt {v_ce_h0_pt:.6f} deg) | "
        f"lam220_only_CE={v_ce_l220_ext:.6f} deg (pt_LB {lb_pt_220:.6f} deg)"
    )
    print(sum_ctrl)
#
if __name__ == "__main__":
    main()
