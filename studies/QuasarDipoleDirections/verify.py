import heapq
import itertools
import math

FP_PAD = 1e-15

DATA = {
    "Q20": {
        "kin": 0.0053,
        "ml": (0.0145, 0.0030, 309.7, 23.7),
        "abc": (0.0109, 0.0049, 0.0047, 302.0, 36.3),
    },
    "Cat": {
        "kin": 0.0072,
        "ml": (0.0124, 0.0017, 191.4, 34.7),
        "abc": (0.0130, 0.0029, 0.0023, 193.5, 35.0),
    },
    "Q20_nozodi": {
        "kin": 0.0053,
        "ml": (0.0153, 0.0030, 319.8, 28.1),
        "abc": (0.0123, 0.0036, 0.0044, 311.3, 37.4),
    },
    "Cat_nozodi": {
        "kin": 0.0072,
        "ml": (0.0116, 0.0016, 197.2, 43.8),
        "abc": (0.0124, 0.0025, 0.0025, 199.7, 43.0),
    },
    "Q205": {
        "kin": 0.0047,
        "ml": (0.0178, 0.0023, 337.8, 26.3),
        "abc": (0.0134, 0.0029, 0.0041, 340.4, 33.2),
    },
    "Q205_nozodi": {
        "kin": 0.0047,
        "ml": (0.0211, 0.0022, 336.5, 32.4),
        "abc": (0.0166, 0.0029, 0.0040, 337.5, 41.3),
    },
}

L_KIN = 264.0
B_KIN = 48.3
THRESHOLD = 0.005

PAIRS = (
    ("Q20", "Cat"),
    ("Q20_nozodi", "Cat_nozodi"),
    ("Q205", "Cat"),
    ("Q205_nozodi", "Cat_nozodi"),
)


def sph_to_cart(amp, l_deg, b_deg):
    l_rad = math.radians(l_deg)
    b_rad = math.radians(b_deg)
    cb = math.cos(b_rad)
    return (
        amp * cb * math.cos(l_rad),
        amp * cb * math.sin(l_rad),
        amp * math.sin(b_rad),
    )


def cart_to_sph(vec):
    norm = math.hypot(vec[0], vec[1], vec[2])
    if norm == 0.0:
        return (0.0, 0.0, 0.0)
    z_clip = max(-1.0, min(1.0, vec[2] / norm))
    b_deg = math.degrees(math.asin(z_clip))
    l_deg = math.degrees(math.atan2(vec[1], vec[0])) % 360.0
    return (norm, l_deg, b_deg)


def v_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def v_sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def v_scale(s, a):
    return (s * a[0], s * a[1], s * a[2])


def v_dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def v_cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def v_norm(a):
    return math.hypot(a[0], a[1], a[2])


def ray_cost_given_dir(r1, r2, u_dir):
    a1 = max(0.0, v_dot(r1, u_dir))
    a2 = max(0.0, v_dot(r2, u_dir))
    d1 = v_norm(v_sub(r1, v_scale(a1, u_dir)))
    d2 = v_norm(v_sub(r2, v_scale(a2, u_dir)))
    return (max(d1, d2), a1, a2, d1, d2)


def solve_minimax_ray(r1, r2):
    n1 = v_norm(r1)
    n2 = v_norm(r2)
    dot12 = v_dot(r1, r2)
    min_sq = min(n1 * n1, n2 * n2)
    if dot12 > -min_sq:
        s_vec = v_add(r1, r2)
        s_norm = v_norm(s_vec)
        n_opt = v_scale(1.0 / s_norm, s_vec)
        m_val = v_norm(v_cross(r1, r2)) / s_norm
        a1 = v_dot(r1, n_opt)
        a2 = v_dot(r2, n_opt)
        d1 = v_norm(v_sub(r1, v_scale(a1, n_opt)))
        d2 = v_norm(v_sub(r2, v_scale(a2, n_opt)))
        t_dual = (n1 * n1 + dot12) / (s_norm * s_norm)
        regime = "INTERIOR"
    else:
        regime = "BOUNDARY_ZERO"
        if n1 == 0.0 and n2 == 0.0:
            n_opt = (1.0, 0.0, 0.0)
            m_val, a1, a2, d1, d2, t_dual = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        elif n1 >= n2:
            n_opt = v_scale(1.0 / n1, r1)
            m_val, a1, a2, d1, d2, t_dual = (n2, n1, 0.0, 0.0, n2, 1.0)
        else:
            n_opt = v_scale(1.0 / n2, r2)
            m_val, a1, a2, d1, d2, t_dual = (n1, 0.0, n2, n1, 0.0, 0.0)
    dual_vec = v_sub(v_scale(1.0 - t_dual, r1), v_scale(t_dual, r2))
    m_dual = v_norm(dual_vec)
    ang_deg = 0.0
    if n1 * n2 > 0.0:
        c_ang = max(-1.0, min(1.0, dot12 / (n1 * n2)))
        ang_deg = math.degrees(math.acos(c_ang))
    _, l_opt, b_opt = cart_to_sph(n_opt)
    return {
        "M": m_val,
        "M_dual": m_dual,
        "t_dual": t_dual,
        "n_opt": n_opt,
        "l_opt": l_opt,
        "b_opt": b_opt,
        "a1": a1,
        "a2": a2,
        "d1": d1,
        "d2": d2,
        "R1": n1,
        "R2": n2,
        "angle_deg": ang_deg,
        "regime": regime,
    }


def solve_undirected_line(r1, r2):
    m_same = solve_minimax_ray(r1, r2)["M"]
    m_opp = solve_minimax_ray(r1, v_scale(-1.0, r2))["M"]
    return min(m_same, m_opp)


def numerical_sphere_check(r1, r2, n_fib=6000):
    golden = math.pi * (1.0 + math.sqrt(5.0))
    best_cost = 1e9
    best_u = (1.0, 0.0, 0.0)
    for idx in range(n_fib):
        z_val = 1.0 - 2.0 * (idx + 0.5) / n_fib
        rad = math.sqrt(max(0.0, 1.0 - z_val * z_val))
        phi = golden * (idx + 0.5)
        u_cand = (rad * math.cos(phi), rad * math.sin(phi), z_val)
        cost = ray_cost_given_dir(r1, r2, u_cand)[0]
        if cost < best_cost:
            best_cost = cost
            best_u = u_cand
    _, l_cur, b_cur = cart_to_sph(best_u)
    step = 2.0
    while step > 1e-10:
        improved = False
        for dl, db in ((step, 0.0), (-step, 0.0), (0.0, step), (0.0, -step)):
            b_try = max(-90.0, min(90.0, b_cur + db))
            l_try = (l_cur + dl) % 360.0
            u_try = sph_to_cart(1.0, l_try, b_try)
            c_try = ray_cost_given_dir(r1, r2, u_try)[0]
            if c_try < best_cost:
                best_cost = c_try
                l_cur, b_cur = l_try, b_try
                improved = True
        if not improved:
            step *= 0.5
    return best_cost


def int_cos_deg(lo, hi):
    r_lo = math.radians(lo)
    r_hi = math.radians(hi)
    c1 = math.cos(r_lo)
    c2 = math.cos(r_hi)
    mn = min(c1, c2)
    mx = max(c1, c2)
    k_start = math.ceil(lo / 180.0)
    k_end = math.floor(hi / 180.0)
    for k_val in range(k_start, k_end + 1):
        if k_val % 2 == 0:
            mx = 1.0
        else:
            mn = -1.0
    return (max(-1.0, mn - FP_PAD), min(1.0, mx + FP_PAD))


def int_sin_deg(lo, hi):
    return int_cos_deg(lo - 90.0, hi - 90.0)


def int_mul(a, b):
    prods = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(prods) - FP_PAD, max(prods) + FP_PAD)


def int_sub(a, b):
    return (a[0] - b[1] - FP_PAD, a[1] - b[0] + FP_PAD)


def int_sph(d_int, l_int, b_int):
    cl = int_cos_deg(l_int[0], l_int[1])
    sl = int_sin_deg(l_int[0], l_int[1])
    cb = int_cos_deg(b_int[0], b_int[1])
    sb = int_sin_deg(b_int[0], b_int[1])
    return (
        int_mul(d_int, int_mul(cb, cl)),
        int_mul(d_int, int_mul(cb, sl)),
        int_mul(d_int, sb),
    )


def certified_box_lb(box):
    d1_b = int_sph(box[0], box[1], box[2])
    d2_b = int_sph(box[3], box[4], box[5])
    k1_b = int_sph(box[6], box[8], box[9])
    k2_b = int_sph(box[7], box[8], box[9])
    r1_b = tuple(int_sub(d1_b[j], k1_b[j]) for j in range(3))
    r2_b = tuple(int_sub(d2_b[j], k2_b[j]) for j in range(3))
    r1_c = tuple(0.5 * (r1_b[j][0] + r1_b[j][1]) for j in range(3))
    r2_c = tuple(0.5 * (r2_b[j][0] + r2_b[j][1]) for j in range(3))
    rad1 = math.hypot(
        0.5 * (r1_b[0][1] - r1_b[0][0]),
        0.5 * (r1_b[1][1] - r1_b[1][0]),
        0.5 * (r1_b[2][1] - r1_b[2][0]),
    ) + 1e-14
    rad2 = math.hypot(
        0.5 * (r2_b[0][1] - r2_b[0][0]),
        0.5 * (r2_b[1][1] - r2_b[1][0]),
        0.5 * (r2_b[2][1] - r2_b[2][0]),
    ) + 1e-14
    res_c = solve_minimax_ray(r1_c, r2_c)
    lb_ball = res_c["M"] - max(rad1, rad2)
    t_c = res_c["t_dual"]
    p_c = v_sub(v_scale(1.0 - t_c, r1_c), v_scale(t_c, r2_c))
    np_c = v_norm(p_c)
    lb_hyp = 0.0
    if np_c > 0.0:
        w_ub = np_c * (1.0 + 1e-14)
        dot1 = 0.0
        dot2 = 0.0
        for j in range(3):
            if p_c[j] >= 0.0:
                dot1 += p_c[j] * r1_b[j][0] - FP_PAD
            else:
                dot1 += p_c[j] * r1_b[j][1] - FP_PAD
            if -p_c[j] >= 0.0:
                dot2 += (-p_c[j]) * r2_b[j][0] - FP_PAD
            else:
                dot2 += (-p_c[j]) * r2_b[j][1] - FP_PAD
        lb_hyp = max(0.0, min(dot1, dot2) / w_ub)
    return max(lb_ball, lb_hyp)


def eval_10d(params):
    r1 = v_sub(
        sph_to_cart(params[0], params[1], params[2]),
        sph_to_cart(params[6], params[8], params[9]),
    )
    r2 = v_sub(
        sph_to_cart(params[3], params[4], params[5]),
        sph_to_cart(params[7], params[8], params[9]),
    )
    return solve_minimax_ray(r1, r2)


def get_sample_tuple(name, method):
    rec = DATA[name]
    if method == "ml":
        d_val, err, l_val, b_val = rec["ml"]
        return (d_val, err, err, l_val, b_val, rec["kin"])
    d_val, err_lo, err_hi, l_val, b_val = rec["abc"]
    return (d_val, err_lo, err_hi, l_val, b_val, rec["kin"])


def minimize_2d_box(func, b1, b2, extra_cands=()):
    n_grid = 161
    best_val = 1e9
    best_pt = (0.5 * (b1[0] + b1[1]), 0.5 * (b2[0] + b2[1]))
    xs = [b1[0] + (b1[1] - b1[0]) * i / (n_grid - 1) for i in range(n_grid)]
    ys = [b2[0] + (b2[1] - b2[0]) * j / (n_grid - 1) for j in range(n_grid)]
    for xv in xs:
        for yv in ys:
            val = func(xv, yv)
            if val < best_val:
                best_val = val
                best_pt = (xv, yv)
    for xv, yv in extra_cands:
        xc = max(b1[0], min(b1[1], xv))
        yc = max(b2[0], min(b2[1], yv))
        val = func(xc, yc)
        if val < best_val:
            best_val = val
            best_pt = (xc, yc)
    sx = (b1[1] - b1[0]) / (n_grid - 1)
    sy = (b2[1] - b2[0]) / (n_grid - 1)
    cx, cy = best_pt
    while max(sx, sy) > 1e-13:
        improved = False
        for dx, dy in (
            (sx, 0.0),
            (-sx, 0.0),
            (0.0, sy),
            (0.0, -sy),
            (sx, sy),
            (sx, -sy),
            (-sx, sy),
            (-sx, -sy),
        ):
            nx = max(b1[0], min(b1[1], cx + dx))
            ny = max(b2[0], min(b2[1], cy + dy))
            val = func(nx, ny)
            if val < best_val - 1e-16:
                best_val = val
                cx, cy = nx, ny
                improved = True
        if not improved:
            sx *= 0.5
            sy *= 0.5
    return (best_val, cx, cy)


def main():
    print("=== QD01 VERIFICATION SUITE (PYTHON 3 STDLIB ONLY) ===")
    nom = (0.0145, 309.7, 23.7, 0.0124, 191.4, 34.7, 0.0053, 0.0072, 264.0, 48.3)
    hulp = (0.00005, 0.05, 0.05, 0.00005, 0.05, 0.05, 0.00005, 0.00005, 0.05, 0.05)

    r1_main = v_sub(sph_to_cart(0.0145, 309.7, 23.7), sph_to_cart(0.0053, L_KIN, B_KIN))
    r2_main = v_sub(sph_to_cart(0.0124, 191.4, 34.7), sph_to_cart(0.0072, L_KIN, B_KIN))
    res_main = solve_minimax_ray(r1_main, r2_main)
    num_main = numerical_sphere_check(r1_main, r2_main)
    line_main = solve_undirected_line(r1_main, r2_main)

    print("")
    print("1. MAIN TEST: Q20 + Cat (Table 2 ML)")
    _, l_r1, b_r1 = cart_to_sph(r1_main)
    _, l_r2, b_r2 = cart_to_sph(r2_main)
    print(f"r1_Q20_cart = ({r1_main[0]:.8f}, {r1_main[1]:.8f}, {r1_main[2]:.8f})")
    print(f"r1_Q20_sph  = (R={res_main['R1']:.8f}, l={l_r1:.4f} deg, b={b_r1:.4f} deg)")
    print(f"r2_Cat_cart = ({r2_main[0]:.8f}, {r2_main[1]:.8f}, {r2_main[2]:.8f})")
    print(f"r2_Cat_sph  = (R={res_main['R2']:.8f}, l={l_r2:.4f} deg, b={b_r2:.4f} deg)")
    print(f"angle(r1, r2) = {res_main['angle_deg']:.6f} deg")
    print(f"Global minimax M* (analytic)  = {res_main['M']:.10f}")
    print(f"Global minimax M* (dual cert) = {res_main['M_dual']:.10f} (t*={res_main['t_dual']:.8f})")
    print(f"Global minimax M* (numerical) = {num_main:.10f} (|diff|={abs(res_main['M'] - num_main):.2e})")
    print(f"Undirected-line misuse value  = {line_main:.10f}")
    print(f"Regime = {res_main['regime']}")
    n_m = res_main["n_opt"]
    print(f"Optimal common unit dir cart  = ({n_m[0]:.8f}, {n_m[1]:.8f}, {n_m[2]:.8f})")
    print(f"Optimal common unit dir (l,b) = ({res_main['l_opt']:.4f} deg, {res_main['b_opt']:.4f} deg)")
    print(f"Optimal responses (a_Q20, a_Cat) = ({res_main['a1']:.8f}, {res_main['a2']:.8f})")
    print(f"Correction norms  (d_Q20, d_Cat) = ({res_main['d1']:.8f}, {res_main['d2']:.8f})")

    print("")
    print("2. ROUNDING SENSITIVITY (+/- 0.5 ULP ON ALL 10 PRINTED INPUTS)")
    min_c = 1e9
    max_c = -1e9
    min_x = nom
    max_x = nom
    n_bdry = 0
    for signs in itertools.product((-1.0, 1.0), repeat=10):
        cand = tuple(nom[i] + signs[i] * hulp[i] for i in range(10))
        ev = eval_10d(cand)
        if ev["regime"] != "INTERIOR":
            n_bdry += 1
        if ev["M"] < min_c:
            min_c = ev["M"]
            min_x = cand
        if ev["M"] > max_c:
            max_c = ev["M"]
            max_x = cand

    min_c8 = 1e9
    max_c8 = -1e9
    for signs8 in itertools.product((-1.0, 1.0), repeat=8):
        cand8 = tuple(nom[i] + (signs8[i] * hulp[i] if i < 8 else 0.0) for i in range(10))
        m8 = eval_10d(cand8)["M"]
        min_c8 = min(min_c8, m8)
        max_c8 = max(max_c8, m8)

    init_box = tuple((nom[i] - hulp[i], nom[i] + hulp[i]) for i in range(10))
    lb_1box = certified_box_lb(init_box)
    euc_w = (
        1.0,
        0.0145 * math.pi / 180.0,
        0.0145 * math.pi / 180.0,
        1.0,
        0.0124 * math.pi / 180.0,
        0.0124 * math.pi / 180.0,
        1.0,
        1.0,
        0.0072 * math.pi / 180.0,
        0.0072 * math.pi / 180.0,
    )
    pq = [(lb_1box, 0, init_box)]
    best_ub = min_c
    uid = 1
    for _ in range(1000):
        lb_cur, _, bx = heapq.heappop(pq)
        if best_ub - lb_cur < 1e-6:
            heapq.heappush(pq, (lb_cur, 0, bx))
            break
        s_dim = max(range(10), key=lambda i: euc_w[i] * (bx[i][1] - bx[i][0]))
        lo_v, hi_v = bx[s_dim]
        mid_v = 0.5 * (lo_v + hi_v)
        for sub_i in ((lo_v, mid_v), (mid_v, hi_v)):
            nbx = bx[:s_dim] + (sub_i,) + bx[s_dim + 1 :]
            mid_pt = tuple(0.5 * (nbx[j][0] + nbx[j][1]) for j in range(10))
            m_mid = eval_10d(mid_pt)["M"]
            if m_mid < best_ub:
                best_ub = m_mid
            slb = certified_box_lb(nbx)
            if slb < best_ub:
                heapq.heappush(pq, (slb, uid, nbx))
                uid += 1
    cert_lb = pq[0][0]
    ev_min = eval_10d(min_x)
    print(f"10D 1024-corner min M* (strongest counterexample) = {min_c:.10f}")
    print(f"Strongest counterexample inputs = {tuple(round(v, 6) for v in min_x)}")
    print(f"Strongest counterexample dir=(l={ev_min['l_opt']:.2f}, b={ev_min['b_opt']:.2f}), a1={ev_min['a1']:.6f}, a2={ev_min['a2']:.6f}, reg={ev_min['regime']}")
    print(f"10D 1024-corner max M* = {max_c:.10f}")
    print(f"10D max corner inputs  = {tuple(round(v, 6) for v in max_x)}")
    print(f"10D corners in BOUNDARY_ZERO = {n_bdry} / 1024")
    print(f"10D single-box interval certified LB = {lb_1box:.10f}")
    print(f"10D branch-and-bound certified LB    = {cert_lb:.10f} ( > {THRESHOLD:.4f} )")
    print(f"8D (fixed kinematic dir) corner range = ({min_c8:.10f}, {max_c8:.10f})")

    print("")
    print("3. ALL 8 SAME-MASK PAIRS (2 DEPTHS x 2 TEMPLATES x 2 ESTIMATORS)")
    max_num_gap = 0.0
    for q_name, c_name in PAIRS:
        for mth in ("ml", "abc"):
            dq, _, _, lq, bq, kq = get_sample_tuple(q_name, mth)
            dc, _, _, lc, bc, kc = get_sample_tuple(c_name, mth)
            r1 = v_sub(sph_to_cart(dq, lq, bq), sph_to_cart(kq, L_KIN, B_KIN))
            r2 = v_sub(sph_to_cart(dc, lc, bc), sph_to_cart(kc, L_KIN, B_KIN))
            res = solve_minimax_ray(r1, r2)
            m_num = numerical_sphere_check(r1, r2, n_fib=3000)
            max_num_gap = max(max_num_gap, abs(res["M"] - m_num))
            m_ln = solve_undirected_line(r1, r2)
            nm10 = (dq, lq, bq, dc, lc, bc, kq, kc, L_KIN, B_KIN)
            c10_min = min(
                eval_10d(tuple(nm10[i] + s[i] * hulp[i] for i in range(10)))["M"]
                for s in itertools.product((-1.0, 1.0), repeat=10)
            )
            bx10 = tuple((nm10[i] - hulp[i], nm10[i] + hulp[i]) for i in range(10))
            lb10 = certified_box_lb(bx10)
            print(
                f"{q_name}+{c_name} ({mth.upper()}): M*={res['M']:.6f}, ulp_corner_min={c10_min:.6f}, "
                f"cert_ulp_LB={lb10:.6f}, line={m_ln:.6f}, reg={res['regime']}, "
                f"dir=({res['l_opt']:.2f},{res['b_opt']:.2f}), a1={res['a1']:.6f}, a2={res['a2']:.6f}, "
                f"R1={res['R1']:.6f}, R2={res['R2']:.6f}, ang={res['angle_deg']:.2f}"
            )
    print(f"Max analytic-vs-numerical discrepancy across all 8 pairs = {max_num_gap:.2e}")

    print("")
    print("4. KINEMATIC RESPONSE +/- 20% STRESS TEST & TRANSVERSE INVARIANT FLOOR")
    u_kin = sph_to_cart(1.0, L_KIN, B_KIN)
    for q_name, c_name in PAIRS:
        for mth in ("ml", "abc"):
            dq, _, _, lq, bq, kq = get_sample_tuple(q_name, mth)
            dc, _, _, lc, bc, kc = get_sample_tuple(c_name, mth)
            d1_v = sph_to_cart(dq, lq, bq)
            d2_v = sph_to_cart(dc, lc, bc)
            d1_p = v_sub(d1_v, v_scale(v_dot(d1_v, u_kin), u_kin))
            d2_p = v_sub(d2_v, v_scale(v_dot(d2_v, u_kin), u_kin))
            res_p = solve_minimax_ray(d1_p, d2_p)
            s1_p = max(0.8, min(1.2, v_dot(d1_v, u_kin) / kq))
            s2_p = max(0.8, min(1.2, v_dot(d2_v, u_kin) / kc))
            cands = [(s1_p, s2_p), (0.8, s2_p), (1.0, s2_p), (1.2, s2_p), (s1_p, 0.8), (s1_p, 1.2)]
            tp = res_p["t_dual"]
            if 0.0 < tp < 1.0:
                mu_o = v_dot(v_sub(v_scale(1.0 - tp, d1_v), v_scale(tp, d2_v)), u_kin)
                for s1_t in (0.8, 0.9, 1.0, 1.1, 1.2):
                    s2_t = ((1.0 - tp) * kq * s1_t - mu_o) / (tp * kc)
                    if 0.8 <= s2_t <= 1.2:
                        cands.append((s1_t, s2_t))

            def f_kin(s1, s2):
                ra = v_sub(d1_v, v_scale(s1 * kq, u_kin))
                rb = v_sub(d2_v, v_scale(s2 * kc, u_kin))
                return solve_minimax_ray(ra, rb)["M"]

            m_min, s1_o, s2_o = minimize_2d_box(f_kin, (0.8, 1.2), (0.8, 1.2), cands)
            ra_o = v_sub(d1_v, v_scale(s1_o * kq, u_kin))
            rb_o = v_sub(d2_v, v_scale(s2_o * kc, u_kin))
            ro = solve_minimax_ray(ra_o, rb_o)
            flat_s1 = abs(f_kin(0.8, s2_o) - m_min) < 1e-12 and abs(f_kin(1.2, s2_o) - m_min) < 1e-12
            flat_s2 = abs(f_kin(s1_o, 0.8) - m_min) < 1e-12 and abs(f_kin(s1_o, 1.2) - m_min) < 1e-12
            oblique = (not flat_s1) and (not flat_s2) and abs(m_min - res_p["M"]) < 1e-12
            if flat_s1:
                s_tag = f"s1 in (0.8,1.2), s2={s2_o:.4f}"
            elif flat_s2:
                s_tag = f"s1={s1_o:.4f}, s2 in (0.8,1.2)"
            elif oblique:
                s_tag = f"oblique_line_rep=({s1_o:.4f},{s2_o:.4f})"
            else:
                s_tag = f"s1={s1_o:.4f}, s2={s2_o:.4f}"
            print(
                f"{q_name}+{c_name} ({mth.upper()}): min_M*={m_min:.6f} ({s_tag}), "
                f"M_perp_floor={res_p['M']:.6f}, perp_ang={res_p['angle_deg']:.2f}, "
                f"reg={ro['regime']}, dir=({ro['l_opt']:.2f},{ro['b_opt']:.2f}), a1={ro['a1']:.6f}, a2={ro['a2']:.6f}"
            )

    print("")
    print("5. MEASURED AMPLITUDE ERROR DETERMINISTIC RANGE TEST (ANGLES FIXED)")
    for q_name, c_name in PAIRS:
        for mth in ("ml", "abc"):
            dq, eq_lo, eq_hi, lq, bq, kq = get_sample_tuple(q_name, mth)
            dc, ec_lo, ec_hi, lc, bc, kc = get_sample_tuple(c_name, mth)
            u1 = sph_to_cart(1.0, lq, bq)
            u2 = sph_to_cart(1.0, lc, bc)
            k1_v = sph_to_cart(kq, L_KIN, B_KIN)
            k2_v = sph_to_cart(kc, L_KIN, B_KIN)
            b_d1 = (dq - eq_lo, dq + eq_hi)
            b_d2 = (dc - ec_lo, dc + ec_hi)
            d1_p = v_dot(k1_v, u1)
            d2_p = v_dot(k2_v, u2)
            cands_d = [(d1_p, d2_p), (b_d1[0], b_d2[0]), (d1_p, b_d2[0]), (b_d1[0], d2_p)]

            def f_amp(a_q, a_c):
                ra = v_sub(v_scale(a_q, u1), k1_v)
                rb = v_sub(v_scale(a_c, u2), k2_v)
                return solve_minimax_ray(ra, rb)["M"]

            m_min, d1_o, d2_o = minimize_2d_box(f_amp, b_d1, b_d2, cands_d)
            ro = solve_minimax_ray(v_sub(v_scale(d1_o, u1), k1_v), v_sub(v_scale(d2_o, u2), k2_v))
            print(
                f"{q_name}+{c_name} ({mth.upper()}) D1 in ({b_d1[0]:.4f},{b_d1[1]:.4f}), D2 in ({b_d2[0]:.4f},{b_d2[1]:.4f}): "
                f"min_M*={m_min:.6f} at D=({d1_o:.4f},{d2_o:.4f}), reg={ro['regime']}, "
                f"dir=({ro['l_opt']:.2f},{ro['b_opt']:.2f}), a1={ro['a1']:.6f}, a2={ro['a2']:.6f}"
            )

    u1_m = sph_to_cart(1.0, 309.7, 23.7)
    u2_m = sph_to_cart(1.0, 191.4, 34.7)
    k1_m = sph_to_cart(0.0053, L_KIN, B_KIN)
    k2_m = sph_to_cart(0.0072, L_KIN, B_KIN)
    lo_k, hi_k = (0.0, 4.5)
    for _ in range(80):
        mk = 0.5 * (lo_k + hi_k)
        rk1 = v_sub(v_scale(0.0145 - mk * 0.0030, u1_m), k1_m)
        rk2 = v_sub(v_scale(0.0124 - mk * 0.0017, u2_m), k2_m)
        if solve_minimax_ray(rk1, rk2)["M"] > THRESHOLD:
            lo_k = mk
        else:
            hi_k = mk
    k_crit = 0.5 * (lo_k + hi_k)
    r2_floor = v_norm(v_cross(k2_m, u2_m))
    print(f"Main Test fixed-angle Cat residual floor for any D_Cat>=0 = {r2_floor:.6f}")
    print(f"Main Test critical sigma multiplier to reach M*=0.005     = {k_crit:.6f} sigma")

    print("")
    verdict = "SUPPORTED" if (res_main["M"] > THRESHOLD and cert_lb > THRESHOLD) else "UNRESOLVED"
    print(f"FINAL VERDICT = {verdict}")


if __name__ == "__main__":
    main()
