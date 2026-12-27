#!/usr/bin/env python3
import math
import random

def matmul(A, B):
    rows_a = len(A)
    cols_a = len(A[0])
    cols_b = len(B[0])
    out = [[0.0 for _ in range(cols_b)] for _ in range(rows_a)]
    for i in range(rows_a):
        for k in range(cols_a):
            aik = A[i][k]
            for j in range(cols_b):
                out[i][j] += aik * B[k][j]
    return out

def transpose(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]

def matvec(A, x):
    return [sum(A[i][j] * x[j] for j in range(len(x))) for i in range(len(A))]

def dot(u, v):
    return sum(u[i] * v[i] for i in range(len(u)))

def inv_sym_pd(M):
    n = len(M)
    aug = [M[i][:] + [1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = col
        for r in range(col + 1, n):
            if abs(aug[r][col]) > abs(aug[piv][col]):
                piv = r
        aug[col], aug[piv] = aug[piv], aug[col]
        div = aug[col][col]
        for j in range(2 * n):
            aug[col][j] /= div
        for r in range(n):
            if r != col:
                factor = aug[r][col]
                for j in range(2 * n):
                    aug[r][j] -= factor * aug[col][j]
    return [row[n:] for row in aug]

def run_verification():
    mu_78 = -269000.0
    sigma_78 = 23000.0
    mu_79 = -280610.0
    sigma_79 = 720.0
    win_low = -260500.0
    win_high = -257870.0
    n_obs = 8
    sigma_obs = 50.0
    b_norm = 50.0
    nongrav = 1.05
    margin_target = 5.0

    zeta_bound = win_low if abs(mu_79 - win_low) <= abs(mu_79 - win_high) else win_high
    d0 = zeta_bound - mu_79
    denom = nongrav * sigma_79

    g_tot_relax = math.sqrt(n_obs) * (sigma_79 / sigma_obs)
    shift_relax = g_tot_relax * b_norm
    margin_relax = (d0 - shift_relax) / denom
    b_fail5_relax = (d0 - margin_target * denom) / g_tot_relax
    b_fail0_relax = d0 / g_tot_relax

    tight_factor = math.sqrt(1.0 - (sigma_79 / sigma_78) ** 2)
    v_hist_min = (sigma_79 ** 4) / (sigma_78 ** 2)
    g_tot_update = g_tot_relax * tight_factor
    shift_update = g_tot_update * b_norm
    margin_update = (d0 - shift_update) / denom
    b_fail5_update = (d0 - margin_target * denom) / g_tot_update
    b_fail0_update = d0 / g_tot_update

    g_single_relax = sigma_79 / (math.sqrt(n_obs) * sigma_obs)
    var_check_relax = (sigma_obs ** 2) * n_obs * (g_single_relax ** 2)
    assert abs(var_check_relax - sigma_79 ** 2) < 1e-9

    d_dim = 6
    p78 = [[2.0 if i == j else 0.25 for j in range(d_dim)] for i in range(d_dim)]
    c_raw = [1.0, -0.5, 0.3, 0.8, -0.2, 0.4]
    scale_c = sigma_78 / math.sqrt(dot(c_raw, matvec(p78, c_raw)))
    c_vec = [val * scale_c for val in c_raw]
    alpha = (sigma_obs / math.sqrt(n_obs)) * math.sqrt(1.0 / (sigma_79 ** 2) - 1.0 / (sigma_78 ** 2))
    u_vec = [0.6, 0.8]
    h_mat = []
    for _ in range(n_obs):
        h_mat.append([alpha * u_vec[0] * c_vec[j] for j in range(d_dim)])
        h_mat.append([alpha * u_vec[1] * c_vec[j] for j in range(d_dim)])
    p78_inv = inv_sym_pd(p78)
    ht_h = matmul(transpose(h_mat), h_mat)
    p79_inv = [[p78_inv[i][j] + ht_h[i][j] / (sigma_obs ** 2) for j in range(d_dim)] for i in range(d_dim)]
    p79 = inv_sym_pd(p79_inv)
    post_var_6d = dot(c_vec, matvec(p79, c_vec))
    assert abs(math.sqrt(post_var_6d) - sigma_79) < 1e-7
    w_vec = matvec(p79, c_vec)
    g_16 = [val / (sigma_obs ** 2) for val in matvec(h_mat, w_vec)]
    gx_sum = sum(g_16[2 * i] for i in range(n_obs))
    gy_sum = sum(g_16[2 * i + 1] for i in range(n_obs))
    g_tot_6d_witness = math.hypot(gx_sum, gy_sum)
    assert abs(g_tot_6d_witness - g_tot_update) < 1e-7

    rng = random.Random(2024)
    max_mc_ratio = 0.0
    for _ in range(500):
        a_mat = [[rng.gauss(0.0, 1.0) for _ in range(d_dim)] for _ in range(d_dim)]
        a_t = transpose(a_mat)
        aa_t = matmul(a_mat, a_t)
        p_prior = [[aa_t[i][j] + (0.05 if i == j else 0.0) for j in range(d_dim)] for i in range(d_dim)]
        c_try = [rng.gauss(0.0, 1.0) for _ in range(d_dim)]
        sc = sigma_78 / math.sqrt(dot(c_try, matvec(p_prior, c_try)))
        c_try = [v * sc for v in c_try]
        h_raw = [[rng.gauss(0.0, 1.0) for _ in range(d_dim)] for _ in range(2 * n_obs)]
        p_prior_inv = inv_sym_pd(p_prior)
        m_info = matmul(transpose(h_raw), h_raw)
        lo, hi = 0.0, 1e5
        for _ in range(55):
            mid = 0.5 * (lo + hi)
            factor = (mid * mid) / (sigma_obs * sigma_obs)
            p_post_inv = [[p_prior_inv[i][j] + factor * m_info[i][j] for j in range(d_dim)] for i in range(d_dim)]
            p_post = inv_sym_pd(p_post_inv)
            if dot(c_try, matvec(p_post, c_try)) > sigma_79 * sigma_79:
                lo = mid
            else:
                hi = mid
        w_try = matvec(p_post, c_try)
        v_hist_try = dot(w_try, matvec(p_prior_inv, w_try))
        assert v_hist_try >= v_hist_min * (1.0 - 1e-7)
        g_try = [mid * val / (sigma_obs * sigma_obs) for val in matvec(h_raw, w_try)]
        gxs = sum(g_try[2 * i] for i in range(n_obs))
        gys = sum(g_try[2 * i + 1] for i in range(n_obs))
        ratio = math.hypot(gxs, gys) / g_tot_update
        if ratio > max_mc_ratio:
            max_mc_ratio = ratio
    assert max_mc_ratio <= 1.0 + 1e-7

    g_tot_100 = math.sqrt(n_obs) * (sigma_79 / 100.0)
    margin_100_b50 = (d0 - g_tot_100 * 50.0) / denom
    g_pitfall_6 = math.sqrt(n_obs) * (sigma_79 / 6.0)
    margin_pitfall_6 = (d0 - g_pitfall_6 * 50.0) / denom

    sigma_corr_relax = math.sqrt(n_obs) * sigma_79
    denom_corr_relax = nongrav * sigma_corr_relax
    margin_corr_with_bias = (d0 - shift_relax) / denom_corr_relax
    b_fail5_corr = (d0 - margin_target * denom_corr_relax) / g_tot_relax

    i_78 = 1.0 / (sigma_78 ** 2)
    i_jwst = 1.0 / (sigma_79 ** 2) - i_78
    z_jwst = (mu_79 / (sigma_79 ** 2) - mu_78 * i_78) / i_jwst
    dz_jwst = math.sqrt(n_obs) * (b_norm / sigma_obs) / math.sqrt(i_jwst)

    def margin_reweight(k_scale, with_bias):
        i_new = i_78 + i_jwst / (k_scale ** 2)
        sig_new = 1.0 / math.sqrt(i_new)
        z_eff = z_jwst + (dz_jwst if with_bias else 0.0)
        mu_new = (i_78 * mu_78 + (i_jwst / (k_scale ** 2)) * z_eff) / i_new
        return (zeta_bound - mu_new) / (nongrav * sig_new)

    lo_k, hi_k = 1.0, 50.0
    for _ in range(60):
        mid_k = 0.5 * (lo_k + hi_k)
        if margin_reweight(mid_k, True) > margin_target:
            lo_k = mid_k
        else:
            hi_k = mid_k
    k_crit_bias = 0.5 * (lo_k + hi_k)

    lo_k2, hi_k2 = 1.0, 50.0
    for _ in range(60):
        mid_k2 = 0.5 * (lo_k2 + hi_k2)
        if margin_reweight(mid_k2, False) > margin_target:
            lo_k2 = mid_k2
        else:
            hi_k2 = mid_k2
    k_crit_nobias = 0.5 * (lo_k2 + hi_k2)
    sigma_sys_crit = sigma_obs * math.sqrt((k_crit_nobias ** 2 - 1.0) / n_obs)

    env_low_3sig = mu_79 - (shift_relax + 3.0 * denom)
    env_high_3sig = mu_79 + (shift_relax + 3.0 * denom)

    print("VERDICT: SUPPORTED")
    print(f"D0_km: {d0:.2f}")
    print(f"Conservative_denom_km: {denom:.2f}")
    print(f"Relaxed_G_tot_km_per_mas: {g_tot_relax:.6f}")
    print(f"Relaxed_max_shift_50mas_km: {shift_relax:.4f}")
    print(f"Relaxed_min_margin: {margin_relax:.6f}")
    print(f"Relaxed_B_fail_5x_mas: {b_fail5_relax:.4f}")
    print(f"Relaxed_B_zero_margin_mas: {b_fail0_relax:.4f}")
    print(f"Update_tight_factor: {tight_factor:.9f}")
    print(f"Update_V_hist_min_km2: {v_hist_min:.4f}")
    print(f"Update_G_tot_km_per_mas: {g_tot_update:.6f}")
    print(f"Update_max_shift_50mas_km: {shift_update:.4f}")
    print(f"Update_min_margin: {margin_update:.6f}")
    print(f"Update_B_fail_5x_mas: {b_fail5_update:.4f}")
    print(f"Update_B_zero_margin_mas: {b_fail0_update:.4f}")
    print(f"Witness_6D_G_tot_km_per_mas: {g_tot_6d_witness:.6f}")
    print(f"MC_500_6D_max_ratio: {max_mc_ratio:.6f}")
    print(f"Alt_100mas_weight_50mas_bias_margin: {margin_100_b50:.6f}")
    print(f"Pitfall_6mas_RMS_as_sigma_margin: {margin_pitfall_6:.6f}")
    print(f"Ext_Correlated_denom_km: {denom_corr_relax:.4f}")
    print(f"Ext_Correlated_margin_with_50mas_bias: {margin_corr_with_bias:.6f}")
    print(f"Ext_Correlated_B_fail_5x_mas: {b_fail5_corr:.4f}")
    print(f"Ext_Reweight_sigma_crit_with_bias_mas: {k_crit_bias * sigma_obs:.4f}")
    print(f"Ext_Reweight_sigma_crit_nobias_mas: {k_crit_nobias * sigma_obs:.4f}")
    print(f"Ext_Reweight_GLS_sigma_sys_crit_mas: {sigma_sys_crit:.4f}")
    print(f"Falsifiable_2028_3sigma_plus_50mas_km: [{env_low_3sig:.2f}, {env_high_3sig:.2f}]")

if __name__ == "__main__":
    run_verification()
