from pathlib import Path
import math
import sys
import numpy as np

HB01_SNAPSHOT = Path(__file__).with_name('HB01-input.txt').read_text(encoding='utf-8')

THRESHOLD_MAG = 0.075

def canonical_sn(raw_name):
    s = raw_name.strip()
    if s.upper().startswith("SN"):
        s = s[2:]
    if s.upper().startswith("ASAS") and not s.upper().startswith("ASASSN-"):
        s = "ASASSN-" + s[4:]
    return s

def parse_snapshot(text):
    li_rows = []
    dhawan_raw = []
    h0dn_files = {}
    mode = None
    curr_file = None
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line or line in ("BEGIN HB01", "END HB01"):
            continue
        if line.startswith("Li 2504.08921v1"):
            mode = "li"
            continue
        if line.startswith("Dhawan 2612.05932v1"):
            mode = "dhawan"
            continue
        if line.startswith("H0DN "):
            mode = "h0dn"
            continue
        if line.startswith("FILE "):
            curr_file = line.split()[1]
            h0dn_files[curr_file] = []
            mode = "file"
            continue
        if line.startswith("idx ") or line.startswith("index "):
            continue
        if mode == "li":
            p = line.split()
            li_rows.append({
                "idx": int(p[0]),
                "host": p[1],
                "mu_TRGB": float(p[2]),
                "sigma_mu": float(p[3]),
                "SN_raw": p[4],
                "SN": canonical_sn(p[4]),
                "m_Li": float(p[5]),
                "sigma_m": float(p[6]),
            })
        elif mode == "dhawan":
            dhawan_raw.extend(line.split())
        elif mode == "file":
            p = line.split()
            h0dn_files[curr_file].append({
                "index": int(p[0]),
                "host": p[1],
                "SN_raw": p[2],
                "SN": canonical_sn(p[2]),
                "value": float(p[3]),
                "sigma": float(p[4]),
                "val_str": p[3],
                "sig_str": p[4],
            })
    return li_rows, dhawan_raw, h0dn_files

def build_covariance(rows, sig_key):
    n = len(rows)
    cov = np.zeros((n, n), dtype=float)
    for i in range(n):
        cov[i, i] += rows[i][sig_key] ** 2
        for j in range(n):
            if rows[i]["host"] == rows[j]["host"]:
                cov[i, j] += rows[i]["sigma_mu"] * rows[j]["sigma_mu"]
    return cov

def gls_contrast(rows, val_key, sig_key):
    valid = [r for r in rows if (r[val_key] is not None and r[sig_key] is not None)]
    y = np.array([r[val_key] - r["mu_TRGB"] for r in valid], dtype=float)
    cov = build_covariance(valid, sig_key)
    assert np.allclose(cov, cov.T, atol=1e-15)
    eigvals = np.linalg.eigvalsh(cov)
    assert np.all(eigvals > 0.0)
    idx_s = np.array([i for i, r in enumerate(valid) if r["selected"]], dtype=int)
    idx_u = np.array([i for i, r in enumerate(valid) if not r["selected"]], dtype=int)
    cov_ss = cov[np.ix_(idx_s, idx_s)]
    cov_uu = cov[np.ix_(idx_u, idx_u)]
    cov_us = cov[np.ix_(idx_u, idx_s)]
    ones_s = np.ones(len(idx_s), dtype=float)
    ones_u = np.ones(len(idx_u), dtype=float)
    inv_s1 = np.linalg.solve(cov_ss, ones_s)
    inv_u1 = np.linalg.solve(cov_uu, ones_u)
    w_s = inv_s1 / float(ones_s @ inv_s1)
    w_u = inv_u1 / float(ones_u @ inv_u1)
    assert abs(float(np.sum(w_s)) - 1.0) < 1e-13
    assert abs(float(np.sum(w_u)) - 1.0) < 1e-13
    mean_s = float(w_s @ y[idx_s])
    mean_u = float(w_u @ y[idx_u])
    var_s = float(w_s @ cov_ss @ w_s)
    var_u = float(w_u @ cov_uu @ w_u)
    cross_cov = float(w_u @ cov_us @ w_s)
    diff = mean_u - mean_s
    err = math.sqrt(var_u + var_s - 2.0 * cross_cov)
    x_mat = np.zeros((len(valid), 2), dtype=float)
    x_mat[idx_u, 0] = 1.0
    x_mat[idx_s, 1] = 1.0
    cinv_x = np.linalg.solve(cov, x_mat)
    cov_beta = np.linalg.inv(x_mat.T @ cinv_x)
    beta = cov_beta @ (cinv_x.T @ y)
    diff_joint = float(beta[0] - beta[1])
    err_joint = math.sqrt(float(cov_beta[0, 0] + cov_beta[1, 1] - 2.0 * cov_beta[0, 1]))
    return {
        "n_u": len(idx_u),
        "n_s": len(idx_s),
        "mean_u": mean_u,
        "err_u": math.sqrt(var_u),
        "mean_s": mean_s,
        "err_s": math.sqrt(var_s),
        "cross_cov": cross_cov,
        "diff": diff,
        "err": err,
        "pct_h0": (10.0 ** (0.2 * diff) - 1.0) * 100.0,
        "diff_joint": diff_joint,
        "err_joint": err_joint,
    }

def equal_host_contrast(rows, val_key, sig_key, mode="equal_siblings"):
    valid = [r for r in rows if (r[val_key] is not None and r[sig_key] is not None)]
    y = np.array([r[val_key] - r["mu_TRGB"] for r in valid], dtype=float)
    cov = build_covariance(valid, sig_key)
    idx_s = np.array([i for i, r in enumerate(valid) if r["selected"]], dtype=int)
    idx_u = np.array([i for i, r in enumerate(valid) if not r["selected"]], dtype=int)
    def host_weights(idxs):
        hosts = []
        for idx in idxs:
            h = valid[idx]["host"]
            if h not in hosts:
                hosts.append(h)
        w = np.zeros(len(idxs), dtype=float)
        n_h = len(hosts)
        for h in hosts:
            pos = [k for k, idx in enumerate(idxs) if valid[idx]["host"] == h]
            if mode == "equal_siblings":
                for k in pos:
                    w[k] = 1.0 / (n_h * len(pos))
            else:
                iv = np.array([1.0 / (valid[idxs[k]][sig_key] ** 2) for k in pos], dtype=float)
                iv /= float(np.sum(iv))
                for loc, k in enumerate(pos):
                    w[k] = float(iv[loc]) / n_h
        return w, n_h
    w_u, nh_u = host_weights(idx_u)
    w_s, nh_s = host_weights(idx_s)
    cov_ss = cov[np.ix_(idx_s, idx_s)]
    cov_uu = cov[np.ix_(idx_u, idx_u)]
    cov_us = cov[np.ix_(idx_u, idx_s)]
    diff = float(w_u @ y[idx_u] - w_s @ y[idx_s])
    err = math.sqrt(float(w_u @ cov_uu @ w_u + w_s @ cov_ss @ w_s - 2.0 * (w_u @ cov_us @ w_s)))
    return diff, err, nh_u, nh_s

def main():
    li_rows, dhawan_raw, h0dn_files = parse_snapshot(HB01_SNAPSHOT)
    assert len(li_rows) == 35
    assert len(dhawan_raw) == 27
    assert len(h0dn_files["sn1a_calib.dat"]) == 55
    assert len(h0dn_files["rung3_salt3.dat"]) == 55
    assert len(h0dn_files["sn1a_cal_csp_burns.dat"]) == 55
    assert len(h0dn_files["sn1a_calib_bayessn.dat"]) == 50
    dhawan_map = {canonical_sn(lbl): lbl for lbl in dhawan_raw}
    assert len(dhawan_map) == 27
    li_sn_set = {r["SN"] for r in li_rows}
    extra_dhawan = sorted([dhawan_map[k] for k in dhawan_map if k not in li_sn_set])
    file_maps = {}
    for tag, fname in [
        ("PP", "sn1a_calib.dat"),
        ("SALT3", "rung3_salt3.dat"),
        ("CSP", "sn1a_cal_csp_burns.dat"),
        ("BayeSN", "sn1a_calib_bayessn.dat"),
    ]:
        mp = {r["SN"]: r for r in h0dn_files[fname]}
        assert len(mp) == len(h0dn_files[fname])
        file_maps[tag] = mp
    for r in li_rows:
        sn = r["SN"]
        r["selected"] = sn in dhawan_map
        r["dhawan_lbl"] = dhawan_map.get(sn, "-")
        for tag in ("PP", "SALT3", "CSP", "BayeSN"):
            rec = file_maps[tag].get(sn)
            if rec is not None:
                assert rec["host"] == r["host"], f"Host mismatch for {sn} in {tag}"
                r[f"{tag}_idx"] = rec["index"]
                r[f"{tag}_raw"] = rec["SN_raw"]
                r[f"{tag}_val"] = rec["value"]
                r[f"{tag}_sig"] = rec["sigma"]
            else:
                r[f"{tag}_idx"] = None
                r[f"{tag}_raw"] = "-"
                r[f"{tag}_val"] = None
                r[f"{tag}_sig"] = None
    n_sel = sum(1 for r in li_rows if r["selected"])
    n_uns = sum(1 for r in li_rows if not r["selected"])
    assert (n_sel, n_uns) == (25, 10)
    sn07af = [r for r in li_rows if r["SN"] == "2007af"][0]
    assert not sn07af["selected"] and sn07af["host"] == "N5584"
    same_row_all = sum(
        1 for r in li_rows
        if r["idx"] == r["PP_idx"] == r["SALT3_idx"] == r["CSP_idx"]
    )
    pp_map = file_maps["PP"]
    s3_map = file_maps["SALT3"]
    max_sig_diff_s3 = max(abs(pp_map[k]["sigma"] - s3_map[k]["sigma"]) for k in pp_map)
    assert max_sig_diff_s3 == 0.0
    shifted_rows = []
    for r in li_rows:
        rc = dict(r)
        rc["PP_val_shift"] = rc["PP_val"] + 19.29203
        shifted_rows.append(rc)
    diff_shift = gls_contrast(shifted_rows, "PP_val_shift", "sigma_m")["diff"]
    diff_orig = gls_contrast(li_rows, "PP_val", "sigma_m")["diff"]
    assert abs(diff_shift - diff_orig) < 1e-13
    print("=== HB01 DETERMINISTIC VERIFICATION LOG ===")
    print(f"Python: {sys.version.split()[0]} | NumPy: {np.__version__}")
    print(f"Li Table 3 SNe: {len(li_rows)} | Dhawan Fig 9 labels: {len(dhawan_raw)} | Extra in Dhawan Fig 9: {extra_dhawan}")
    print(f"Partition: Selected = {n_sel}, Unselected = {n_uns} | SN 2007af host = {sn07af['host']}, group = Unselected")
    print(f"Row-index coincidence across Li/PP/SALT3/CSP: {same_row_all}/35 (row-index pairing strictly forbidden)")
    host_groups = {}
    for r in li_rows:
        host_groups.setdefault(r["host"], []).append((r["SN"], "S" if r["selected"] else "U"))
    multi_hosts = {h: v for h, v in host_groups.items() if len(v) > 1}
    print(f"Multi-SN hosts retained ({len(multi_hosts)}): {multi_hosts}")
    print(f"Audit: max |sigma_SALT3 - sigma_PP| across all 55 H0DN rows = {max_sig_diff_s3:.6f}")
    salt3_imp_li = [r["SN"] for r in li_rows if round(r["PP_val"] - r["SALT3_val"], 6) in (0.0681, 0.0381)]
    bayesn_miss_li = [r["SN"] for r in li_rows if r["BayeSN_val"] is None]
    print(f"Audit: SALT3 constant-offset backfilled rows in Li35 ({len(salt3_imp_li)}): {salt3_imp_li}")
    print(f"Audit: BayeSN missing rows in Li35 ({len(bayesn_miss_li)}): {bayesn_miss_li}")
    bay_common = [r for r in li_rows if r["BayeSN_val"] is not None]
    bay_minus_pp = np.array([r["BayeSN_val"] - r["PP_val"] for r in bay_common])
    bay_minus_mu = np.array([r["BayeSN_val"] - r["mu_TRGB"] for r in bay_common])
    print(f"Audit: BayeSN (N={len(bay_common)}) mean(BayeSN - PP) = {np.mean(bay_minus_pp):+.6f} mag, mean(BayeSN - mu_TRGB) = {np.mean(bay_minus_mu):+.6f} mag")
    print("\n--- TABLE 1: STAR-BY-STAR MATCHING (35 CALIBRATORS, NAME-FIRST + HOST VERIFIED) ---")
    hdr = "Li# Host  SN          Grp mu_TRGB sig_mu m_Li    sig_m PP# m_PP   S3# m_SALT3 CSP# m_CSP     Bay# mu_BayeSN"
    print(hdr)
    for r in li_rows:
        grp = "S" if r["selected"] else "U"
        b_idx = f"{r['BayeSN_idx']:2d}" if r["BayeSN_idx"] is not None else " -"
        b_val = f"{r['BayeSN_val']:9.6f}" if r["BayeSN_val"] is not None else "        -"
        line_out = (
            f"{r['idx']:2d}  {r['host']:5s} {r['SN']:11s} {grp:3s} {r['mu_TRGB']:7.3f} {r['sigma_mu']:6.3f} "
            f"{r['m_Li']:7.4f} {r['sigma_m']:5.3f} {r['PP_idx']:2d}  {r['PP_val']:6.3f} "
            f"{r['SALT3_idx']:2d}  {r['SALT3_val']:7.4f} {r['CSP_idx']:2d}   {r['CSP_val']:9.6f} "
            f" {b_idx}  {b_val}"
        )
        print(line_out)
    print("\n--- TABLE 2: SIX PRIMARY FROZEN-PROTOCOL GLS CONTRASTS (THRESHOLD = +0.075 MAG) ---")
    primary_results = []
    rows_no07af = [r for r in li_rows if r["SN"] != "2007af"]
    for method_lbl, vkey in [("PP", "PP_val"), ("SALT3", "SALT3_val"), ("CSP", "CSP_val")]:
        for sample_lbl, subset in [("All_35 (10v25)", li_rows), ("No_2007af (9v25)", rows_no07af)]:
            res = gls_contrast(subset, vkey, "sigma_m")
            passed = res["diff"] >= THRESHOLD_MAG
            primary_results.append((method_lbl, sample_lbl, res, passed))
            msg = (
                f"{method_lbl:5s} | {sample_lbl:16s} | M_U={res['mean_u']:+.6f}+/-{res['err_u']:.6f} | "
                f"M_S={res['mean_s']:+.6f}+/-{res['err_s']:.6f} | cross={res['cross_cov']:.8f} | "
                f"dM={res['diff']:+.6f}+/-{res['err']:.6f} (dH0={res['pct_h0']:+.2f}%) | "
                f"joint={res['diff_joint']:+.6f}+/-{res['err_joint']:.6f} | PASS={passed}"
            )
            print(msg)
    all_pass = all(p[3] for p in primary_results)
    weakest = min(primary_results, key=lambda x: x[2]["diff"])
    print(f"PRIMARY VERDICT: {'SUPPORTED' if all_pass else 'REFUTED'} ({sum(1 for p in primary_results if p[3])}/6 >= +0.075 mag)")
    print(f"WEAKEST PRIMARY CONTRAST: {weakest[0]} | {weakest[1]} | dM={weakest[2]['diff']:+.6f}+/-{weakest[2]['err']:.6f} mag (margin={weakest[2]['diff']-THRESHOLD_MAG:+.6f} mag)")
    print("\n--- TABLE 3: SECONDARY, TRANSFERABILITY, WEIGHTING & BACKFILL CONTROLS ---")
    controls = [
        ("Li_raw_m_Li (Li_err)", li_rows, rows_no07af, "m_Li", "sigma_m"),
        ("PP (own_err+host_cov)", li_rows, rows_no07af, "PP_val", "PP_sig"),
        ("SALT3 (own_err+host_cov)", li_rows, rows_no07af, "SALT3_val", "SALT3_sig"),
        ("CSP (own_err+host_cov)", li_rows, rows_no07af, "CSP_val", "CSP_sig"),
        ("BayeSN_30 (Li_err+host_cov)", bay_common, [r for r in bay_common if r["SN"] != "2007af"], "BayeSN_val", "sigma_m"),
        ("BayeSN_30 (own_err+host_cov)", bay_common, [r for r in bay_common if r["SN"] != "2007af"], "BayeSN_val", "BayeSN_sig"),
        ("PP_on_BayeSN_30 (Li_err)", bay_common, [r for r in bay_common if r["SN"] != "2007af"], "PP_val", "sigma_m"),
        ("SALT3_on_BayeSN_30 (Li_err)", bay_common, [r for r in bay_common if r["SN"] != "2007af"], "SALT3_val", "sigma_m"),
        ("CSP_on_BayeSN_30 (Li_err)", bay_common, [r for r in bay_common if r["SN"] != "2007af"], "CSP_val", "sigma_m"),
    ]
    for clbl, s_full, s_no, vk, sk in controls:
        rf = gls_contrast(s_full, vk, sk)
        rn = gls_contrast(s_no, vk, sk)
        cmsg = (
            f"{clbl:28s} | Full ({rf['n_u']:2d}v{rf['n_s']:2d}): {rf['diff']:+.6f}+/-{rf['err']:.6f} ({rf['pct_h0']:+.2f}%) | "
            f"No_2007af ({rn['n_u']:2d}v{rn['n_s']:2d}): {rn['diff']:+.6f}+/-{rn['err']:.6f} ({rn['pct_h0']:+.2f}%)"
        )
        print(cmsg)
    for mode_lbl, mode_key in [("EqSib", "equal_siblings"), ("InvVarSib", "invvar_siblings")]:
        for tag, vk in [("Li_m", "m_Li"), ("PP", "PP_val"), ("SALT3", "SALT3_val"), ("CSP", "CSP_val"), ("BayeSN", "BayeSN_val")]:
            df1, ef1, hu1, hs1 = equal_host_contrast(li_rows, vk, "sigma_m", mode_key)
            dn1, en1, hu2, hs2 = equal_host_contrast(rows_no07af, vk, "sigma_m", mode_key)
            emsg = (
                f"EqualHost_{mode_lbl}_{tag:6s} | Full ({hu1:2d}v{hs1:2d} hosts): {df1:+.6f}+/-{ef1:.6f} | "
                f"No_2007af ({hu2:2d}v{hs2:2d} hosts): {dn1:+.6f}+/-{en1:.6f}"
            )
            print(emsg)
    no_s3_imp = [r for r in li_rows if r["SN"] not in set(salt3_imp_li)]
    no_union6 = [r for r in li_rows if r["SN"] not in (set(salt3_imp_li) | set(bayesn_miss_li))]
    no_csp6d = [r for r in li_rows if r["SN"] not in {"ASASSN-14lp", "2021rhu"}]
    r22_only = [r for r in li_rows if r["PP_idx"] <= 42]
    for blbl, bsub in [
        ("Drop5_SALT3_backfill", no_s3_imp),
        ("Drop6_Union_backfill", no_union6),
        ("Drop2_CSP_6dec", no_csp6d),
        ("R22_42cal_overlap22", r22_only),
    ]:
        for tag, vk in [("PP", "PP_val"), ("SALT3", "SALT3_val"), ("CSP", "CSP_val")]:
            rf = gls_contrast(bsub, vk, "sigma_m")
            rn = gls_contrast([r for r in bsub if r["SN"] != "2007af"], vk, "sigma_m")
            bmsg = (
                f"{blbl:20s} {tag:5s} | Full ({rf['n_u']:2d}v{rf['n_s']:2d}): {rf['diff']:+.6f}+/-{rf['err']:.6f} | "
                f"No_2007af ({rn['n_u']:2d}v{rn['n_s']:2d}): {rn['diff']:+.6f}+/-{rn['err']:.6f}"
            )
            print(bmsg)
    print("\n--- TABLE 4: LEAVE-ONE-OUT SINGLE-SN CONTRIBUTIONS & TWO-SN COUNTEREXAMPLE ---")
    for tag, vk in [("PP", "PP_val"), ("SALT3", "SALT3_val"), ("CSP", "CSP_val")]:
        base = gls_contrast(li_rows, vk, "sigma_m")["diff"]
        contribs = []
        for r in li_rows:
            sub = [x for x in li_rows if x["SN"] != r["SN"]]
            dm_sub = gls_contrast(sub, vk, "sigma_m")["diff"]
            contribs.append((base - dm_sub, dm_sub, r["SN"], r["host"], "S" if r["selected"] else "U"))
        contribs.sort(key=lambda t: t[0], reverse=True)
        top_pos = contribs[:3]
        top_neg = sorted(contribs, key=lambda t: t[0])[:2]
        max_abs = max(contribs, key=lambda t: abs(t[0]))
        no_07af_18gv = gls_contrast([x for x in li_rows if x["SN"] not in ("2007af", "2018gv")], vk, "sigma_m")
        lmsg = (
            f"{tag:5s} (base={base:+.6f}) | Max|LOO|={max_abs[2]}({max_abs[4]},{max_abs[0]:+.6f}) | "
            + "Top gap-drivers: "
            + ", ".join(f"{sn}({g},{c:+.6f}->rem {dm:+.6f})" for c, dm, sn, _, g in top_pos)
            + " | Top suppressors: "
            + ", ".join(f"{sn}({g},{c:+.6f}->rem {dm:+.6f})" for c, dm, sn, _, g in top_neg)
        )
        print(lmsg)
        print(f"      Counterexample Drop(2007af + 2018gv) [8v25]: dM={no_07af_18gv['diff']:+.6f}+/-{no_07af_18gv['err']:.6f}")
    print("ALL SELF-CHECKS PASSED.")

if __name__ == "__main__":
    main()
