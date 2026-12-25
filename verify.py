#!/usr/bin/env python3
"""Independent pure-stdlib verifier for PC-3817 (decelerating-wall Higgsless hydro & GW audit)."""
import copy
import gzip
import hashlib
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")


def is_finite_tree(x):
    if isinstance(x, bool) or isinstance(x, int) or isinstance(x, str) or x is None:
        return True
    if isinstance(x, float):
        return math.isfinite(x)
    if isinstance(x, list):
        return all(is_finite_tree(v) for v in x)
    if isinstance(x, dict):
        return all(is_finite_tree(v) for v in x.values())
    return False


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def kappa_espinosa_deflag(alpha, vw):
    cs = 1.0 / math.sqrt(3.0)
    kA = (vw ** 1.2) * 6.9 * alpha / (1.36 - 0.037 * math.sqrt(alpha) + alpha)
    kB = alpha ** 0.4 / (0.017 + (0.997 + alpha) ** 0.4)
    return (cs ** 2.2 * kA * kB) / ((cs ** 2.2 - vw ** 2.2) * kB + vw * cs ** 1.2 * kA)


def validate_shard(r, expected_cfg=None, span=None, fixed=False):
    """Raise AssertionError on any physics, conservation, spectral, clock, or schema violation."""
    assert is_finite_tree(r), "non-finite value (NaN/Inf)"
    assert r["problem"] == "PC-3817", "wrong problem id"
    assert r["N"] == 192 and r["final"] is True, "incomplete or wrong grid"
    if fixed:
        assert r.get("fix_nyq") is True and r.get("fix_adv") is True and r.get("fix_mode") == "all", (
            "fixed shard missing fix_nyq/fix_adv/fix_mode=all"
        )
    assert abs(r["cs2"] - 1.0 / 3.0) < 1e-6, "cs2 != 1/3"
    assert r["growth"] == 0.0 and r["HR"] == 0.0, "unexpected growth or HR"
    assert r["Nbubbles"] == len(r["bubbles"]) == 83, "bubble count mismatch"
    assert abs(r["Rstar"] - r["N"] / (r["Nbubbles"] ** (1.0 / 3.0))) < 1e-3, "Rstar mismatch"
    beta_exp = r["vw"] * ((8.0 * math.pi * 96.0) ** (1.0 / 3.0)) / r["N"]
    assert abs(r["beta"] - beta_exp) / beta_exp < 1e-4, "beta mismatch"
    if expected_cfg is not None:
        assert (r["alpha"], r["vw"], r["slow"]) == expected_cfg, "grid parameter mismatch"

    # Exact completion-time consistency with advance(t) formula (C^1 hold if fixed, clamp if archived)
    if span is not None:
        Dmax = r["vw"] * span
        sl = r["slow"]
        if fixed:
            tc_pred = span if sl == 0.0 else span * (1.0 - 0.5 * sl) / (1.0 - sl)
        else:
            adv_span = r["vw"] * span * (1.0 - 0.5 * sl)
            if adv_span < Dmax:
                tc_pred = Dmax / (r["vw"] * (1.0 - 0.5 * sl))
            else:
                tc_pred = span if sl == 0.0 else span * (1.0 - math.sqrt(1.0 - 2.0 * sl)) / sl
        assert abs(r["t_complete"] - tc_pred) <= 2e-3, (
            f"t_complete mismatch: {r['t_complete']:.4f} vs {tc_pred:.4f}"
        )
        assert abs((r["t_end"] - r["t_complete"]) - 5.0 * r["Rstar"]) <= 1e-2, "t_end - t_complete != 5 R*"

    ts = r["timeseries"]
    assert len(ts) >= 200, "timeseries too short"
    E0 = ts[0][3]
    assert abs(E0 - (1.0 + r["alpha"])) / (1.0 + r["alpha"]) < 1e-9, "initial energy mismatch"
    dE_rel = max(abs(row[3] - E0) for row in ts) / abs(E0)
    assert dE_rel <= 5.0e-12, f"energy drift too large: {dE_rel:.3e}"
    Px_max = max(abs(row[4]) for row in ts)
    assert Px_max <= 1.0e-15, f"momentum drift too large: {Px_max:.3e}"

    # Monotonic non-increasing false-vacuum fraction ending at 0
    for j, row in enumerate(ts):
        assert 0.0 <= row[1] <= 1.0, "fv out of [0,1]"
        assert row[2] >= 0.0 and row[11] >= 0.0, "negative K or <ST2>"
        assert 0.0 <= row[5] <= 1.0 and 0.0 <= row[6] <= 1.0 and 0.0 <= row[7] <= 1.0, "fT out of [0,1]"
        if j > 0:
            assert row[0] >= ts[j - 1][0], "non-monotone time"
            assert row[1] <= ts[j - 1][1] + 1e-12, f"fv increased at row {j}"
        if row[1] == 0.0:
            assert row[10] == 0.0, "nonzero rate_sym after fv==0"
    assert ts[-1][1] == 0.0, "phase transition incomplete"

    # Deduplicated timeseries check for ST2 dissipative budget
    ts_d = []
    for row in ts:
        if not ts_d or row[0] != ts_d[-1][0]:
            ts_d.append(row)
    if fixed:
        assert len(ts_d) == len(ts), "fixed shard contains duplicate timestamp"
    Ir = 0.0
    for j in range(len(ts_d) - 1):
        dt = ts_d[j + 1][0] - ts_d[j][0]
        r0 = ts_d[j][8] + ts_d[j][9] + ts_d[j][10]
        r1 = ts_d[j + 1][8] + ts_d[j + 1][9] + ts_d[j + 1][10]
        Ir += 0.5 * (r0 + r1) * dt
    dST2 = 0.5 * (ts_d[-1][11] - ts_d[0][11])
    assert Ir > 0.0 and dST2 <= Ir * 1.01, f"non-dissipative ST2 budget: dST2={dST2:.3e} > Ir={Ir:.3e}"

    # Snapshot L/T reconstruction and Parseval bound vs K = <|q|^2>
    ts_by_t = {round(row[0], 4): row for row in ts_d}
    max_ft_err = 0.0
    max_parseval_gap = 0.0
    for sn in r["snapshots"]:
        sLv, sTv = sum(sn["PL_v"]), sum(sn["PT_v"])
        sLq, sTq = sum(sn["PL_q"]), sum(sn["PT_q"])
        assert min(sn["PL_v"]) >= 0.0 and min(sn["PT_v"]) >= 0.0, "negative v spectrum"
        assert min(sn["PL_q"]) >= 0.0 and min(sn["PT_q"]) >= 0.0, "negative q spectrum"
        ftv = sTv / (sLv + sTv) if (sLv + sTv) > 0 else 0.0
        ftq = sTq / (sLq + sTq) if (sLq + sTq) > 0 else 0.0
        ev, eq = abs(ftv - sn["fT_v"]), abs(ftq - sn["fT_q"])
        assert ev <= 1e-7 and eq <= 1e-7, f"fT spectral mismatch: {ev:.2e}, {eq:.2e}"
        max_ft_err = max(max_ft_err, ev, eq)
        tk = round(sn["t"], 4)
        if tk in ts_by_t:
            K = ts_by_t[tk][2]
            assert sLq + sTq <= K * (1.0 + 1e-6), f"Parseval violated: {sLq+sTq:.6e} > {K:.6e}"
            gap = (K - (sLq + sTq)) / K if K > 0 else 0.0
            assert gap <= 5e-4, f"Parseval k=0 gap too large: {gap:.3e}"
            max_parseval_gap = max(max_parseval_gap, gap)

    # GW spectral invariants: non-negativity, out-of-band zero, exact Cauchy-Schwarz triangle inequality
    gw = r["gw"]
    kb = r["k_bins"]
    assert len(kb) == len(gw["LL"]) == len(gw["TT"]) == len(gw["MIX_LT"]) == len(gw["FULL"])
    for b, k in enumerate(kb):
        ll, tt, mx, fu = gw["LL"][b], gw["TT"][b], gw["MIX_LT"][b], gw["FULL"][b]
        assert min(ll, tt, mx, fu) >= 0.0, f"negative GW bin {b}"
        if k == 0.0 or k > math.pi:
            assert ll == 0.0 and tt == 0.0 and mx == 0.0 and fu == 0.0, f"out-of-band GW bin {b}"
            continue
        sL, sT, sM = math.sqrt(ll), math.sqrt(tt), math.sqrt(mx)
        hi = (sL + sT + sM) ** 2
        lo = max(0.0, sL - sT - sM, sT - sL - sM, sM - sL - sT) ** 2
        assert fu <= hi * (1.0 + 1e-6) + 1e-30 and fu >= lo * (1.0 - 1e-6) - 1e-30, (
            f"GW Cauchy-Schwarz violated at bin {b}"
        )

    # gw_history endpoint consistency (strictly monotonic timestamps, last snapshot close to final FULL)
    hist = r["gw_history"]
    assert len(hist) >= 20, "gw_history too short"
    for j in range(1, len(hist)):
        assert hist[j]["t"] >= hist[j - 1]["t"], "non-monotone gw_history time"
    sF = sum(gw["FULL"])
    assert abs(sum(hist[-1]["FULL"]) - sF) / sF <= 1e-4, "gw_history[-1] != gw.FULL"

    return {
        "dE_rel": dE_rel,
        "Px_max": Px_max,
        "max_ft_err": max_ft_err,
        "max_parseval_gap": max_parseval_gap,
        "diss_over_Ir": (dST2 - Ir) / Ir,
        "sum_FULL": sF,
        "n_snaps": len(r["snapshots"]),
        "n_gw_bins": len(kb),
    }


def validate_aux(aux):
    u = aux["unit_tests"]
    assert u["prims_max_rel_err"] < 1e-11, "prims error too large"
    assert u["hermitian_viol_fixed"] == 0.0 and u["hermitian_viol_orig"] > 10.0, "Nyquist unit test mismatch"
    assert u["ortho_LT_fixed"] < 1e-15 and u["ortho_LT_orig"] > 1e-3, "LT ortho mismatch"
    assert u["parseval_rel_err_fixed"] < 1e-14, "Parseval unit test error"
    assert u["grad_fracT_fixed"] < 1e-25, "gradient fracT error"
    assert u["tt_projector_rel_err"] < 1e-13 and u["tt_kk_residual"] < 1e-25, "TT projector error"
    assert abs(u["adv_jump_ratio_orig"] - 0.725 / 0.45) < 1e-4, "orig advance jump ratio mismatch"
    assert abs(u["adv_jump_ratio_fixed"] - 1.0) < 1e-6, "fixed advance jump ratio mismatch"

    h1d = {row["name"]: row for row in aux["hydro_1d"]}
    assert len(h1d) == 21, "expected 21 1D runs"
    # Constant-vw 1D agreement with Espinosa et al. (2010) within 3.5%
    for name, vw in [("const_0.32_Nr1600_dr025", 0.32), ("const_0.48_Nr1600", 0.48),
                     ("const_0.232_Nr1600", 0.232), ("const_0.348_Nr1600", 0.348)]:
        ke = kappa_espinosa_deflag(0.08, vw)
        err = abs(h1d[name]["kappa_end"] - ke) / ke
        assert err < 0.035, f"1D Espinosa mismatch at {name}: {err:.3f}"
    # Grid convergence Nr=800 -> 1600
    assert abs(h1d["const_0.32_Nr1600_dr025"]["kappa_end"] - h1d["const_0.32_Nr800_dr05"]["kappa_end"]) / h1d["const_0.32_Nr1600_dr025"]["kappa_end"] < 0.005
    # Verify C^1 hold removes spurious late rebound in kappa_end vs orig clamp
    assert h1d["slow055_0.32_orig_Nr1600"]["kappa_end"] > h1d["slow055_0.32_c1_Nr1600"]["kappa_end"] * 1.4
    assert h1d["slow055_0.48_orig_Nr1600"]["kappa_end"] > h1d["slow055_0.48_c1_Nr1600"]["kappa_end"] * 1.3
    assert h1d["slow055_0.32_c1_Nr1600"]["kappa_end"] < h1d["const_0.1986_Nr1600"]["kappa_end"] * 0.8

    n64 = {row["tag"]: row for row in aux["n64_runs"]}
    assert len(n64) == 26, "expected 26 N=64 runs"
    for row in aux["n64_runs"]:
        assert is_finite_tree(row) and row["final"] is True and row["dE_rel_max"] < 1e-11
    # Differential Nyquist bound < 0.1% on FULL/Kavg/TT
    assert abs(n64["d_32_s55_nyquist"]["gw_FULL_sum"] / n64["d_32_s55_orig"]["gw_FULL_sum"] - 1.0) < 1e-3
    assert abs(n64["d_32_s0_all"]["gw_TT_sum"] / n64["test_orig_64_s0"]["gw_TT_sum"] - 1.0) < 1e-3
    # Differential C^1 hold shifts FULL down > 40% at vw=0.32, slow=0.55
    assert n64["d_32_s55_all"]["gw_FULL_sum"] < n64["d_32_s55_orig"]["gw_FULL_sum"] * 0.6
    assert n64["d_32_s55_all"]["fTv_avg_post"] > n64["d_32_s55_orig"]["fTv_avg_post"] * 2.0
    # Patched deceleration trends (slow=0 -> 0.55) vs bug-affected orig
    assert n64["d_32_s55_all"]["gw_FULL_sum"] / n64["d_32_s0_all"]["gw_FULL_sum"] < 0.18
    assert n64["d_32_s55_all"]["fTv_avg_post"] / n64["d_32_s0_all"]["fTv_avg_post"] > 3.5
    # dt/gw_every convergence < 0.1%
    assert abs(n64["conv_32_dt0125"]["gw_FULL_sum"] / n64["d_32_s0_all"]["gw_FULL_sum"] - 1.0) < 1e-3

    def shape_l2_tgt(tgt, ctrl):
        ft, fc = tgt["FULL_bins_0_15"], ctrl["FULL_bins_0_15"]
        pt = [x / sum(ft) for x in ft]
        pc = [x / sum(fc) for x in fc]
        return math.sqrt(sum((a - b) ** 2 for a, b in zip(pc, pt)) / sum(a * a for a in pt))

    # Path-averaged speed fails total power, while fitted constant vw matches total power
    # but leaves significant fT,v mismatch (and spectral-shape mismatch at vw=0.48)
    t32, t48 = n64["d_32_s55_all"], n64["d_48_s55_all"]
    assert n64["c_0199"]["gw_FULL_sum"] > t32["gw_FULL_sum"] * 1.5
    assert n64["c_0170"]["gw_FULL_sum"] < t32["gw_FULL_sum"] * 0.85
    assert abs(n64["c_01773"]["gw_FULL_sum"] / t32["gw_FULL_sum"] - 1.0) < 0.005
    assert n64["c_01773"]["fTv_avg_post"] < t32["fTv_avg_post"] * 0.75
    assert n64["c_0298"]["gw_FULL_sum"] > t48["gw_FULL_sum"] * 1.2
    assert n64["c_0232"]["gw_FULL_sum"] < t48["gw_FULL_sum"] * 0.65
    assert abs(n64["c_02724"]["gw_FULL_sum"] / t48["gw_FULL_sum"] - 1.0) < 0.005
    assert shape_l2_tgt(t48, n64["c_02724"]) > 0.12
    assert n64["c_02724"]["fTv_avg_post"] < t48["fTv_avg_post"] * 0.78

    # Resolution-scan patched 3D runs (N=32, 48, 80 [dt=0.25,0.5], 128)
    rs = {row["tag"]: row for row in aux["resolution_scan"]}
    assert len(rs) == 18, "expected 18 resolution_scan runs"
    for row in aux["resolution_scan"]:
        assert is_finite_tree(row) and row["final"] is True and row["fv_end"] == 0.0
        assert row["dE_rel_max"] < 1e-11 and row["Px_abs_max"] < 1e-15
        assert row["fix_mode"] == "all" and row["Nbubbles"] == 83

    kftq32_ladder = [
        (rs["n32_32_s55_all"]["K_times_fTq_avg_post"] / rs["n32_32_s0_all"]["K_times_fTq_avg_post"] - 1.0) * 100.0,
        (rs["n48_32_s55_all"]["K_times_fTq_avg_post"] / rs["n48_32_s0_all"]["K_times_fTq_avg_post"] - 1.0) * 100.0,
        (n64["d_32_s55_all"]["K_times_fTq_avg_post"] / n64["d_32_s0_all"]["K_times_fTq_avg_post"] - 1.0) * 100.0,
        (rs["n80_32_s55_dt025"]["K_times_fTq_avg_post"] / rs["n80_32_s0_dt025"]["K_times_fTq_avg_post"] - 1.0) * 100.0,
        (rs["n128_32_s55_all"]["K_times_fTq_avg_post"] / rs["n128_32_s0_all"]["K_times_fTq_avg_post"] - 1.0) * 100.0,
    ]
    kftq32_n80_dt05 = (
        rs["n80_32_s55_dt05"]["K_times_fTq_avg_post"] / rs["n80_32_s0_dt05"]["K_times_fTq_avg_post"] - 1.0
    ) * 100.0
    for j in range(len(kftq32_ladder) - 1):
        assert kftq32_ladder[j] > kftq32_ladder[j + 1], f"non-monotone KfTq ladder: {kftq32_ladder}"
    assert kftq32_ladder[2] > 0.0 and kftq32_ladder[3] < 0.0 and kftq32_n80_dt05 < 0.0

    return {
        "dF_32_fit": n64["c_01773"]["gw_FULL_sum"] / t32["gw_FULL_sum"] - 1.0,
        "dfTv_32_fit": n64["c_01773"]["fTv_avg_post"] / t32["fTv_avg_post"] - 1.0,
        "dF_48_fit": n64["c_02724"]["gw_FULL_sum"] / t48["gw_FULL_sum"] - 1.0,
        "shL2_48_fit": shape_l2_tgt(t48, n64["c_02724"]),
        "dfTv_48_fit": n64["c_02724"]["fTv_avg_post"] / t48["fTv_avg_post"] - 1.0,
        "kftq32_ladder_32_to_128": kftq32_ladder,
        "kftq32_n80_dt05": kftq32_n80_dt05,
    }


def run_tamper_tests(sample_shard, span):
    tests = []

    def expect_fail(name, mutator):
        m = copy.deepcopy(sample_shard)
        mutator(m)
        try:
            validate_shard(m, span=span)
        except AssertionError:
            tests.append((name, "REJECTED"))
            return
        raise RuntimeError(f"Tamper test {name} unexpectedly PASSED!")

    # Real-observable perturbations (not schema breaks)
    expect_fail("T1_energy_drift", lambda d: d["timeseries"][50].__setitem__(3, d["timeseries"][50][3] * (1.0 + 1e-10)))
    expect_fail("T2_gw_cauchy_schwarz", lambda d: d["gw"]["FULL"].__setitem__(2, d["gw"]["FULL"][2] * 3.0))
    expect_fail("T3_snapshot_fTv_mismatch", lambda d: d["snapshots"][5].__setitem__("fT_v", d["snapshots"][5]["fT_v"] + 1e-4))
    expect_fail("T4_parseval_exceed_K", lambda d: d["snapshots"][10]["PL_q"].__setitem__(1, d["snapshots"][10]["PL_q"][1] + 0.05))
    expect_fail("T5_fv_non_monotone", lambda d: d["timeseries"][20].__setitem__(1, min(1.0, d["timeseries"][19][1] + 0.02)))
    expect_fail("T6_momentum_drift", lambda d: d["timeseries"][40].__setitem__(4, 5.0e-15))
    expect_fail("T7_t_complete_clock_mismatch", lambda d: d.__setitem__("t_complete", d["t_complete"] + 0.5))
    return tests


def main():
    dman_path = os.path.join(DATA, "manifest.json")
    dman = json.load(open(dman_path))
    assert dman["problem"] == "PC-3817" and len(dman["files"]) == 13, "unexpected data manifest"
    for entry in dman["files"]:
        p = os.path.join(DATA, entry["file"])
        comp = open(p, "rb").read()
        raw = gzip.decompress(comp)
        assert len(comp) == entry["bytes_compressed"]
        assert len(raw) == entry["bytes_decompressed"]
        assert sha256_bytes(comp) == entry["sha256_compressed"], f"sha256 mismatch: {entry['file']}"
        assert sha256_bytes(raw) == entry["sha256_decompressed"], f"decompressed sha256 mismatch: {entry['file']}"

    expected = [
        (0.08, 0.32, 0.0), (0.08, 0.32, 0.15), (0.08, 0.32, 0.35), (0.08, 0.32, 0.55),
        (0.08, 0.48, 0.0), (0.08, 0.48, 0.15), (0.08, 0.48, 0.35), (0.08, 0.48, 0.55),
    ]
    shards = [json.loads(gzip.decompress(open(os.path.join(DATA, f"results_{i}.json.gz"), "rb").read())) for i in range(8)]
    r3_fix = json.loads(gzip.decompress(open(os.path.join(DATA, "results_3_fixed.json.gz"), "rb").read()))
    r7_fix = json.loads(gzip.decompress(open(os.path.join(DATA, "results_7_fixed.json.gz"), "rb").read()))
    spans = {0.32: shards[0]["t_complete"], 0.48: shards[4]["t_complete"]}

    # Verify identical 83-bubble spatial geometry and matched vw*bt nucleation distance
    b0, b4 = shards[0]["bubbles"], shards[4]["bubbles"]
    for i in range(4):
        assert shards[i]["bubbles"] == b0, f"shard {i} bubble mismatch"
        assert shards[i + 4]["bubbles"] == b4, f"shard {i+4} bubble mismatch"
    assert r3_fix["bubbles"] == b0 and r7_fix["bubbles"] == b4, "fixed shard bubble mismatch"
    max_vwbt_diff = max(abs(0.32 * b0[n][3] - 0.48 * b4[n][3]) for n in range(len(b0)))
    assert max_vwbt_diff < 1e-4, f"vw*bt mismatch: {max_vwbt_diff}"

    max_dE = max_Px = max_ft = max_pg = 0.0
    tot_snaps = tot_bins = 0
    for i, s in enumerate(shards):
        m = validate_shard(s, expected_cfg=expected[i], span=spans[s["vw"]], fixed=False)
        max_dE = max(max_dE, m["dE_rel"])
        max_Px = max(max_Px, m["Px_max"])
        max_ft = max(max_ft, m["max_ft_err"])
        max_pg = max(max_pg, m["max_parseval_gap"])
        tot_snaps += m["n_snaps"]
        tot_bins += m["n_gw_bins"]

    m3f = validate_shard(r3_fix, expected_cfg=(0.08, 0.32, 0.55), span=spans[0.32], fixed=True)
    m7f = validate_shard(r7_fix, expected_cfg=(0.08, 0.48, 0.55), span=spans[0.48], fixed=True)
    max_dE = max(max_dE, m3f["dE_rel"], m7f["dE_rel"])
    max_Px = max(max_Px, m3f["Px_max"], m7f["Px_max"])
    max_ft = max(max_ft, m3f["max_ft_err"], m7f["max_ft_err"])
    max_pg = max(max_pg, m3f["max_parseval_gap"], m7f["max_parseval_gap"])
    tot_snaps_fixed = m3f["n_snaps"] + m7f["n_snaps"]
    tot_bins_fixed = m3f["n_gw_bins"] + m7f["n_gw_bins"]

    # Verify smoking-gun dK/dt sign flip across t=span in results_3 (vw=0.32, slow=0.55)
    # and sharp reduction/reversal in patched results_3_fixed / results_7_fixed
    def dK_around_span(s, sp):
        ts_d = []
        for row in s["timeseries"]:
            if not ts_d or row[0] != ts_d[-1][0]:
                ts_d.append(row)
        near = [row for row in ts_d if sp - 30 <= row[0] <= sp + 30]
        pre = [(near[j+1][2]-near[j][2])/(near[j+1][0]-near[j][0]) for j in range(len(near)-1) if 0.5*(near[j][0]+near[j+1][0]) < sp]
        pst = [(near[j+1][2]-near[j][2])/(near[j+1][0]-near[j][0]) for j in range(len(near)-1) if 0.5*(near[j][0]+near[j+1][0]) > sp]
        return sum(pre) / len(pre), sum(pst) / len(pst)

    dk3_pre, dk3_pst = dK_around_span(shards[3], spans[0.32])
    assert dk3_pre < 0.0 and dk3_pst > 0.0, "expected dK/dt sign flip at t=span in shard 3"
    _, dk3f_pst = dK_around_span(r3_fix, spans[0.32])
    _, dk7_pst = dK_around_span(shards[7], spans[0.48])
    _, dk7f_pst = dK_around_span(r7_fix, spans[0.48])
    assert dk3f_pst < dk3_pst * 0.6, "expected patched shard 3 post-span dK/dt drop"
    assert dk7_pst > 0.0 and dk7f_pst < 0.0, "expected patched shard 7 post-span dK/dt < 0"

    aux = json.loads(gzip.decompress(open(os.path.join(DATA, "audit_aux.json.gz"), "rb").read()))
    aux_m = validate_aux(aux)

    # Post-completion trapezoidal time averages for N=192 deceleration trends & U_f^4 ratios
    def shard_post_stats(s):
        ts_d = []
        for row in s["timeseries"]:
            if not ts_d or row[0] != ts_d[-1][0]:
                ts_d.append(row)
        post = [row for row in ts_d if row[0] >= s["t_complete"]]
        dt_tot = post[-1][0] - post[0][0]
        k_avg = sum(0.5 * (post[j][2] + post[j + 1][2]) * (post[j + 1][0] - post[j][0]) for j in range(len(post) - 1)) / dt_tot
        ftv_avg = sum(0.5 * (post[j][5] + post[j + 1][5]) * (post[j + 1][0] - post[j][0]) for j in range(len(post) - 1)) / dt_tot
        kftq_avg = sum(
            0.5 * (post[j][2] * post[j][6] + post[j + 1][2] * post[j + 1][6]) * (post[j + 1][0] - post[j][0])
            for j in range(len(post) - 1)
        ) / dt_tot
        uf = math.sqrt(k_avg / (4.0 / 3.0 + s["alpha"]))
        return {"K": k_avg, "fTv": ftv_avg, "KfTq": kftq_avg, "Uf": uf, "FULL": sum(s["gw"]["FULL"]), "TT": sum(s["gw"]["TT"])}

    p0, p4 = shard_post_stats(shards[0]), shard_post_stats(shards[4])
    p3f, p7f = shard_post_stats(r3_fix), shard_post_stats(r7_fix)
    dF_32_192 = (p3f["FULL"] / p0["FULL"] - 1.0) * 100.0
    dfTv_32_192 = (p3f["fTv"] / p0["fTv"] - 1.0) * 100.0
    dKfTq_32_192 = (p3f["KfTq"] / p0["KfTq"] - 1.0) * 100.0
    dF_48_192 = (p7f["FULL"] / p4["FULL"] - 1.0) * 100.0
    dfTv_48_192 = (p7f["fTv"] / p4["fTv"] - 1.0) * 100.0
    dKfTq_48_192 = (p7f["KfTq"] / p4["KfTq"] - 1.0) * 100.0
    # Confirm N=192 <K f_T,q> at vw=0.32 is firmly negative (sign-reversal claim withdrawn)
    assert aux_m["kftq32_ladder_32_to_128"][-1] > dKfTq_32_192 and dKfTq_32_192 < -5.0
    assert -84.0 < dF_32_192 < -83.0 and -60.0 < dF_48_192 < -59.0
    assert -25.0 < dKfTq_48_192 < -22.0

    # All-shard U_f^4 predicted/actual ratios relative to results_0
    uf0, f0 = p0["Uf"], p0["FULL"]
    stats_all = [shard_post_stats(s) for s in shards]
    uf4_pa = [((stats_all[i]["Uf"] / uf0) ** 4) / (stats_all[i]["FULL"] / f0) for i in range(1, 8)]
    assert 0.85 < min(uf4_pa) and max(uf4_pa) > 1.50, f"unexpected uf4 spread: {uf4_pa}"
    uf4_r3f_r0 = ((p3f["Uf"] / uf0) ** 4) / (p3f["FULL"] / f0)
    uf4_r7f_r4 = ((p7f["Uf"] / p4["Uf"]) ** 4) / (p7f["FULL"] / p4["FULL"])
    uf4_r7f_r0 = ((p7f["Uf"] / uf0) ** 4) / (p7f["FULL"] / f0)

    tampers = run_tamper_tests(shards[3], spans[0.32])
    assert len(tampers) == 7

    ladder_str = ",".join(f"{x:+.2f}%" for x in aux_m["kftq32_ladder_32_to_128"] + [dKfTq_32_192])
    print("PC-3817 VERIFICATION PASS")
    print("data_manifest_files=13 sha256_ok=13/13")
    print(f"shards_archived=8/8 shards_fixed_n192=2/2 bubbles_shared=83 max_vwbt_diff={max_vwbt_diff:.6f}")
    print(f"max_dE_rel={max_dE:.3e} max_Px_abs={max_Px:.3e}")
    print(f"snapshots_archived={tot_snaps} snapshots_fixed={tot_snaps_fixed} max_fT_err={max_ft:.3e} max_parseval_gap={max_pg:.3e}")
    print(f"gw_bins_archived={tot_bins} gw_bins_fixed={tot_bins_fixed} cauchy_schwarz_ok=true")
    print(f"shard3_span_dKdt_pre={dk3_pre:+.3e} shard3_span_dKdt_post={dk3_pst:+.3e} fixed_post={dk3f_pst:+.3e}")
    print(f"n192_patched_32_s0_to_s55 dFULL={dF_32_192:+.2f}% dfTv={dfTv_32_192:+.2f}% dKfTq={dKfTq_32_192:+.2f}% uf4_p_over_a={uf4_r3f_r0:.3f}")
    print(f"n192_patched_48_s0_to_s55 dFULL={dF_48_192:+.2f}% dfTv={dfTv_48_192:+.2f}% dKfTq={dKfTq_48_192:+.2f}% uf4_p_over_a_vs_r4={uf4_r7f_r4:.3f} vs_r0={uf4_r7f_r0:.3f}")
    print(f"kftq32_ladder_N32_48_64_80_128_192={ladder_str} N80_dt05={aux_m['kftq32_n80_dt05']:+.2f}%")
    print("uf4_pred_over_actual_r1_to_r7=" + ",".join(f"{x:.3f}" for x in uf4_pa))
    print("aux_verified unit_tests=ok hydro_1d=21 n64_runs=26 resolution_scan=18")
    print(
        f"n64_const_vw_NOT_CONVERGED fit_32=0.17728(dF={aux_m['dF_32_fit']*100:+.2f}%,dfTv={aux_m['dfTv_32_fit']*100:+.2f}%) "
        f"fit_48=0.27240(dF={aux_m['dF_48_fit']*100:+.2f}%,shapeL2={aux_m['shL2_48_fit']*100:.2f}%,dfTv={aux_m['dfTv_48_fit']*100:+.2f}%)"
    )
    print("tamper_tests=" + ",".join(f"{k}:{v}" for k, v in tampers))
    print(f"tamper_rejected={len(tampers)}/7")


if __name__ == "__main__":
    main()
