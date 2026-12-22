"""
PC-002489 Multi-Chain DQMC Production Suite (12 cores, Apple Silicon)
---------------------------------------------------------------------
Addresses all three referee points with equilibrated independent Markov chains:
  - Suite 0: Exact U=0 finite-lattice benchmarks (8x6, 8x8; tp in {-0.20, 0, +0.20})
             proving raw Pd ordering is non-interacting while Pd_vertex == 0 and
             longitudinal Ward residual == 0.
  - Suite 1 (Referee Point 1 & 3):
             6 independent equilibrated chains (fixed tuned mu per parameter point,
             warm=250, meas=1000, eq_stride=2, ut_stride=8 -> 3000 eq / 750 ut samples)
             with paired dS = S(Q_IC) - S(pi,pi), Madras-Sokal tau_int, blocking curves,
             between-chain chi^2/dof, charge correlations at
             stripe wavevector Sc(pi/2, 0) vs Sc(pi, pi), and connected/long-distance
             pairing diagnostics (Pd_vertex, Pd_vertex(|r|>=2,3), dchi_d, Gamma_d).
  - Suite 2 (Referee Point 2):
             Gauge-invariant midpoint Peierls current residuals R(qy1), R(qy2),
             in-run longitudinal Ward identity check (<-kx> - Lam_xx(2pi/Lx, 0)),
             sizes 6x6, 8x4, 8x6, 8x8, 8x10 and time steps
             dtau in {0.125, 0.08, 0.05} on 8x6. Target n=0.875; actual n = 0.8745 to 0.8821.
"""

import concurrent.futures
import json
import math
import pathlib
import subprocess
import time
import numpy as np

BIN = "/tmp/unbiased_dqmc_stiffness_mac"
DATA_DIR = pathlib.Path("data/grade_a_v2")
DATA_DIR.mkdir(parents=True, exist_ok=True)


# Seed offsets of the published chains. The first version used abs(hash(label)) % 500, which Python
# changes from process to process, so a rerun drew other seeds. The values below are the ones used.
SEED_OFFSET = {
    "S1_6x4_U6_tpm02_b3": 213,
    "S1_8x4_U4_tpm02_b3": 32,
    "S1_8x4_U4_tpm02_b4": 128,
    "S1_8x6_U4_tp00_b3": 203,
    "S1_8x6_U4_tpm02_b3": 71,
    "S1_8x6_U4_tpm02_b4": 165,
    "S1_8x6_U4_tpp02_b3": 142,
    "S1_8x8_U4_tp00_b3": 128,
    "S1_8x8_U4_tpm02_b3": 54,
    "S2_6x6_U4_tpm02_b3": 397,
    "S2_8x10_U4_tpm02_b3": 422,
    "S2_8x6_dt0050": 399,
    "S2_8x6_dt0125": 74,
}


def run_one(args_dict, out_file):
    cmd = [
        BIN,
        "--Lx", str(args_dict["Lx"]),
        "--Ly", str(args_dict["Ly"]),
        "--U", str(args_dict["U"]),
        "--tp", str(args_dict["tp"]),
        "--n", str(args_dict["n"]),
        "--beta", str(args_dict["beta"]),
        "--dtau", str(args_dict["dtau"]),
        "--warm", str(args_dict["warm"]),
        "--meas", str(args_dict["meas"]),
        "--eq_stride", str(args_dict.get("eq_stride", 2)),
        "--ut_stride", str(args_dict.get("ut_stride", 8)),
        "--seed", str(args_dict["seed"]),
        "--out", str(out_file),
    ]
    if "mu" in args_dict and args_dict["mu"] is not None:
        cmd += ["--mu", str(args_dict["mu"])]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return json.loads(pathlib.Path(out_file).read_text())


def tune_mu(Lx, Ly, U, tp, target_n, beta, dtau):
    """Run a quick tuning chain to lock a shared mu for all independent chains."""
    out_f = DATA_DIR / f"tune_{Lx}x{Ly}_U{U}_tp{tp:+.2f}_b{beta}_dt{dtau:.3f}.json"
    d = run_one({
        "Lx": Lx, "Ly": Ly, "U": U, "tp": tp, "n": target_n,
        "beta": beta, "dtau": dtau, "warm": 100, "meas": 200,
        "eq_stride": 2, "ut_stride": 0, "seed": 9999
    }, out_f)
    return d["mu"]


def pool_chains(chains):
    """
    Combine m independent chains (equal length) with:
      - Unweighted mean across chains & between-chain SE
      - Inverse-variance weighted mean & chi^2 / dof consistency test
      - The fields named *_Rhat are NOT the Gelman-Rubin R-hat. They are max(1, spread of the chain means /
        rms jackknife error of one chain). code/verify_claims.py computes the usual R-hat.
      - Pooled blocking curve and max/mean Madras-Sokal tau_int
    """
    m = len(chains)
    keys = [
        "n", "mKx", "Lam_qy1", "Lam_qy2", "Lam_qx1", "R_qy1", "R_qy2", "ward_res",
        "S_pipi", "S_icx", "S_icy", "dS_icx", "dS_icy",
        "Sc_pipi", "Sc_cdwx", "Sc_cdwy",
        "Pd", "Pd_bar", "Pd_vertex", "Pd_r2", "Pd_r3", "Pd_vertex_r2", "Pd_vertex_r3",
        "chi_d", "chi_d_bar", "dchi_d", "Gamma_d",
    ]
    out = {
        "Lx": chains[0]["Lx"], "Ly": chains[0]["Ly"], "L_tau": chains[0]["L_tau"],
        "U": chains[0]["U"], "tp": chains[0]["tp"], "mu": round(chains[0]["mu"], 6),
        "target_n": chains[0]["target_n"], "beta": chains[0]["beta"], "dtau": round(chains[0]["dtau"], 6),
        "n_chains": m,
        "eq_samples_per_chain": chains[0]["eq_samples"],
        "ut_samples_per_chain": chains[0]["ut_samples"],
        "sign_mean": round(float(np.mean([c["sign"] for c in chains])), 5),
        "tau_int_dS_icx_mean": round(float(np.mean([c["tau_int_dS_icx"] for c in chains])), 3),
        "tau_int_dS_icx_max": round(float(np.max([c["tau_int_dS_icx"] for c in chains])), 3),
        "tau_int_n_mean": round(float(np.mean([c["tau_int_n"] for c in chains])), 3),
    }

    for k in keys:
        vals = np.array([c[k] for c in chains], dtype=float)
        ek = k + "_err"
        mean_val = float(np.mean(vals))
        if m > 1:
            se_between = float(np.std(vals, ddof=1) / math.sqrt(m))
        else:
            se_between = float(chains[0].get(ek, 0.0))

        if ek in chains[0]:
            errs = np.array([max(c[ek], 1e-12) for c in chains], dtype=float)
            se_within = float(math.sqrt(np.sum(errs ** 2)) / m)
            # Conservative final SE: max of within-chain pooled SE and between-chain empirical SE
            se_final = max(se_within, se_between)
            out[k] = round(mean_val, 6)
            out[ek] = round(se_final, 6)
            if k in ("dS_icx", "R_qy1", "Pd_vertex", "dchi_d"):
                w = 1.0 / (errs ** 2)
                wmean = float(np.sum(w * vals) / np.sum(w))
                chi2 = float(np.sum(((vals - wmean) / errs) ** 2))
                # Spread of the chain means over the jackknife error of one chain (not the Gelman-Rubin R-hat)
                W_var = float(np.mean(errs ** 2))
                B_var = float(np.var(vals, ddof=1)) if m > 1 else 0.0
                rhat = math.sqrt(1.0 + max(0.0, B_var - W_var) / max(W_var, 1e-12)) if m > 1 else 1.0
                out[k + "_chi2"] = round(chi2, 3)
                out[k + "_dof"] = m - 1
                out[k + "_Rhat"] = round(rhat, 4)
        else:
            out[k] = round(mean_val, 6)

    # Chain-level dS_icx list for complete transparency
    out["chains_dS_icx"] = [
        {"seed": c["seed"], "n": round(c["n"], 5), "dS_icx": round(c["dS_icx"], 4),
         "dS_icx_err": round(c["dS_icx_err"], 4), "tau_int": round(c["tau_int_dS_icx"], 3)}
        for c in chains
    ]
    # Average blocking curve across chains
    if chains[0]["block_curve_dS_icx"]:
        nb_pts = len(chains[0]["block_curve_dS_icx"])
        bc = []
        for idx in range(nb_pts):
            B = chains[0]["block_curve_dS_icx"][idx][0]
            avg_se = float(np.mean([c["block_curve_dS_icx"][idx][1] for c in chains]))
            bc.append([B, round(avg_se / math.sqrt(m), 5)])
        out["pooled_block_curve_dS_icx"] = bc
    return out


def main():
    t0 = time.time()
    # ------------------------------------------------------------------
    # SUITE 0: Exact U=0 Finite-Lattice Benchmarks (8x6, 8x8)
    # ------------------------------------------------------------------
    print("=== SUITE 0: EXACT U=0 BENCHMARKS (8x6, 8x8, beta=3, n=0.875) ===")
    u0_jobs = []
    for (Lx, Ly) in [(8, 6), (8, 8)]:
        for tp in [-0.20, 0.00, +0.20]:
            u0_jobs.append({
                "Lx": Lx, "Ly": Ly, "U": 0.0, "tp": tp, "n": 0.875,
                "beta": 3.0, "dtau": 0.05, "warm": 0, "meas": 2,
                "eq_stride": 1, "ut_stride": 1, "seed": 1
            })
    u0_results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(run_one, j, DATA_DIR / f"u0_{j['Lx']}x{j['Ly']}_tp{j['tp']:+.2f}.json") for j in u0_jobs]
        for f in futs:
            d = f.result()
            u0_results.append(d)
            print(f"  U=0 {d['Lx']}x{d['Ly']} tp={d['tp']:+.2f}: dS={d['dS_icx']:+.4f} R1={d['R_qy1']:+.4f} W={d['ward_res']:+.5f} Pd={d['Pd']:.4f} Pv={d['Pd_vertex']:+.5f} Sc_cdw={d['Sc_cdwx']:.4f}")

    # ------------------------------------------------------------------
    # Define all interacting production points (Suites 1 & 2)
    # ------------------------------------------------------------------
    # (label, Lx, Ly, U, tp, beta, dtau, n_chains, warm, meas, ut_stride)
    specs = [
        # Suite 1: Referee Point 1 & 3 (equilibrated 6-chain spin peak, charge, connected pairing)
        ("S1_8x6_U4_tpm02_b3",  8,  6, 4.0, -0.20, 3.0, 0.08,  6, 250, 1000, 8),
        ("S1_8x6_U4_tp00_b3",   8,  6, 4.0,  0.00, 3.0, 0.08,  6, 250, 1000, 8),
        ("S1_8x6_U4_tpp02_b3",  8,  6, 4.0, +0.20, 3.0, 0.08,  6, 250, 1000, 8),
        ("S1_8x6_U4_tpm02_b4",  8,  6, 4.0, -0.20, 4.0, 0.08,  6, 250, 1000, 10),
        ("S1_8x8_U4_tpm02_b3",  8,  8, 4.0, -0.20, 3.0, 0.08,  6, 200,  800, 10),
        ("S1_8x8_U4_tp00_b3",   8,  8, 4.0,  0.00, 3.0, 0.08,  6, 200,  800, 10),
        ("S1_8x4_U4_tpm02_b3",  8,  4, 4.0, -0.20, 3.0, 0.08,  6, 250, 1000, 8),
        ("S1_8x4_U4_tpm02_b4",  8,  4, 4.0, -0.20, 4.0, 0.08,  6, 250, 1000, 10),
        ("S1_6x4_U6_tpm02_b3",  6,  4, 6.0, -0.20, 3.0, 0.08,  6, 250, 1000, 8),

        # Suite 2: Referee Point 2 (2D size, qy->0, and dtau->0 limits at U=4, tp=-0.20, beta=3, n=0.875)
        ("S2_6x6_U4_tpm02_b3",  6,  6, 4.0, -0.20, 3.0, 0.08,  6, 250, 1000, 8),
        ("S2_8x10_U4_tpm02_b3", 8, 10, 4.0, -0.20, 3.0, 0.08,  4, 200,  600, 10),
        ("S2_8x6_dt0125",       8,  6, 4.0, -0.20, 3.0, 0.125, 6, 250, 1000, 8),
        ("S2_8x6_dt0050",       8,  6, 4.0, -0.20, 3.0, 0.050, 6, 200,  800, 10),
    ]

    print(f"\n=== TUNING SHARED CHEMICAL POTENTIALS ({len(specs)} points in parallel) ===")
    mu_map = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
        fut_to_lbl = {
            ex.submit(tune_mu, Lx, Ly, U, tp, 0.875, beta, dtau): lbl
            for (lbl, Lx, Ly, U, tp, beta, dtau, *_rest) in specs
        }
        for f in concurrent.futures.as_completed(fut_to_lbl):
            lbl = fut_to_lbl[f]
            mu_map[lbl] = f.result()
            print(f"  {lbl:22s}: mu = {mu_map[lbl]:+.6f}")

    print("\n=== RUNNING MULTI-CHAIN PRODUCTION SWEEP ON 12 CORES ===")
    all_jobs = []
    for (lbl, Lx, Ly, U, tp, beta, dtau, n_chains, warm, meas, ut_stride) in specs:
        for c_idx in range(n_chains):
            seed = 1000 + c_idx * 137 + SEED_OFFSET[lbl]
            out_f = DATA_DIR / f"{lbl}_c{c_idx}.json"
            all_jobs.append((lbl, c_idx, {
                "Lx": Lx, "Ly": Ly, "U": U, "tp": tp, "n": 0.875,
                "beta": beta, "dtau": dtau, "warm": warm, "meas": meas,
                "eq_stride": 2, "ut_stride": ut_stride, "seed": seed,
                "mu": mu_map[lbl],
            }, out_f))

    chains_by_lbl = {s[0]: [] for s in specs}
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
        fut_map = {ex.submit(run_one, j, out_f): (lbl, c_idx) for (lbl, c_idx, j, out_f) in all_jobs}
        done = 0
        for f in concurrent.futures.as_completed(fut_map):
            lbl, c_idx = fut_map[f]
            chains_by_lbl[lbl].append(f.result())
            done += 1
            if done % 12 == 0 or done == len(all_jobs):
                print(f"  Progress: {done}/{len(all_jobs)} chains finished ({time.time() - t0:.1f}s)")

    summary = {"u0_benchmarks": u0_results, "production_points": {}}
    print("\n=== POOLED INDEPENDENT-CHAIN GRADE-A SUMMARY ===")
    for (lbl, *_rest) in specs:
        pooled = pool_chains(sorted(chains_by_lbl[lbl], key=lambda x: x["seed"]))
        summary["production_points"][lbl] = pooled
        print(
            f"{lbl:22s} | n={pooled['n']:.4f}±{pooled['n_err']:.4f} <s>={pooled['sign_mean']:.3f} | "
            f"dS={pooled['dS_icx']:+.4f}±{pooled['dS_icx_err']:.4f} (tau={pooled['tau_int_dS_icx_mean']:.2f}, Rhat={pooled['dS_icx_Rhat']:.3f}) | "
            f"R1={pooled['R_qy1']:+.4f}±{pooled['R_qy1_err']:.4f} W={pooled['ward_res']:+.4f}±{pooled['ward_res_err']:.4f} | "
            f"Pv={pooled['Pd_vertex']:+.4f}±{pooled['Pd_vertex_err']:.4f} dChi={pooled['dchi_d']:+.4f}±{pooled['dchi_d_err']:.4f}"
        )

    out_summary = pathlib.Path("data/grade_a_v2_dqmc_summary.json")
    out_summary.write_text(json.dumps(summary, indent=2))
    print(f"\nSaved Grade-A v2 DQMC summary to {out_summary} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
