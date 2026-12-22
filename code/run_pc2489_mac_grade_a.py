"""
Apple Silicon 12-Core Grade-A Production Runner for PC-002489
Runs:
  1. Unbiased Hirsch DQMC (exact full connected+disconnected Lambda_xx -> rho_s,
     S_s(q), S_c(q), P_d, zero sign-rejection bias, dtau=0.08) across Ly=4,6,8 & beta=2..5.
  2. High-resolution Self-Consistent 2D Matsubara FLEX (64x64x128) across U, t', T, delta.
"""
import concurrent.futures, json, os, pathlib, subprocess, sys, time

BASE = pathlib.Path(__file__).resolve().parents[2]  # superseded script; expected sibling folders PC-002489 and PC-005486
ENV = os.environ.copy()
ENV["VECLIB_MAXIMUM_THREADS"] = "1"
ENV["OMP_NUM_THREADS"] = "1"

dqmc_exe = str(BASE / "PC-002489/code/unbiased_dqmc_stiffness_mac")
out_dir = BASE / "PC-002489/data/mac_grade_a"
out_dir.mkdir(parents=True, exist_ok=True)

# 18 unbiased DQMC runs: Ly=4, 6, 8 width scaling + beta=2,3,4,5 temperature scaling + t'=-0.2, 0.0, +0.2
dqmc_specs = [
    # (tag, Lx, Ly, U, tp, target_n, beta, dtau, warm, meas, seed)
    # 1) U=4.0 beta scaling on 8x4, 8x6, 8x8 (sign stays well-behaved for unbiased DQMC!)
    ("dqmc_8x4_U4_tpm02_b2",  8, 4, 4.0, -0.20, 0.875, 2.0, 0.08, 40, 120, 101),
    ("dqmc_8x4_U4_tpm02_b3",  8, 4, 4.0, -0.20, 0.875, 3.0, 0.08, 40, 120, 102),
    ("dqmc_8x4_U4_tpm02_b4",  8, 4, 4.0, -0.20, 0.875, 4.0, 0.08, 40, 120, 103),
    ("dqmc_8x4_U4_tpm02_b5",  8, 4, 4.0, -0.20, 0.875, 5.0, 0.08, 40, 120, 104),
    ("dqmc_8x4_U4_tp00_b4",   8, 4, 4.0,  0.00, 0.875, 4.0, 0.08, 40, 120, 105),
    ("dqmc_8x4_U4_tpp02_b4",  8, 4, 4.0, +0.20, 0.875, 4.0, 0.08, 40, 120, 106),
    # 2) True 2D width scaling Ly = 4, 6, 8 at U=4.0, t'=-0.20, beta=3.0 and 4.0
    ("dqmc_8x6_U4_tpm02_b3",  8, 6, 4.0, -0.20, 0.875, 3.0, 0.08, 35, 100, 201),
    ("dqmc_8x6_U4_tpm02_b4",  8, 6, 4.0, -0.20, 0.875, 4.0, 0.08, 35, 100, 202),
    ("dqmc_8x6_U4_tp00_b3",   8, 6, 4.0,  0.00, 0.875, 3.0, 0.08, 35, 100, 203),
    ("dqmc_8x6_U4_tpp02_b3",  8, 6, 4.0, +0.20, 0.875, 3.0, 0.08, 35, 100, 204),
    ("dqmc_8x8_U4_tpm02_b3",  8, 8, 4.0, -0.20, 0.875, 3.0, 0.08, 30,  80, 301),
    ("dqmc_8x8_U4_tp00_b3",   8, 8, 4.0,  0.00, 0.875, 3.0, 0.08, 30,  80, 302),
    # 3) Strong coupling U=6.0 & U=8.0 benchmarks on 6x4 and 8x4 (exact unbiased sign check)
    ("dqmc_6x4_U6_tpm02_b3",  6, 4, 6.0, -0.20, 0.875, 3.0, 0.08, 40, 140, 401),
    ("dqmc_6x4_U6_tp00_b3",   6, 4, 6.0,  0.00, 0.875, 3.0, 0.08, 40, 140, 402),
    ("dqmc_6x4_U6_tpp02_b3",  6, 4, 6.0, +0.20, 0.875, 3.0, 0.08, 40, 140, 403),
    ("dqmc_6x4_U8_tpm02_b2",  6, 4, 8.0, -0.20, 0.875, 2.0, 0.08, 40, 140, 501),
    ("dqmc_6x4_U8_tp00_b2",   6, 4, 8.0,  0.00, 0.875, 2.0, 0.08, 40, 140, 502),
    ("dqmc_6x4_U8_tpp02_b2",  6, 4, 8.0, +0.20, 0.875, 2.0, 0.08, 40, 140, 503),
]

def run_dqmc(sp):
    tag, Lx, Ly, U, tp, n, beta, dtau, warm, meas, seed = sp
    out_json = out_dir / f"{tag}.json"
    t0 = time.time()
    cmd = [
        dqmc_exe, "--Lx", str(Lx), "--Ly", str(Ly),
        "--U", f"{U:.2f}", "--tp", f"{tp:.2f}", "--n", f"{n:.4f}",
        "--beta", f"{beta:.2f}", "--dtau", f"{dtau:.3f}",
        "--warm", str(warm), "--meas", str(meas),
        "--seed", str(seed), "--out", str(out_json)
    ]
    subprocess.run(cmd, check=True, env=ENV, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    d = json.loads(out_json.read_text())
    d["tag"] = tag
    d["wall_s"] = round(time.time() - t0, 1)
    print(f"[DQMC {d['wall_s']:5.1f}s] {tag:22s} | <s>={d['sign']:.3f} | n={d['n']:.4f}±{d['n_err']:.4f} | rho_s={d['rho_s']:+.4f}±{d['rho_s_err']:.4f} | S_pk={d['S_peak']:.3f}(ds={d['delta_s']:.3f}) | Pd={d['Pd']:.4f}±{d['Pd_err']:.4f}", flush=True)
    return d

def run_flex_64():
    sys.path.insert(0, str(BASE / "PC-002489/code"))
    import sc_flex_2d
    tasks = []
    for U in [4.0, 6.0]:
        for tp in [-0.30, -0.20, 0.00, +0.20]:
            for T in [0.15, 0.10, 0.06, 0.04]:
                tasks.append((U, tp, 0.875, T))
    for d in [1/16, 1/12, 1/8, 1/6, 1/5]:
        tasks.append((6.0, -0.20, 1.0 - d, 0.05))
    def one_flex(p):
        U, tp, n, T = p
        t0 = time.time()
        r = sc_flex_2d.solve_flex(Nk=64, Nw=128, U=U, tp=tp, target_n=n, T=T, max_iter=80, tol=2e-4, mix=0.30)
        r["wall_s"] = round(time.time() - t0, 1)
        return r
    t0 = time.time()
    print(f"\nLaunching {len(tasks)} 64x64x128 self-consistent FLEX points across 12 cores...", flush=True)
    with concurrent.futures.ProcessPoolExecutor(max_workers=12) as ex:
        res = list(ex.map(one_flex, tasks))
    (out_dir / "sc_flex_64x64_results.json").write_text(json.dumps(res, indent=2))
    print(f"ALL {len(res)} 64x64 FLEX points complete in {time.time()-t0:.1f}s", flush=True)
    return res

if __name__ == "__main__":
    t0 = time.time()
    print(f"Launching {len(dqmc_specs)} unbiased Hirsch DQMC runs across 12 Apple Silicon cores...", flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
        dqmc_res = list(ex.map(run_dqmc, dqmc_specs))
    (out_dir / "unbiased_dqmc_summary.json").write_text(json.dumps(dqmc_res, indent=2))
    print(f"ALL {len(dqmc_res)} DQMC runs complete in {time.time()-t0:.1f}s", flush=True)
    run_flex_64()
