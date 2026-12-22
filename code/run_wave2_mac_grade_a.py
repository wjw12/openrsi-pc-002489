"""
Subprocess-parallel 12-core Mac runner for:
  1. 37-point 64x64x128 self-consistent 2D Matsubara FLEX (PC-002489)
  2. 4-job pBCS BP refresh (8x4 & 8x8 CYL/PBC) with fixed |A*B|<50 filter (PC-005486)
"""
import concurrent.futures, json, os, pathlib, subprocess, sys, time

BASE = pathlib.Path(__file__).resolve().parents[2]  # superseded script; expected sibling folders PC-002489 and PC-005486
ENV = os.environ.copy()
ENV["VECLIB_MAXIMUM_THREADS"] = "1"
ENV["OMP_NUM_THREADS"] = "1"

def run_pbcs_bp_refresh():
    exe = str(BASE / "PC-005486/code/cpafqmc_grade_a_bp_mac")
    out_dir = BASE / "PC-005486/data/mac_grade_a"
    specs = [
        ("ga_8x4_cyl_pbcs10_bp", 8, 4, 14, 14, "cyl", 256, 120, 8, 35, 25, 12),
        ("ga_8x4_pbc_pbcs10_bp", 8, 4, 14, 14, "pbc", 256, 120, 8, 35, 25, 12),
        ("ga_8x8_cyl_pbcs10_bp", 8, 8, 28, 28, "cyl", 192, 100, 8, 25, 20, 10),
        ("ga_8x8_pbc_pbcs10_bp", 8, 8, 28, 28, "pbc", 192, 100, 8, 25, 20, 10),
    ]
    def one(sp):
        tag, Lx, Ly, Nu, Nd, bc, nw, eq, blk, stp, bp, rel = sp
        out_json = out_dir / f"{tag}.json"
        t0 = time.time()
        cmd = [
            exe, "--Lx", str(Lx), "--Ly", str(Ly), "--Nup", str(Nu), "--Ndn", str(Nd),
            "--U", "8.0", "--tp", "-0.25", "--bc", bc, "--trial", "pbcs",
            "--delta0", "0.10", "--walkers", str(nw), "--eq", str(eq),
            "--blocks", str(blk), "--steps", str(stp), "--bp", str(bp), "--rel", str(rel),
            "--seed", "2027", "--tag", tag, "--out", str(out_json)
        ]
        subprocess.run(cmd, check=True, env=ENV, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        d = json.loads(out_json.read_text())
        d["wall_s"] = round(time.time() - t0, 1)
        print(f"[PBCS-BP {d['wall_s']:5.1f}s] {tag:22s} | Emix={d['E_mix']:+.5f}±{d['E_mix_err']:.5f} | Ebp={d['E_bp']:+.5f}±{d['E_bp_err']:.5f} | Mstr2={d['Mstr2']:.4f}", flush=True)
        return d
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        res = list(ex.map(one, specs))
    (out_dir / "pbcs_bp_refresh.json").write_text(json.dumps(res, indent=2))
    return res

def run_flex_64_subproc():
    out_dir = BASE / "PC-002489/data/mac_grade_a"
    tasks = []
    for U in [4.0, 6.0]:
        for tp in [-0.30, -0.20, 0.00, +0.20]:
            for T in [0.15, 0.10, 0.06, 0.04]:
                tasks.append((U, tp, 0.875, T))
    for d in [1/16, 1/12, 1/8, 1/6, 1/5]:
        tasks.append((6.0, -0.20, 1.0 - d, 0.05))

    def one_flex(p):
        U, tp, n, T = p
        code = (
            f"import sys, json; sys.path.insert(0, '{BASE}/PC-002489/code'); "
            f"import sc_flex_2d; "
            f"r = sc_flex_2d.solve_flex(Nk=64, Nw=128, U={U}, tp={tp}, target_n={n}, T={T}, max_iter=80, tol=2e-4, mix=0.30); "
            f"print(json.dumps(r))"
        )
        t0 = time.time()
        out = subprocess.check_output([sys.executable, "-c", code], env=ENV, text=True).strip()
        r = json.loads(out.splitlines()[-1])
        r["wall_s"] = round(time.time() - t0, 1)
        print(f"[FLEX64 {r['wall_s']:4.1f}s] U={U:.0f} tp={tp:+.2f} d={r['delta']:.4f} T={T:.3f} | conv={str(r['converged']):5s} chi_s={r['chi_s_max']:6.2f} ds={r['delta_s']:.4f} xi={r['xi_s']:5.2f} Zan={r['Z_an']:.3f} Znd={r['Z_nd']:.3f} lam_d={r['lambda_d']:.4f}", flush=True)
        return r

    t0 = time.time()
    print(f"Launching {len(tasks)} 64x64x128 self-consistent FLEX points across 8 workers...", flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        res = list(ex.map(one_flex, tasks))
    (out_dir / "sc_flex_64x64_results.json").write_text(json.dumps(res, indent=2))
    print(f"ALL {len(res)} 64x64 FLEX points complete in {time.time()-t0:.1f}s", flush=True)
    return res

if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as top:
        f1 = top.submit(run_pbcs_bp_refresh)
        f2 = top.submit(run_flex_64_subproc)
        f1.result()
        f2.result()
    print("WAVE 2 COMPLETE!", flush=True)
