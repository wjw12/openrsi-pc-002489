"""
Recompute every number quoted in the submission from the per-chain files in
data/grade_a_v2/ and the FLEX tables in data/. Needs NumPy and SciPy, runs in seconds.

    python3 code/verify_claims.py

Error of a mean over chains = max(within, between):
  within  = quadrature sum of the 16-block jackknife errors of the chains, divided by m
  between = standard deviation of the chain means / sqrt(m)
p(chi2) tests whether the scatter of the chain means agrees with the jackknife errors.
"""
import glob
import json
import math
import os
import re
from collections import Counter, defaultdict

import numpy as np
from scipy import stats

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
chains = defaultdict(list)
for f in sorted(glob.glob(os.path.join(ROOT, "grade_a_v2", "S*_c*.json"))):
    chains[re.match(r"(.*)_c\d+\.json", os.path.basename(f)).group(1)].append(json.load(open(f)))
u0 = {(d["Lx"], d["Ly"], round(d["tp"], 2)): d for d in
      (json.load(open(f)) for f in glob.glob(os.path.join(ROOT, "grade_a_v2", "u0_*.json")))}


def stat(lbl, k):
    v = chains[lbl]
    x = np.array([c[k] for c in v])
    e = np.array([c[k + "_err"] for c in v])
    m = len(x)
    within = math.sqrt((e ** 2).sum()) / m
    between = x.std(ddof=1) / math.sqrt(m)
    chi2 = float((((x - np.average(x, weights=1 / e ** 2)) / e) ** 2).sum())
    return dict(v=x.mean(), e=max(within, between), within=within, between=between,
                chi2=chi2, dof=m - 1, p=stats.chi2.sf(chi2, m - 1), x=x, xe=e)


def sig(s):
    return s["v"] / s["e"]


def diff(a, b):
    d, e = b["v"] - a["v"], math.hypot(a["e"], b["e"])
    return d, e, d / e


def ratio(a, b):
    r = b["v"] / a["v"]
    return r, abs(r) * math.hypot(a["e"] / a["v"], b["e"] / b["v"])


def head(t):
    print("\n" + "=" * 100 + "\n" + t + "\n" + "=" * 100)


def name(lbl):
    c = chains[lbl][0]
    return f"{c['Lx']}x{c['Ly']} U={c['U']:g} t'={c['tp']:+.2f} bt={c['beta']:g} dtau={c['dtau']:.4f}"


ORDER = ["S1_8x6_U4_tpm02_b3", "S1_8x6_U4_tp00_b3", "S1_8x6_U4_tpp02_b3", "S1_8x6_U4_tpm02_b4",
         "S1_8x8_U4_tpm02_b3", "S1_8x8_U4_tp00_b3", "S1_8x4_U4_tpm02_b3", "S1_8x4_U4_tpm02_b4",
         "S2_6x6_U4_tpm02_b3", "S2_8x10_U4_tpm02_b3", "S2_8x6_dt0125", "S2_8x6_dt0050",
         "S1_6x4_U6_tpm02_b3"]
assert sorted(ORDER) == sorted(chains)

# ---------------------------------------------------------------------------------------------
head("0. INVENTORY: chains, seeds, lengths, sign, density")
print(f"{sum(map(len, chains.values()))} chain files at {len(chains)} parameter points")
owner = defaultdict(list)
for l in ORDER:
    v = chains[l]
    assert len({c["seed"] for c in v}) == len(v) and len({c["mu"] for c in v}) == 1
    for c in v:
        owner[c["seed"]].append(l)
    n = stat(l, "n")
    print(f"{name(l):46s} chains={len(v)} warm={v[0]['nwarm']} equal-time samples={v[0]['eq_samples']} "
          f"unequal-time={v[0]['ut_samples']} sign={np.mean([c['sign'] for c in v]):.3f} n={n['v']:.4f}({n['e']:.4f})")
print("Seeds are distinct inside every point. Points that share seeds:",
      sorted({tuple(o) for o in owner.values() if len(o) > 1}) or "none")

# ---------------------------------------------------------------------------------------------
head("1. SPIN: Sm at the neighbouring grid points minus Sm(pi,pi)")
print("dSx: q=(pi-2pi/Lx, pi); dSy: q=(pi, pi-2pi/Ly). tau in units of 2 sweeps (0.5 = uncorrelated).")
for l in ORDER:
    v = chains[l]
    a, b, s = stat(l, "dS_icx"), stat(l, "dS_icy"), stat(l, "S_pipi")
    peaks = {(c["qs_x"], c["qs_y"]) for c in v}
    at_pipi = peaks == {(v[0]["Lx"] // 2, v[0]["Ly"] // 2)}
    M = v[0]["eq_samples"]
    s2 = np.mean([M * c["block_curve_dS_icx"][0][1] ** 2 for c in v])
    rhat = math.sqrt((M - 1) / M + a["x"].var(ddof=1) / s2)
    print(f"{name(l):46s} dSx={a['v']:+.4f}({a['e']:.4f}) {sig(a):+5.1f}s p={a['p']:.2f} | dSy={b['v']:+.4f}({b['e']:.4f}) "
          f"{sig(b):+5.1f}s | Sm(pi,pi)={s['v']:.3f}({s['e']:.3f}) | tau mean/max={np.mean([c['tau_int_dS_icx'] for c in v]):.2f}/"
          f"{max(c['tau_int_dS_icx'] for c in v):.2f} Rhat={rhat:.4f} | grid maximum at (pi,pi) in all chains: {at_pipi}")
v = chains["S1_8x6_U4_tpm02_b3"]
print("Blocking, 8x6 t'=-0.2 bt=3, chain-averaged error/sqrt(6):",
      [(b, round(float(np.mean([c["block_curve_dS_icx"][i][1] for c in v])) / math.sqrt(6), 4))
       for i, (b, _) in enumerate(v[0]["block_curve_dS_icx"])])
print("Chain values:", [f"{c['seed']}: {c['dS_icx']:+.3f}({c['dS_icx_err']:.3f})" for c in v])
print("Is the t' dependence of dSx resolved?")
for a, b in [("S1_8x6_U4_tpm02_b3", "S1_8x6_U4_tp00_b3"), ("S1_8x6_U4_tpm02_b3", "S1_8x6_U4_tpp02_b3"),
             ("S1_8x8_U4_tpm02_b3", "S1_8x8_U4_tp00_b3")]:
    print("   %s -> %s: %+.3f +- %.3f (%.1f s)" % ((name(a), name(b)) + diff(stat(a, "dS_icx"), stat(b, "dS_icx"))))

# ---------------------------------------------------------------------------------------------
head("2. CURRENT RESIDUALS R(qy) = [<-kx> - Lambda_xx(0,qy)]/4 and longitudinal Ward residual")
for l in ORDER:
    r1, r2, w = stat(l, "R_qy1"), stat(l, "R_qy2"), stat(l, "ward_res")
    print(f"{name(l):46s} n={stat(l, 'n')['v']:.4f} R(2pi/Ly)={r1['v']:+.4f}({r1['e']:.4f}) R(4pi/Ly)={r2['v']:+.4f}({r2['e']:.4f}) "
          f"Ward={w['v']:+.4f}({w['e']:.4f}) {abs(sig(w)):.1f}s p={w['p']:.2f}")
for k in sorted(u0):
    print(f"U=0 {k[0]}x{k[1]} t'={k[2]:+.2f} bt=3: R(2pi/Ly)={u0[k]['R_qy1']:+.4f} R(4pi/Ly)={u0[k]['R_qy2']:+.4f} Ward={u0[k]['ward_res']:+.5f}")
w = [sig(stat(l, "ward_res")) for l in ORDER]
print(f"Ward residuals: |value|/error from {min(map(abs, w)):.1f} to {max(map(abs, w)):.1f}; chi2 = {sum(x * x for x in w):.1f} for {len(w)} points")
a, b = stat("S1_8x6_U4_tpm02_b3", "R_qy1"), stat("S2_6x6_U4_tpm02_b3", "R_qy1")
print("Same qy=pi/3, Lx=8 -> Lx=6: %+.4f +- %.4f (%.1f s)" % diff(a, b))
a, b = stat("S1_8x8_U4_tpm02_b3", "R_qy1"), stat("S2_8x10_U4_tpm02_b3", "R_qy1")
print("Ly=8 -> Ly=10 at Lx=8: %+.4f +- %.4f (%.1f s)" % diff(a, b))


def wfit(x, s):
    X = np.vstack([np.ones(len(x)), x]).T
    W = np.diag([1 / q["e"] ** 2 for q in s])
    y = np.array([q["v"] for q in s])
    C = np.linalg.inv(X.T @ W @ X)
    c = C @ X.T @ W @ y
    return c, np.sqrt(np.diag(C)), float((y - X @ c) @ W @ (y - X @ c)), len(x) - 2


L8 = ["S1_8x4_U4_tpm02_b3", "S1_8x6_U4_tpm02_b3", "S1_8x8_U4_tpm02_b3", "S2_8x10_U4_tpm02_b3"]
c, e, x2, dof = wfit(np.array([(2 * math.pi / chains[l][0]["Ly"]) ** 2 for l in L8]), [stat(l, "R_qy1") for l in L8])
print(f"Line in qy^2 through Lx=8, Ly=4..10: intercept {c[0]:+.4f} +- {e[0]:.4f} ({c[0] / e[0]:+.1f} s), chi2/dof = {x2:.1f}/{dof}")
DT = ["S2_8x6_dt0125", "S1_8x6_U4_tpm02_b3", "S2_8x6_dt0050"]
c, e, x2, dof = wfit(np.array([chains[l][0]["dtau"] ** 2 for l in DT]), [stat(l, "R_qy1") for l in DT])
print(f"Line in dtau^2, 8x6: R(pi/3, dtau->0) = {c[0]:+.4f} +- {e[0]:.4f}, slope {c[1]:+.3f} +- {e[1]:.3f}; "
      f"densities {[round(float(stat(l, 'n')['v']), 4) for l in DT]}")

# ---------------------------------------------------------------------------------------------
head("3. PAIRING: Pd, Pd-vertex, dchi_d, Gamma_d")
rng = {}
for l in ORDER:
    s = {k: stat(l, k) for k in ("Pd", "Pd_vertex", "Pd_vertex_r2", "Pd_vertex_r3", "dchi_d", "Gamma_d")}
    rng[l] = (sig(s["dchi_d"]), sig(s["Gamma_d"]))
    print(f"{name(l):46s} Pd={s['Pd']['v']:.4f}({s['Pd']['e']:.4f}) " + " ".join(
        f"{k}={s[k]['v']:+.4f}({s[k]['e']:.4f}) {sig(s[k]):.1f}s" for k in list(s)[1:]) +
        f" | p(chi2) dchi={s['dchi_d']['p']:.3f} Gamma={s['Gamma_d']['p']:.3f}")
for b in (3, 4):
    r = [x for l in ORDER if chains[l][0]["beta"] == b and chains[l][0]["U"] == 4 for x in rng[l]]
    print(f"U=4, bt={b}: dchi_d and Gamma_d significance from {min(r):.1f} to {max(r):.1f} standard errors")
print("Change from bt=3 to bt=4 at t'=-0.2, U=4:")
for a, b in [("S1_8x6_U4_tpm02_b3", "S1_8x6_U4_tpm02_b4"), ("S1_8x4_U4_tpm02_b3", "S1_8x4_U4_tpm02_b4")]:
    for k in ("Pd_vertex", "dchi_d", "Gamma_d"):
        A, B = stat(a, k), stat(b, k)
        d, r = diff(A, B), ratio(A, B)
        print(f"   {chains[a][0]['Lx']}x{chains[a][0]['Ly']} {k:10s} {A['v']:.4f}({A['e']:.4f}) -> {B['v']:.4f}({B['e']:.4f}): "
              f"change {d[0]:+.4f} +- {d[1]:.4f} ({d[2]:+.1f} s), {100 * (r[0] - 1):+.0f}% +- {100 * r[1]:.0f}%")
print("t' comparison at bt=3:")
for a, b in [("S1_8x6_U4_tpm02_b3", "S1_8x6_U4_tp00_b3"), ("S1_8x6_U4_tpm02_b3", "S1_8x6_U4_tpp02_b3"),
             ("S1_8x8_U4_tpm02_b3", "S1_8x8_U4_tp00_b3")]:
    print(f"   {name(a)} -> t'={chains[b][0]['tp']:+.2f}: " + ", ".join(
        "%s %+.4f +- %.4f (%+.1f s)" % ((k,) + diff(stat(a, k), stat(b, k)))
        for k in ("Pd_vertex", "dchi_d", "Gamma_d", "S_pipi")))
print("U=0 raw Pd:", {f"{k[0]}x{k[1]} t'={k[2]:+.2f}": u0[k]["Pd"] for k in sorted(u0)})
print("U=0 vertices (must vanish): max |Pd_vertex|, |dchi_d| =", max(max(abs(d["Pd_vertex"]), abs(d["dchi_d"])) for d in u0.values()))
print("Do jackknife errors explain the chain scatter? Sum of chi2 over all 13 points:")
for k in ("dS_icx", "R_qy1", "ward_res", "Pd_vertex", "dchi_d", "Gamma_d", "Sc_cdwx"):
    s = [stat(l, k) for l in ORDER]
    X, D = sum(q["chi2"] for q in s), sum(q["dof"] for q in s)
    print(f"   {k:10s} chi2/dof = {X:.1f}/{D}, p = {stats.chi2.sf(X, D):.3f}")
print("Time-integration rule of chi_d (left end point) at U=0: error of the sum against the exact integral")
for (Lx, Ly, tp), d in sorted(u0.items()):
    kx, ky = np.meshgrid(2 * np.pi * np.arange(Lx) / Lx, 2 * np.pi * np.arange(Ly) / Ly, indexing="ij")
    x = -2 * (np.cos(kx) + np.cos(ky)) - 4 * tp * np.cos(kx) * np.cos(ky) - d["mu"]
    g2 = (np.cos(kx) - np.cos(ky)) ** 2
    f = 1 / (np.exp(3 * x) + 1)
    exact = float((g2 * np.where(abs(x) > 1e-9, (1 - 2 * f) / np.where(abs(x) > 1e-9, 2 * x, 1), 1.5)).mean())
    rule = lambda L: sum(float((g2 * (1 - f) ** 2 * np.exp(-2 * x * i * 3 / L)).mean()) for i in range(L)) * 3 / L
    print(f"   {Lx}x{Ly} t'={tp:+.2f}: exact {exact:.5f}; stored (60 slices) {d['chi_d']:.5f}, recomputed {rule(60):.5f}; "
          f"38 slices {rule(38):.5f} ({100 * (rule(38) / exact - 1):+.1f}%)")

# ---------------------------------------------------------------------------------------------
head("4. CHARGE: equal-time Sc(q)")
for l in ORDER:
    c0 = chains[l][0]
    p, q = stat(l, "Sc_pipi"), stat(l, "Sc_cdwx")
    at_pipi = {(c["qc_x"], c["qc_y"]) for c in chains[l]} == {(c0["Lx"] // 2, c0["Ly"] // 2)}
    qx = "pi/2" if c0["Lx"] == 8 else "pi/3"
    print(f"{name(l):46s} Sc({qx},0)={q['v']:.4f}({q['e']:.4f}) Sc(pi,pi)={p['v']:.4f}({p['e']:.4f}) maximum at (pi,pi) in all chains: {at_pipi}")
for k in sorted(u0):
    print(f"U=0 {k[0]}x{k[1]} t'={k[2]:+.2f}: Sc(pi/2,0)={u0[k]['Sc_cdwx']:.4f} Sc(pi,pi)={u0[k]['Sc_pipi']:.4f}")
a, b = stat(L8[0], "Sc_cdwx"), stat(L8[2], "Sc_cdwx")
print("Sc(pi/2,0), Ly=4 -> Ly=8: %+.4f +- %.4f (%.1f s)" % diff(a, b), f"= {100 * (b['v'] / a['v'] - 1):+.1f}%")
print("Not recorded in the chain files: Sc(pi/4,0), and any static (zero-frequency) charge susceptibility.")

print("Time-step dependence on 8x6, t'=-0.2, bt=3 (the density also drifts, see section 2). Line in dtau^2:")
for k in ("dS_icx", "Sc_cdwx", "Sc_pipi", "Pd_vertex", "dchi_d", "Gamma_d"):
    s = [stat(l, k) for l in DT]
    c, e, x2, dof = wfit(np.array([chains[l][0]["dtau"] ** 2 for l in DT]), s)
    print(f"   {k:10s} dtau=0.125: {s[0]['v']:+.4f}({s[0]['e']:.4f})  0.079: {s[1]['v']:+.4f}({s[1]['e']:.4f})  0.050: {s[2]['v']:+.4f}({s[2]['e']:.4f})"
          f"  -> dtau=0: {c[0]:+.4f} +- {e[0]:.4f}; shift from 0.079: {c[0] - s[1]['v']:+.4f}")

# ---------------------------------------------------------------------------------------------
head("5. FLEX")
conv = json.load(open(os.path.join(ROOT, "sc_flex_convergence_study.json")))["convergence_grid"]
res = json.load(open(os.path.join(ROOT, "sc_flex_converged_results.json")))
flat = lambda r: (f"t'={r['tp']:+.2f} T={r['T']:.4f} grid {r['Nk']}x{r['Nk']}, {r['Nw']:4d} frequencies, tail={r['tail_sub']}: converged={r['converged']!s:5s} "
                  f"iterations={r['iters']:3d} U*chi0max={r['stoner_max']:.4f} chi_s={r['chi_s_max']:.3f} delta_s={r['delta_s']:.4f} "
                  f"Z_an={r['Z_an']:.3f} lambda_d={r['lambda_d']:.4f}")
for k in res:
    print(k)
    for r in res[k]:
        print("   " + flat(r))
print("convergence study, t'=-0.2")
for r in conv:
    print("   " + flat(r))
allrows = res["production_64x64x512"] + res["low_T_crossing_probe"]
for tp in sorted({r["tp"] for r in allrows}):
    ok = sorted(r["T"] for r in allrows if r["tp"] == tp and r["converged"])
    bad = sorted(r["T"] for r in allrows if r["tp"] == tp and not r["converged"])
    print(f"t'={tp:+.2f}: converged T/t from {ok[0]} to {ok[-1]}; NOT converged at {bad or 'none'}")
g = {(r["Nk"], r["Nw"], r["T"]): r for r in conv if r["tail_sub"]}
for T in (0.06, 0.04):
    print(f"delta_s at T={T}, 256 frequencies: 32x32 {g[32, 256, T]['delta_s']:.4f}, 64x64 {g[64, 256, T]['delta_s']:.4f}")
path = os.path.join(ROOT, "flex_crossing_check.json")
if os.path.exists(path):
    print("crossing check, t'=-0.2, n=0.875")
    rows = {(r["Nk"], r["Nw"], r["T"]): r for r in json.load(open(path))}
    est = {}
    for Nk, Nw in sorted({k[:2] for k in rows}):
        h, l = rows.get((Nk, Nw, 0.025)), rows.get((Nk, Nw, 0.020))
        if not (h and l):
            continue
        Tx = 0.025 - 0.005 * (1 - h["lambda_d"]) / (l["lambda_d"] - h["lambda_d"])
        good = h["converged"] and l["converged"]
        if good:
            est[Nk, Nw] = Tx
        print(f"   {Nk}x{Nk}, {Nw:4d} frequencies: lambda_d(0.025)={h['lambda_d']:.4f} lambda_d(0.020)={l['lambda_d']:.4f} "
              f"converged={good} -> lambda_d=1 at T/t={Tx:.5f}")
    print(f"   range over converged grids: {min(est.values()):.5f} to {max(est.values()):.5f}")

# ---------------------------------------------------------------------------------------------
head("6. STORED SUMMARY FILE AGAINST THIS RECOMPUTATION")
summ = json.load(open(os.path.join(ROOT, "grade_a_v2_dqmc_summary.json")))["production_points"]
worst = max((abs(summ[l][k] - stat(l, k)["v"]), abs(summ[l][k + "_err"] - stat(l, k)["e"]), l, k)
            for l in ORDER for k in summ[l] if k + "_err" in summ[l] and not k.endswith("cdwy"))
print("largest difference in a mean:", worst[0], " largest difference in its error:", worst[1], worst[2:])
