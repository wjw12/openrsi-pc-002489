"""
Generate the 6-panel figure and print the tables behind it
from data/grade_a_v2_dqmc_summary.json, data/sc_flex_convergence_study.json,
data/sc_flex_converged_results.json and data/flex_crossing_check.json.
code/verify_claims.py recomputes the same numbers from the chain files.
"""

import json
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

dqmc = json.loads(pathlib.Path("data/grade_a_v2_dqmc_summary.json").read_text())
flex_conv = json.loads(pathlib.Path("data/sc_flex_convergence_study.json").read_text())
flex_prod = json.loads(pathlib.Path("data/sc_flex_converged_results.json").read_text())
flex_x = json.loads(pathlib.Path("data/flex_crossing_check.json").read_text())

pts = dqmc["production_points"]

print("=== DETAILED AUDIT TABLES ===")
print("\n[1] 6-Chain Detail for 8x6, U=4, tp=-0.20, beta=3:")
p86 = pts["S1_8x6_U4_tpm02_b3"]
for c in p86["chains_dS_icx"]:
    print(f"  seed={c['seed']}: n={c['n']:.5f}, dS_icx={c['dS_icx']:+.4f} ± {c['dS_icx_err']:.4f}, tau_int={c['tau_int']:.3f}")
print(f"  Pooled: n={p86['n']:.4f}±{p86['n_err']:.4f}, dS_icx={p86['dS_icx']:+.4f}±{p86['dS_icx_err']:.4f}, chi2={p86['dS_icx_chi2']}/{p86['dS_icx_dof']}, spread/error={p86['dS_icx_Rhat']}")
print(f"  Pooled blocking curve (B, SE): {p86['pooled_block_curve_dS_icx']}")

print("\n[2] Current-Current Residuals & Ward Identity (U=4, tp=-0.20, beta=3):")
for lbl in ["S1_8x4_U4_tpm02_b3", "S2_6x6_U4_tpm02_b3", "S1_8x6_U4_tpm02_b3",
            "S1_8x8_U4_tpm02_b3", "S2_8x10_U4_tpm02_b3", "S2_8x6_dt0125", "S2_8x6_dt0050"]:
    p = pts[lbl]
    print(f"  {lbl:20s} ({p['Lx']}x{p['Ly']}, dt={p['dtau']:.4f}, n={p['n']:.4f}): "
          f"R1={p['R_qy1']:+.4f}±{p['R_qy1_err']:.4f}, R2={p['R_qy2']:+.4f}±{p['R_qy2_err']:.4f}, "
          f"Ward={p['ward_res']:+.4f}±{p['ward_res_err']:.4f}")

# Weighted linear fit in dtau^2 for 8x6
dts = np.array([pts["S2_8x6_dt0125"]["dtau"], pts["S1_8x6_U4_tpm02_b3"]["dtau"], pts["S2_8x6_dt0050"]["dtau"]])
r1s = np.array([pts["S2_8x6_dt0125"]["R_qy1"], pts["S1_8x6_U4_tpm02_b3"]["R_qy1"], pts["S2_8x6_dt0050"]["R_qy1"]])
e1s = np.array([pts["S2_8x6_dt0125"]["R_qy1_err"], pts["S1_8x6_U4_tpm02_b3"]["R_qy1_err"], pts["S2_8x6_dt0050"]["R_qy1_err"]])
X = np.vstack([np.ones_like(dts), dts**2]).T
W = np.diag(1.0 / e1s**2)
cov = np.linalg.inv(X.T @ W @ X)
coef = cov @ (X.T @ W @ r1s)
print(f"  8x6 dtau^2->0 fit: R_qy1(0) = {coef[0]:+.4f} ± {np.sqrt(cov[0,0]):.4f}, slope = {coef[1]:+.3f} ± {np.sqrt(cov[1,1]):.3f}")

print("\n[3] Connected/Long-Distance Pairing & Charge Correlations (8x6, beta=3):")
for lbl in ["S1_8x6_U4_tpm02_b3", "S1_8x6_U4_tp00_b3", "S1_8x6_U4_tpp02_b3", "S1_8x6_U4_tpm02_b4", "S1_8x8_U4_tpm02_b3", "S1_8x8_U4_tp00_b3"]:
    p = pts[lbl]
    print(f"  {lbl:20s}: Pd={p['Pd']:.4f}±{p['Pd_err']:.4f}, Pd_bar={p['Pd_bar']:.4f}, "
          f"Pv={p['Pd_vertex']:+.4f}±{p['Pd_vertex_err']:.4f}, "
          f"Pv(|r|>=2)={p['Pd_vertex_r2']:+.4f}±{p['Pd_vertex_r2_err']:.4f}, "
          f"Pv(|r|>=3)={p['Pd_vertex_r3']:+.4f}±{p['Pd_vertex_r3_err']:.4f}, "
          f"chi_d={p['chi_d']:.4f}, dchi={p['dchi_d']:+.4f}±{p['dchi_d_err']:.4f}, "
          f"Gam_d={p['Gamma_d']:+.3f}±{p['Gamma_d_err']:.3f} | "
          f"Sc(pi,pi)={p['Sc_pipi']:.4f}±{p['Sc_pipi_err']:.4f}, Sc(pi/2,0)={p['Sc_cdwx']:.4f}±{p['Sc_cdwx_err']:.4f}")

print("\n[4] Equal-time Sc across Ly (U=4, tp=-0.20, beta=3):")
for lbl in ["S1_8x4_U4_tpm02_b3", "S1_8x6_U4_tpm02_b3", "S1_8x8_U4_tpm02_b3", "S2_8x10_U4_tpm02_b3"]:
    p = pts[lbl]
    print(f"  {p['Lx']}x{p['Ly']}: Sc(pi,pi)={p['Sc_pipi']:.4f}±{p['Sc_pipi_err']:.4f}, "
          f"Sc(pi/2,0)={p['Sc_cdwx']:.4f}±{p['Sc_cdwx_err']:.4f}, ratio={p['Sc_cdwx']/p['Sc_pipi']:.4f}")

# ------------------------------------------------------------------
# Build 6-panel figure
# ------------------------------------------------------------------
plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

fig, axes = plt.subplots(2, 3, figsize=(15.5, 9.2), dpi=220)
fig.suptitle(
    r"PC-002489: DQMC on finite clusters (a-e) and FLEX (f), $U/t=4$, $n\approx 0.875$",
    fontsize=12.0, fontweight="bold", y=0.985,
)

# Panel (a): Independent-chain dS_icx + blocking inset
ax = axes[0, 0]
c_vals = [c["dS_icx"] for c in p86["chains_dS_icx"]]
c_errs = [c["dS_icx_err"] for c in p86["chains_dS_icx"]]
xs = np.arange(1, len(c_vals) + 1)
ax.errorbar(xs, c_vals, yerr=c_errs, fmt="o", color="#1f77b4", capsize=3.5, lw=1.5, label="6 independent chains (this work)")
ax.axhspan(p86["dS_icx"] - p86["dS_icx_err"], p86["dS_icx"] + p86["dS_icx_err"], color="#1f77b4", alpha=0.18,
           label=f"Pooled: {p86['dS_icx']:+.3f} ± {p86['dS_icx_err']:.3f}")
ax.axhline(p86["dS_icx"], color="#1f77b4", ls="--", lw=1.2)
ax.axhline(0.0, color="black", ls=":", lw=1.0)
# Plot referee's 2 longer chains for direct comparison
ax.errorbar([7.2, 7.8], [-0.396, -0.242], yerr=[0.054, 0.052], fmt="s", color="#d62728", capsize=3.5, lw=1.4, label="Referee chains (n≈0.879)")
ax.set_xticks([1, 2, 3, 4, 5, 6, 7.5])
ax.set_xticklabels(["C1", "C2", "C3", "C4", "C5", "C6", "Ref"])
ax.set_ylabel(r"$\Delta S = S_m(3\pi/4,\pi) - S_m(\pi,\pi)$")
ax.set_title(r"(a) Spin difference on $8\times 6$ ($t'=-0.2, \beta=3$)")
ax.set_ylim(-0.62, 0.32)
ax.legend(loc="lower left", frameon=False, fontsize=7.5)
# Inset: blocking curve cleanly in upper-right
ins = ax.inset_axes([0.55, 0.62, 0.42, 0.33])
bc = np.array(p86["pooled_block_curve_dS_icx"])
ins.plot(bc[:, 0], bc[:, 1], "o-", color="#2ca02c", ms=3.5, lw=1.2)
ins.set_xscale("log", base=2)
ins.set_xlabel("Block B", fontsize=7.2)
ins.set_ylabel("SE", fontsize=7.2)
ins.set_title(r"Blocking ($\tau_{\mathrm{int}}=0.55$)", fontsize=7.2)
ins.tick_params(labelsize=6.8)

# Panel (b): Transverse current residual R(qy) vs qy^2 + Ward check
ax = axes[0, 1]
size_lbls = ["S1_8x4_U4_tpm02_b3", "S2_6x6_U4_tpm02_b3", "S1_8x6_U4_tpm02_b3", "S1_8x8_U4_tpm02_b3", "S2_8x10_U4_tpm02_b3"]
q1_sq = [(2 * np.pi / pts[l]["Ly"]) ** 2 for l in size_lbls]
r1_v = [pts[l]["R_qy1"] for l in size_lbls]
r1_e = [pts[l]["R_qy1_err"] for l in size_lbls]
q2_sq = [(4 * np.pi / pts[l]["Ly"]) ** 2 for l in size_lbls[2:]]
r2_v = [pts[l]["R_qy2"] for l in size_lbls[2:]]
r2_e = [pts[l]["R_qy2_err"] for l in size_lbls[2:]]
ax.errorbar(q1_sq, r1_v, yerr=r1_e, fmt="o", color="#1f77b4", capsize=3, label=r"$R(q_{y,1}=2\pi/L_y)$ ($U=4$)")
ax.errorbar(q2_sq, r2_v, yerr=r2_e, fmt="^", color="#ff7f0e", capsize=3, label=r"$R(q_{y,2}=4\pi/L_y)$ ($U=4$)")
# Exact U=0 reference points on 8x6 and 8x8
u0_86 = [u for u in dqmc["u0_benchmarks"] if u["Lx"] == 8 and u["Ly"] == 6 and abs(u["tp"] + 0.2) < 1e-6][0]
u0_88 = [u for u in dqmc["u0_benchmarks"] if u["Lx"] == 8 and u["Ly"] == 8 and abs(u["tp"] + 0.2) < 1e-6][0]
ax.plot([(2*np.pi/6)**2, (2*np.pi/8)**2], [u0_86["R_qy1"], u0_88["R_qy1"]], "ks--", ms=5, lw=1.0, label=r"$U=0$ (same code), $R(q_{y,1})$")
ax.axhline(0.0, color="black", ls=":", lw=1.0)
offsets = {"S1_8x4_U4_tpm02_b3": (5, 4), "S2_6x6_U4_tpm02_b3": (5, -10), "S1_8x6_U4_tpm02_b3": (5, 4),
           "S1_8x8_U4_tpm02_b3": (6, 4), "S2_8x10_U4_tpm02_b3": (-9, -20)}
for l, x, y in zip(size_lbls, q1_sq, r1_v):
    ax.annotate(f"{pts[l]['Lx']}×{pts[l]['Ly']}", (x, y), textcoords="offset points", xytext=offsets[l], fontsize=7.5)
ax.set_xlabel(r"$q_y^2$")
ax.set_ylabel(r"$R(q_y) = \frac{1}{4}[\langle -k_x\rangle - \Lambda_{xx}(0, q_y)]$")
ax.set_title(r"(b) Transverse residual at finite $q_y$ ($t'=-0.2, \beta=3$)")
ax.legend(loc="lower left", frameon=False)

# Panel (c): dtau^2 -> 0 Trotter scaling & Longitudinal Ward Identity
ax = axes[0, 2]
w_v = [pts[l]["ward_res"] for l in ["S2_8x6_dt0125", "S1_8x6_U4_tpm02_b3", "S2_8x6_dt0050"]]
w_e = [pts[l]["ward_res_err"] for l in ["S2_8x6_dt0125", "S1_8x6_U4_tpm02_b3", "S2_8x6_dt0050"]]
ax.errorbar(dts**2, r1s, yerr=e1s, fmt="o", color="#1f77b4", capsize=3.5, label=r"$R(q_{y,1}=\pi/3)$")
dt_line = np.linspace(0.0, 0.017, 50)
ax.plot(dt_line, coef[0] + coef[1] * dt_line, "--", color="#1f77b4", lw=1.2,
        label=rf"line in $\Delta\tau^2$, intercept {coef[0]:+.4f}±{np.sqrt(cov[0,0]):.4f}")
ax.errorbar(dts**2, w_v, yerr=w_e, fmt="s", color="#2ca02c", capsize=3.5, label=r"Longitudinal Ward $\langle -k_x\rangle - \Lambda_{xx}(q_{x,1},0)$")
ax.axhline(0.0, color="black", ls=":", lw=1.0)
ax.set_xlabel(r"$\Delta\tau^2$")
ax.set_ylabel("Residual ($t$)")
ax.set_title(r"(c) Time step and Ward residual on $8\times 6$")
ax.set_xlim(-0.0005, 0.0175)
ax.legend(loc="best", frameon=False)

# Panel (d): Raw Pd (U=0 vs U=4) vs Connected Vertex Pairing Pd_vertex & dchi_d
ax = axes[1, 0]
tps = [-0.20, 0.00, +0.20]
u0_pd = [next(u["Pd"] for u in dqmc["u0_benchmarks"] if u["Lx"]==8 and u["Ly"]==6 and abs(u["tp"]-t)<1e-6) for t in tps]
u4_lbls = ["S1_8x6_U4_tpm02_b3", "S1_8x6_U4_tp00_b3", "S1_8x6_U4_tpp02_b3"]
u4_pd = [pts[l]["Pd"] for l in u4_lbls]
u4_pv = [pts[l]["Pd_vertex"] for l in u4_lbls]
u4_pve = [pts[l]["Pd_vertex_err"] for l in u4_lbls]
u4_dc = [pts[l]["dchi_d"] for l in u4_lbls]
u4_dce = [pts[l]["dchi_d_err"] for l in u4_lbls]
x = np.arange(3)
w = 0.20
ax.bar(x - 1.5*w, u0_pd, w, color="#bbbbbb", edgecolor="black", lw=0.6, label=r"Raw $P_d$ ($U=0$)")
ax.bar(x - 0.5*w, u4_pd, w, color="#aec7e8", edgecolor="black", lw=0.6, label=r"Raw $P_d$ ($U=4$)")
ax.bar(x + 0.5*w, u4_pv, w, yerr=u4_pve, capsize=2.5, color="#1f77b4", label=r"Vertex $P_d^{\mathrm{vertex}} = P_d - \bar{P}_d$")
ax.bar(x + 1.5*w, u4_dc, w, yerr=u4_dce, capsize=2.5, color="#d62728", label=r"Vertex $\Delta\chi_d = \chi_d - \bar{\chi}_d$")
ax.set_xticks(x)
ax.set_xticklabels([r"$t'=-0.20$", r"$t'=0.00$", r"$t'=+0.20$"])
ax.set_ylabel("Pair correlation / susceptibility")
ax.set_title(r"(d) Raw $P_d$ and vertex parts ($8\times 6, \beta=3$)")
ax.legend(loc="upper right", frameon=False, fontsize=7.5)

# Panel (e): Charge correlations Sc(pi,pi) vs Sc(pi/2, 0) across Ly
ax = axes[1, 1]
ly_lbls = ["S1_8x4_U4_tpm02_b3", "S1_8x6_U4_tpm02_b3", "S1_8x8_U4_tpm02_b3", "S2_8x10_U4_tpm02_b3"]
lys = [pts[l]["Ly"] for l in ly_lbls]
sc_pi = [pts[l]["Sc_pipi"] for l in ly_lbls]
sc_pie = [pts[l]["Sc_pipi_err"] for l in ly_lbls]
sc_cdw = [pts[l]["Sc_cdwx"] for l in ly_lbls]
sc_cdwe = [pts[l]["Sc_cdwx_err"] for l in ly_lbls]
ax.errorbar(lys, sc_pi, yerr=sc_pie, fmt="o-", color="#9467bd", capsize=3.5, lw=1.6, label=r"$S_c(\pi,\pi)$ ($U=4$)")
ax.errorbar(lys, sc_cdw, yerr=sc_cdwe, fmt="s-", color="#2ca02c", capsize=3.5, lw=1.6, label=r"$S_c(\pi/2, 0)$ ($U=4$)")
ax.axhline(u0_86["Sc_cdwx"], color="#2ca02c", ls=":", lw=1.1, label=r"$U=0$ $S_c(\pi/2,0)=0.370$")
ax.set_xticks(lys)
ax.set_xlabel(r"Width $L_y$ ($L_x=8$)")
ax.set_ylabel(r"Equal-Time Charge $S_c(\mathbf{q})$")
ax.set_title(r"(e) Equal-time charge structure factor ($t'=-0.2, \beta=3$)")
ax.set_ylim(0.15, 0.50)
ax.legend(loc="center right", frameon=False)

# Panel (f): FLEX lambda_d(T) with the grid of every point named; nonconverged points left out
ax = axes[1, 2]
prod_m02 = [r for r in flex_prod["production_64x64x512"] if abs(r["tp"] + 0.20) < 1e-6 and r["converged"]]
low_t = [r for r in flex_prod["low_T_crossing_probe"] if r["converged"]]
nw_fine = max(r["Nw"] for r in flex_x if r["Nk"] == 64)
fine = [r for r in flex_x if r["converged"] and (r["Nk"], r["Nw"]) == (64, nw_fine)]
ax.plot([r["T"] for r in prod_m02], [r["lambda_d"] for r in prod_m02], "o-", color="#d62728", lw=1.6, ms=5.5,
        label=r"$\lambda_d$, $64\times 64$, 512 freq.")
ax.plot([r["T"] for r in low_t], [r["lambda_d"] for r in low_t], "o--", mfc="white", color="#d62728", lw=1.2, ms=5.5,
        label=r"$\lambda_d$, $32\times 32$, 512 freq.")
ax.plot([r["T"] for r in fine], [r["lambda_d"] for r in fine], "x", color="black", ms=7,
        label=rf"$\lambda_d$, $64\times 64$, {nw_fine} freq.")
ax.axhline(1.0, color="black", ls=":", lw=1.1)
ax.set_xlabel(r"Temperature $T/t$")
ax.set_ylabel(r"Eliashberg $\lambda_d$", color="#d62728")
ax.set_title(r"(f) FLEX $\lambda_d(T)$ and $\delta_s(T)$ ($t'=-0.2$)")
ax.set_xlim(0.015, 0.16)
ax.set_ylim(0.20, 1.08)
ax2 = ax.twinx()
ax2.spines["top"].set_visible(False)
ax2.plot([r["T"] for r in prod_m02], [r["delta_s"] for r in prod_m02], "s-", color="#1f77b4", lw=1.2, ms=4.5,
         label=r"$\delta_s$, $64\times 64$")
ax2.plot([r["T"] for r in low_t], [r["delta_s"] for r in low_t], "s--", mfc="white", color="#1f77b4", lw=1.2, ms=4.5,
         label=r"$\delta_s$, $32\times 32$")
ax2.set_ylabel(r"Spin peak shift $\delta_s$ (r.l.u.)", color="#1f77b4")
ax2.set_ylim(-0.005, 0.085)
lines1, labels1 = ax.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax.legend(lines1 + lines2, labels1 + labels2, loc="center right", frameon=False, fontsize=7.2)

plt.tight_layout(rect=[0, 0, 1, 0.96])
out_fig = pathlib.Path("figures/pc2489_grade_a_results.png")
plt.savefig(out_fig, dpi=220)
print(f"\nSaved figure to {out_fig}")
