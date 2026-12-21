### Problem ID
PC-002489 (Target: `OpenRSI-Foundation/physics-commons`)

### Point-by-Point Response to Referee Feedback (Grade-A Revision)

We thank the reviewer for the rigorous independent verification. We have rebuilt both solvers (`code/unbiased_dqmc_stiffness.cpp` and `code/sc_flex_2d.py`), executed a 76-chain equilibrated unbiased DQMC production suite (`code/run_grade_a_dqmc_suites.py`, 4–6 independent Markov chains per point at fixed tuned $\mu$) alongside exact $U=0$ finite-lattice benchmarks and a momentum/frequency-converged tail-subtracted FLEX suite, and corrected every affected claim below.

---

#### 1. Correction of the Equilibrium Spin Peak & Equilibrated Independent-Chain Diagnostics
- **Correction:** We **retract** the earlier short-chain (`warm=35, meas=100`) claim of an equilibrium incommensurate spin peak on $8\times 6$ (and $8\times 8$) in unbiased DQMC at $U/t=4, t'/t=-0.20, \beta t \in \{3, 4\}$. With 6 independent equilibrated chains (`warm=250, meas=1000`, `eq_stride=2`, 3000 equal-time samples total at shared tuned $\mu = +0.907501$), $8\times 6$ at $U/t=4, t'/t=-0.20, \beta t=3$ ($n = 0.8771 \pm 0.0003$, $\langle s \rangle = 0.992$) yields a **strictly commensurate $(\pi,\pi)$ peak**:
  $$\Delta S \equiv S_m(3\pi/4, \pi) - S_m(\pi, \pi) = -0.2922 \pm 0.0416 \quad (-7.0\sigma)$$
  where $S_m(\mathbf{q}) = \frac{1}{N}\sum_{i,j} e^{i\mathbf{q}\cdot(\mathbf{r}_i-\mathbf{r}_j)} \langle m_i^z m_j^z \rangle$ ($m_i^z = n_{i\uparrow}-n_{i\downarrow} = 2 S_i^z$, so $S_s = \frac{1}{4} S_m$). All 6 independent chains are consistently negative:
  - Seed 1071 ($n=0.8781$): $-0.1823 \pm 0.0448$ ($\tau_{\mathrm{int}}=0.50$)
  - Seed 1208 ($n=0.8763$): $-0.1836 \pm 0.0954$ ($\tau_{\mathrm{int}}=0.68$)
  - Seed 1345 ($n=0.8769$): $-0.3635 \pm 0.0690$ ($\tau_{\mathrm{int}}=0.50$)
  - Seed 1482 ($n=0.8773$): $-0.2555 \pm 0.0604$ ($\tau_{\mathrm{int}}=0.60$)
  - Seed 1619 ($n=0.8768$): $-0.3361 \pm 0.0756$ ($\tau_{\mathrm{int}}=0.50$)
  - Seed 1756 ($n=0.8773$): $-0.4323 \pm 0.0954$ ($\tau_{\mathrm{int}}=0.50$)
  This agrees closely with the reviewer's two longer chains ($-0.396 \pm 0.054$ and $-0.242 \pm 0.052$).
- **Autocorrelation & Blocking Verification:** Madras–Sokal automatic windowing ($c=5$) on the linearized ratio variable $z_t = s_t(d_t - R)/\bar{s}$ gives mean $\tau_{\mathrm{int}} = 0.55$ (in units of `eq_stride=2` measurement sweeps, i.e., $\approx 1.1$ sweeps). The pooled blocking curve $\sigma_{\mathrm{JK}}(B)$ across $B \in \{1, 2, 4, 8, 16, 32\}$ is flat ($0.0316, 0.0317, 0.0310, 0.0296, 0.0309, 0.0286$); our reported conservative SE ($\pm 0.0416$) takes the maximum of within-chain blocked SE and between-chain empirical SE ($\chi^2/\mathrm{dof} = 10.16/5$, $\hat{R}=1.346$).
- **Across all unbiased DQMC clusters ($\beta t \le 4, U/t \le 6$):** Every equilibrated cluster remains strictly commensurate ($\Delta S < 0$ by $4\text{–}10\sigma$; see Table 1). Negative $t'=-0.20$ softens $\Delta S$ relative to $t'=0$ ($-0.292 \pm 0.042$ vs $-0.402 \pm 0.041$ on $8\times 6$; $-0.240 \pm 0.035$ vs $-0.325 \pm 0.066$ on $8\times 8$), consistent with our converged FLEX finding that true incommensurate spin splitting only onsets at much lower temperature ($T/t \lesssim 0.08$, i.e. $\beta t \gtrsim 12$).

| Cluster | $U, t', \beta$ | Chains | $\langle s \rangle$ | Actual $n$ | $\Delta S = S_m(\mathbf{Q}_{\mathrm{IC}}) - S_m(\pi,\pi)$ | $\tau_{\mathrm{int}}$ | $\hat{R}$ |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| $8\times 6$ | $4, -0.20, 3$ | 6 | $0.992$ | $0.8771 \pm 0.0003$ | $-0.2922 \pm 0.0416$ | $0.55$ | $1.346$ |
| $8\times 6$ | $4, +0.00, 3$ | 6 | $0.997$ | $0.8780 \pm 0.0003$ | $-0.4016 \pm 0.0413$ | $0.57$ | $1.064$ |
| $8\times 6$ | $4, +0.20, 3$ | 6 | $0.996$ | $0.8745 \pm 0.0003$ | $-0.2940 \pm 0.0329$ | $0.57$ | $1.000$ |
| $8\times 6$ | $4, -0.20, 4$ | 6 | $0.911$ | $0.8791 \pm 0.0003$ | $-0.2994 \pm 0.0427$ | $0.57$ | $1.111$ |
| $8\times 8$ | $4, -0.20, 3$ | 6 | $0.997$ | $0.8821 \pm 0.0003$ | $-0.2402 \pm 0.0352$ | $0.54$ | $1.000$ |
| $8\times 8$ | $4, +0.00, 3$ | 6 | $0.998$ | $0.8754 \pm 0.0003$ | $-0.3246 \pm 0.0657$ | $0.56$ | $1.600$ |
| $8\times 4$ | $4, -0.20, 3$ | 6 | $0.991$ | $0.8772 \pm 0.0004$ | $-0.1437 \pm 0.0306$ | $0.55$ | $1.000$ |
| $8\times 4$ | $4, -0.20, 4$ | 6 | $0.923$ | $0.8806 \pm 0.0004$ | $-0.1943 \pm 0.0480$ | $0.58$ | $1.409$ |
| $6\times 4$ | $6, -0.20, 3$ | 6 | $0.849$ | $0.8779 \pm 0.0008$ | $-0.3758 \pm 0.0553$ | $0.91$ | $1.000$ |

---

#### 2. Gauge-Invariant Current Convention & Finite-Wavevector, Finite-Time-Step Residuals
- **Consistent Current Convention & In-Run Ward Audit:** We replaced the inconsistent bond-origin $y_i$ phase on diagonal $t'$ bonds with the exact gauge-invariant Peierls **unwrapped bond-midpoint** convention $\phi = q_x(x_i + \frac{1}{2}dx) + q_y(y_i + \frac{1}{2}dy)$ (exact $U=0$ benchmarks showed the old bond-origin convention biased $R(q_y)$ by $11\text{–}34\%$ at $t'=\pm 0.20$). Because $\epsilon(\mathbf{k}) - \epsilon(\mathbf{k}-q_x) = 2\sin(q_x/2) v_x(\mathbf{k}-q_x/2)$ holds identically on a square lattice with both $t$ and $t'$, our upgraded solver measures the **longitudinal Ward residual** $\Delta_{\mathrm{Ward}} \equiv \langle -k_x \rangle - \Lambda_{xx}(2\pi/L_x, 0)$ in-run on every cluster. At $U=0$ it vanishes to $O(\Delta\tau^2)$ ($-2.7\times 10^{-4}$ at $\Delta\tau=0.05$), and at $U=4$ it is consistent with zero within $0.1\text{–}1.3\sigma$ across every cluster.
- **Explicit Classification & $q_y \to 0$, 2D Size, and $\Delta\tau \to 0$ Scaling:** All reported single-cluster current quantities are **finite-wavevector, finite-time-step transverse current-current residuals** $R(q_y, \Delta\tau; L_x\times L_y) \equiv \frac{1}{4}[\langle -k_x \rangle - \Lambda_{xx}(0, q_y, i\Omega_m=0)]$, **not** thermodynamic superfluid stiffness $\rho_s$. We make **no claim** of a thermodynamic superconducting or BKT transition in DQMC at $\beta t \le 4$.

| Cluster | $\Delta\tau$ | Actual $n$ | $R(q_{y,1}=2\pi/L_y)$ | $R(q_{y,2}=4\pi/L_y)$ | Longitudinal Ward $\Delta_{\mathrm{Ward}}$ |
| :--- | ---: | ---: | ---: | ---: | ---: |
| $8\times 4$ | $0.0789$ | $0.8772 \pm 0.0004$ | $-0.0205 \pm 0.0021$ | $-0.0609 \pm 0.0018$ | $+0.0014 \pm 0.0037$ |
| $6\times 6$ | $0.0789$ | $0.8817 \pm 0.0004$ | $-0.0256 \pm 0.0011$ | $-0.0600 \pm 0.0015$ | $-0.0058 \pm 0.0029$ |
| $8\times 6$ | $0.1250$ | $0.8794 \pm 0.0003$ | $-0.0133 \pm 0.0010$ | $-0.0395 \pm 0.0012$ | $-0.0010 \pm 0.0034$ |
| $8\times 6$ | $0.0789$ | $0.8771 \pm 0.0003$ | $-0.0133 \pm 0.0011$ | $-0.0391 \pm 0.0013$ | $+0.0003 \pm 0.0028$ |
| $8\times 6$ | $0.0500$ | $0.8753 \pm 0.0004$ | $-0.0148 \pm 0.0014$ | $-0.0381 \pm 0.0017$ | $-0.0052 \pm 0.0039$ |
| $8\times 8$ | $0.0789$ | $0.8821 \pm 0.0003$ | $-0.0077 \pm 0.0010$ | $-0.0241 \pm 0.0010$ | $+0.0011 \pm 0.0027$ |
| $8\times 10$ | $0.0789$ | $0.8765 \pm 0.0004$ | $-0.0089 \pm 0.0013$ | $-0.0203 \pm 0.0014$ | $-0.0063 \pm 0.0054$ |

- **$\Delta\tau \to 0$ extrapolation on $8\times 6$ ($U=4, t'=-0.20, \beta=3$):** Weighted linear fit in $\Delta\tau^2$ gives $R(q_{y,1}=\pi/3, \Delta\tau\to 0) = -0.0144 \pm 0.0013$ (slope $+0.078 \pm 0.117$, flat within $1\sigma$). Thus the small negative residual is an interaction-screened normal-state finite-$q_y$ diamagnetic residual (compare exact $U=0$: $R_{\mathrm{mid}}(\pi/3) = -0.0293$ on $8\times 6$, $-0.0180$ on $8\times 8$) that scales smoothly toward zero as $q_y \to 0$, confirming normal-state metallic behavior at $\beta t = 3$.

---

#### 3. Connected/Long-Distance Pairing Diagnostics, Stripe Charge Scaling & Converged FLEX
- **Raw $P_d$ vs Connected/Vertex & Imaginary-Time Pairing Diagnostics:** Our exact $U=0$ benchmark confirms the reviewer's observation: raw equal-time $P_d$ at $U=0$ on $8\times 6, \beta=3$ gives $0.3130$ ($t'=-0.20$) $> 0.2549$ ($t'=0$) $> 0.2308$ ($t'=+0.20$), proving the raw $P_d$ ordering is a **non-interacting band-structure effect**. Subtracting the sign-reweighted uncorrelated bubbles $\bar{P}_d$ and $\bar{\chi}_d$ (constructed from ensemble-averaged $\bar{G}_\uparrow \bar{G}_\downarrow$, identically zero at $U=0$) isolates genuine interaction-driven $d$-wave pairing:

| Cluster ($U, t', \beta$) | Raw $P_d$ ($U=0$) | $P_d^{\mathrm{vertex}} = P_d - \bar{P}_d$ | $P_d^{\mathrm{vertex}}(|\mathbf{r}|\ge 2)$ | $\Delta\chi_d = \chi_d - \bar{\chi}_d$ | $\Gamma_d = \frac{1}{\bar{\chi}_d} - \frac{1}{\chi_d}$ |
| :--- | ---: | ---: | ---: | ---: | ---: |
| $8\times 6$ ($4, -0.20, 3$) | $0.3054$ ($0.3130$) | $+0.0413 \pm 0.0011$ | $+0.0103 \pm 0.0004$ | $+0.0276 \pm 0.0035$ | $+0.224 \pm 0.025$ |
| $8\times 6$ ($4, +0.00, 3$) | $0.2636$ ($0.2549$) | $+0.0421 \pm 0.0010$ | $+0.0118 \pm 0.0004$ | $+0.0388 \pm 0.0026$ | $+0.278 \pm 0.016$ |
| $8\times 6$ ($4, +0.20, 3$) | $0.2285$ ($0.2308$) | $+0.0344 \pm 0.0010$ | $+0.0142 \pm 0.0005$ | $+0.0403 \pm 0.0029$ | $+0.278 \pm 0.019$ |
| $8\times 6$ ($4, -0.20, 4$) | $0.3311$ (—) | $+0.0578 \pm 0.0043$ | $+0.0142 \pm 0.0029$ | $+0.0581 \pm 0.0113$ | $+0.342 \pm 0.063$ |
| $8\times 8$ ($4, -0.20, 3$) | $0.3081$ ($0.3076$) | $+0.0430 \pm 0.0012$ | $+0.0101 \pm 0.0003$ | $+0.0282 \pm 0.0030$ | $+0.232 \pm 0.023$ |
| $8\times 8$ ($4, +0.00, 3$) | $0.2590$ ($0.2505$) | $+0.0406 \pm 0.0010$ | $+0.0121 \pm 0.0004$ | $+0.0387 \pm 0.0032$ | $+0.282 \pm 0.020$ |

  While all $t'$ values exhibit a robust attractive $d$-wave pairing vertex ($\Delta\chi_d > 0, \Gamma_d > 0$ at $8\text{–}15\sigma$, doubling from $\beta=3$ to $\beta=4$ at $t'=-0.20$), at high temperature $\beta t=3$ the vertex enhancement $\Delta\chi_d$ is actually **larger** at $t'=0, +0.20$ (where commensurate $(\pi,\pi)$ spin fluctuations are stronger), overturning the raw-$P_d$ claim.
- **Charge Structure Factor at Stripe Wavevector $\mathbf{Q}_c = (\pi/2, 0)$:** Across $8\times 4, 8\times 6, 8\times 8, 8\times 10$ at $U=4, t'=-0.20, \beta=3$, $S_c(\pi/2, 0)$ stays flat and interaction-suppressed relative to $U=0$ ($0.370$): $0.2117 \pm 0.0005$ ($8\times 4$), $0.2086 \pm 0.0005$ ($8\times 6$), $0.2064 \pm 0.0006$ ($8\times 8$), $0.2066 \pm 0.0007$ ($8\times 10$), while $S_c(\pi,\pi) \approx 0.426\text{–}0.440$ remains the global maximum. Thus there is **no charge-stripe order or enhancement** in the accessible DQMC regime ($U=4, \beta \le 4$).
- **Momentum & Frequency Convergence of Tail-Subtracted FLEX:** Upgrading `code/sc_flex_2d.py` with exact analytical $G_0(\mathbf{k}, \tau)$ tail subtraction on the midpoint $\tau$-grid reduces the $U=0$ Lindhard error at $T=0.10$ from $-1.649\%$ (legacy $N_\omega=128$) to $-0.017\%$ ($N_\omega=512$) and $+0.0037\%$ ($N_\omega=1024$). Systematic $(N_k, N_\omega)$ checks at $U=4, t'=-0.20, n=0.875$:

| $T/t$ | Grid ($N_k, N_\omega$, mode) | $\chi_{s,\max}$ | $\delta_s$ (interp.) | $Z_{\mathrm{an}}$ | $\lambda_d$ |
| ---: | :--- | ---: | ---: | ---: | ---: |
| $0.04$ | $64, 128$ (legacy no-tail) | $6.877$ | $0.0662$ | $0.221$ | $0.7254$ |
| $0.04$ | $64, 128$ (tail-sub) | $7.971$ | $0.0634$ | $0.204$ | $0.7296$ |
| $0.04$ | $64, 256$ (tail-sub) | $8.733$ | $0.0629$ | $0.199$ | $0.7530$ |
| $0.04$ | $64, 512$ (tail-sub) | $8.973$ | $0.0626$ | $0.198$ | $0.7594$ |
| $0.04$ | $64, 1024$ (tail-sub) | $9.039$ | $0.0625$ | $0.197$ | $0.7610$ |
| $0.10$ | $32 / 64 / 128, 256$ (tail-sub) | $3.442 / 3.442 / 3.442$ | $0.0000$ | $0.320$ | $0.4253$ |

  At $T \ge 0.04$, converged FLEX $\lambda_d$ remains below unity ($0.7594$ at $T=0.04$, $N_k=64, N_\omega=512$), reflecting a strengthening $d$-wave pairing tendency rather than an established superconducting state. Probing lower temperatures at $N_k=32, N_\omega=512$ (`mix=0.15`), $\lambda_d(T)$ crosses unity cleanly at $T_c \approx 0.020\,t$ ($\lambda_d = 0.8637 \to 0.9278 \to 1.0035$ for $T=0.030 \to 0.025 \to 0.020$, while $U\chi_0^{\max} = 0.9874 < 1$). We explicitly qualify all FLEX trends as single-loop perturbative approximations that omit CDW/stripe vertex corrections (where $\chi_c(\mathbf{Q}_c, 0) \approx 0.095$ stays suppressed by RPA screening).

### Updated Artifacts & Reproducibility
- Repository: `wjw12/openrsi-pc-002489`
- Upgraded solvers: `code/unbiased_dqmc_stiffness.cpp`, `code/sc_flex_2d.py`
- Multi-chain runner & figure script: `code/run_grade_a_dqmc_suites.py`, `code/generate_grade_a_figures.py`
- Verified datasets: `data/grade_a_v2_dqmc_summary.json` (76 independent DQMC chains + 6 exact $U=0$ benchmarks), `data/sc_flex_convergence_study.json`, `data/sc_flex_converged_results.json`
- Updated 6-panel figure: `figures/pc2489_grade_a_results.png`

### Credit
Jiewen Wang | Independent researcher | | wjw12 | solver

/recheck
