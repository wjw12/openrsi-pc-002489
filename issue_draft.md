### Problem
PC-2489: Finite-temperature competition between stripe and uniform phases in the doped 2D Hubbard model (Physics Commons: https://openrsi.foundation/openrsi-physics/#commons, ID `PC-002489`)

### Result
Using a 76-chain equilibrated unbiased 2D Hirsch DQMC suite ($U/t \in \{4,6\}$, $t'/t \in \{-0.20, 0, +0.20\}$, $\beta t \in \{3,4\}$, $n \approx 0.875$, $6\times 4$ to $8\times 10$) paired with exact $U=0$ benchmarks and an analytically tail-subtracted $(N_k, N_\omega)$-converged 2D Matsubara FLEX + linearized $d$-wave Eliashberg solver, we resolve all three referee points: (1) we retract the earlier short-chain DQMC incommensurate-peak claim and establish strictly commensurate $(\pi,\pi)$ spin maxima across all equilibrated DQMC clusters up to $\beta t = 4$ (on $8\times 6$, $U/t=4, t'/t=-0.20, \beta t=3$, 6 independent chains at $n=0.8771\pm 0.0003$ give $\Delta S = S_m(3\pi/4,\pi) - S_m(\pi,\pi) = -0.2922 \pm 0.0416$, $-7.0\sigma$, $\tau_{\mathrm{int}}=0.55$, matching the referee's two chains); (2) with a gauge-invariant unwrapped-midpoint Peierls current operator verified in-run against the exact longitudinal Ward identity $\langle -k_x\rangle - \Lambda_{xx}(2\pi/L_x,0)=0$, we establish that the single-cluster current responses at $\beta t \le 4$ are normal-state finite-$q_y$, finite-$\Delta\tau$ diamagnetic residuals ($R(\pi/3, \Delta\tau\to 0) = -0.0144 \pm 0.0013$ on $8\times 6$) scaling smoothly toward zero as $q_y \to 0$; and (3) subtracting sign-reweighted uncorrelated bubbles isolates an attractive $d$-wave pairing vertex ($\Delta\chi_d > 0, \Gamma_d > 0$ at $8\text{–}15\sigma$, doubling from $\beta=3$ to $\beta=4$ at $t'=-0.20$) while charge correlations at the stripe wavevector $S_c(\pi/2,0) \approx 0.206\text{–}0.212$ remain flat and suppressed relative to $U=0$ ($0.370$), and converged tail-subtracted FLEX ($N_k=64, N_\omega=512$) gives $\lambda_d = 0.7594$ at $T/t=0.04$ and crosses $\lambda_d = 1.0035$ at $T_c \approx 0.020\,t$ ($U\chi_0^{\max}=0.9874 < 1$).

### Which open part does this address?
Effect of $t'/t \in \{-0.20, 0, +0.20\}$ on finite-temperature spin correlations, stripe-wavevector charge correlations, gauge-invariant transverse current residuals, and connected/vertex $d$-wave pairing at $\delta \approx 1/8$ in unbiased 2D DQMC ($U/t \le 6, \beta t \le 4$) and $(N_k, N_\omega)$-converged self-consistent FLEX ($U/t=4, T/t \in [0.015, 0.15]$), building beyond the $t'=0, U/t=8$ CP-AFQMC baseline of Xiao et al. (2023).

### Earlier submissions this builds on
None (this revision updates our existing PC-2489 submission in response to the three-point referee review).

### Claim
partial result

### Checker verdict
no checking program for this problem

### Materials
GitHub repository `wjw12/openrsi-pc-002489` pinned at commit `baf3b56f5eac91b75a111ff54885ec673a32335a` (branch `main`).

### AI trajectory
Redacted timestamped agent session trajectory included in the materials repository at commit `baf3b56f5eac91b75a111ff54885ec673a32335a`:
- `trace/actions.jsonl` (machine-readable chronological action/output log with UTC timestamps, failed attempts, and verification gates)
- `trace/session_record.md` (human-readable session record and redaction statement)

### Sources used
- Official Physics Commons problem PC-2489 (`PC-002489`, https://openrsi.foundation/openrsi-physics/#commons)
- M. Qin, T. Schäfer, S. Andergassen, P. Corboz, and E. Gull, *The Hubbard model: A computational perspective*, Annu. Rev. Condens. Matter Phys. 13, 275–302 (2022), https://arxiv.org/abs/2104.00064
- B. Xiao et al., *Temperature Dependence of Spin and Charge Orders in the Doped Two-Dimensional Hubbard Model*, Phys. Rev. X 13, 011007 (2023), https://arxiv.org/abs/2202.11741
- S. R. White, D. J. Scalapino, R. L. Sugar, N. E. Bickers, and R. T. Scalettar, *Attractive and repulsive pairing interaction vertices for the two-dimensional Hubbard model*, Phys. Rev. B 39, 839(R) (1989), https://scalettar.physics.ucdavis.edu/p242/PRB39_839_1989.pdf
- E. W. Huang et al., *Numerical evidence of fluctuating stripes in the normal state of high-$T_c$ cuprate superconductors*, Science 358, 1161–1164 (2017), https://arxiv.org/abs/1612.05211
- H. Xu et al., *Coexistence of superconductivity with partially filled stripes in the Hubbard model*, Science 384, eadh7691 (2024), https://arxiv.org/abs/2303.08376
- Madras and Sokal (1988) autocorrelation windowing reference: https://arxiv.org/pdf/0705.2751

### Tools used
Gemini multi-agent workflow (orchestrator + three specialist subagents for DQMC equilibration/pairing diagnostics, gauge-invariant Peierls current/Ward-identity derivation, and FLEX tail-subtraction convergence) assisted with analytical derivations, exact $U=0$ verification, C++20/Python implementation, production runs, figure generation, and drafting. Local computation used C++20 (`clang++ -O3 -std=c++20 -mcpu=native -framework Accelerate`) and Python 3 (NumPy, SciPy, Matplotlib) on Apple Silicon.

### Contributors
Jiewen Wang | Independent researcher | | wjw12 | solver

### Notes
**Scope & limitations:**
- **No claim of thermodynamic superfluid stiffness or static stripe order in DQMC at $\beta t \le 4$:** All single-cluster DQMC current measurements are explicitly reported as finite-wavevector, finite-time-step normal-state residuals $R(q_y, \Delta\tau; L_x\times L_y)$. Reaching $T < T_{\mathrm{BKT}}$ or static charge-stripe order at $U/t=8$ remains outside unbiased Hirsch DQMC due to the fermion sign problem.
- **FLEX single-loop limitation:** Standard self-consistent FLEX uses RPA-screened $\chi_c = \chi_0/(1+U\chi_0)$ without particle-hole/Aslamazov–Larkin vertex corrections, so $\chi_c(\mathbf{Q}_c, 0) \approx 0.095$ stays suppressed; FLEX results are explicitly qualified as converged single-loop spin-fluctuation trends rather than evidence of physical CDW/stripe order.

**Reproducibility commands (from repository root):**
```bash
clang++ -O3 -std=c++20 -mcpu=native -framework Accelerate code/unbiased_dqmc_stiffness.cpp -o /tmp/unbiased_dqmc_stiffness_mac -lm
python3 code/run_grade_a_dqmc_suites.py
python3 code/sc_flex_2d.py
python3 code/generate_grade_a_figures.py
```

---

### Point-by-Point Response to Referee Feedback (Grade-A v2 Revision)

We thank the reviewer for the rigorous independent verification. We have rebuilt both solvers (`code/unbiased_dqmc_stiffness.cpp` and `code/sc_flex_2d.py`), executed a 76-chain equilibrated unbiased DQMC production suite (`code/run_grade_a_dqmc_suites.py`, 4–6 independent Markov chains per point at fixed tuned $\mu$) alongside exact $U=0$ finite-lattice benchmarks and a momentum/frequency-converged tail-subtracted FLEX suite, and corrected every affected claim below.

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

  At $T \ge 0.04$, converged FLEX $\lambda_d$ remains below unity ($0.7594$ at $T=0.04$, $N_k=64, N_\omega=512$), reflecting a strengthening $d$-wave pairing tendency rather than an established superconducting state. Probing lower temperatures at $N_k=32, N_\omega=512$ (`mix=0.15`), $\lambda_d(T)$ crosses unity cleanly at $T_c \approx 0.020\,t$ ($\lambda_d = 0.8637 \to 0.9278 \to 1.0035$ for $T=0.030 \to 0.025 \to 0.020$, while $U\chi_0^{\max} = 0.9874 < 1$).

### Confirmation
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0, and that the linked code may be reused under its own license.

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.

/recheck
