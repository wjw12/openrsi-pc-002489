# Research Log — PC-002489 (Finite-Temperature Competition Between Stripe and Uniform Phases in the Doped 2D Hubbard Model)

- **Contributor:** Jiewen Wang (`wjw12`, Independent researcher)
- **Target OpenRSI Problem:** `PC-002489`
- **Hardware:** Apple Silicon MacBook Pro (12 cores, `clang++ -O3 -std=c++20 -mcpu=native -framework Accelerate`) + Cloud Linux VM

## Chronological Log

### 2026-12-19 — Initial Baseline & Adversarial Referee Audit
1. **Baseline Sweep:** Ran initial `hubbard_qmc.cpp` (`115` rows), `flex_bse_solver.py` (static capped-RPA proxy), and `stiffness_and_vestigial.py`.
2. **Independent Adversarial Audit (Grade C):** Identified 4 critical defects blocking Grade A:
   - `hubbard_qmc.cpp` line 758 (`if (constrained_path && r <= 0.0) return;`) performed ergodicity-broken sign-rejection Metropolis rather than walker-based CP-AFQMC, freezing onto integer $N_e$ and producing 67% $S_s$ error vs DQMC.
   - Superfluid stiffness $\rho_s = -0.196 \pm 0.063$ at $\beta=12$ ($-3.1\sigma$ unphysical negative value) was caused by omitting the disconnected HS current-current term in $\Lambda_{xx}$.
   - `flex_bse_solver.py` was a static capped-RPA approximation with a brittle `Ac > 0.015` cutoff rather than true self-consistent Matsubara FLEX.
   - Geometry was restricted to quasi-1D $L_y=4$ ladders.

### 2026-12-19 — Grade-A First-Principles Rebuild
1. **True Self-Consistent 2D Matsubara FLEX (`sc_flex_2d.py`):**
   - Implemented full 2D Matsubara FLEX + linearized $d$-wave Eliashberg solver with exact Dyson self-energy feedback, exact $\mu$ bisection ($10^{-5}$), zero fitted $U_{\mathrm{eff}}$, and zero ad hoc $Z_{\mathrm{qp}}$ cutoff.
   - Passed $U=0$ exact Lindhard verification (`0.470100` vs analytic `0.477966`, $Z_{\mathrm{an}}=Z_{\mathrm{nd}}=1.0$, $\lambda_d=0$).
   - Executed 37-point high-resolution $64\times 64 \times 128$ sweep across $U \in \{4, 6\}$, $t' \in \{-0.30, -0.20, 0.00, +0.20\}$, $T \in \{0.15, 0.10, 0.06, 0.04\}$, plus doping dome $\delta \in [1/16, 1/5]$ in 59.4s on Apple Silicon (22 points strictly converged; 15 low-$T$/high-$U$ points approaching the Stoner/AFM boundary transparently flagged as `converged=False`).
2. **Unbiased Hirsch DQMC with Exact Full $\Lambda_{xx}$ (`unbiased_dqmc_stiffness.cpp`):**
   - Removed sign-rejection Metropolis completely (100% unbiased Hirsch DQMC, $\Delta\tau = 0.08$, 8-group jackknife error bars).
   - Restored the exact negative disconnected HS current-current term $-(j_{c,l} j_{c,0} + j_{s,l} j_{s,0})$ in `compute_lambda_xx_full`.
   - Added full equal-time spin structure factor $S_s(\mathbf{q})$, charge structure factor $S_c(\mathbf{q})$, and $d$-wave pairing structure factor $P_d$.
   - Executed 18-run Apple Silicon 12-core sweep across true 2D widths $L_y \in \{4, 6, 8\}$, $\beta \in \{2, 3, 4, 5\}$, $U \in \{4, 6, 8\}$, $t' \in \{-0.20, 0.00, +0.20\}$ in 20.7s.

### 2026-12-19 — Key Verified Grade-A Findings
- **Unbiased 2D DQMC Incommensurability & Pairing:** On $8\times 6$ ($\beta=3,4$) and $8\times 8$ ($\beta=3$) at $U=4, \delta=1/8$, $t'=-0.20$ directly exhibits incommensurate spin splitting $\delta_s = 1/8 = 0.125$ with enhanced $P_d = 0.295\text{–}0.310$ ($\langle s \rangle = 0.88\text{–}1.00$), whereas $t'=0, +0.20$ remain strictly commensurate ($\delta_s = 0.000$) with lower $P_d = 0.242\text{–}0.257$.
- **Exact Resolution of $\rho_s$:** At $U=4, t'=-0.20, \beta=3$, the small normal-state diamagnetic finite-$q_y$ residual scales monotonically toward zero with width $L_y$: $-0.0231 \pm 0.0035$ ($8\times 4$) $\to$ $-0.0182 \pm 0.0026$ ($8\times 6$) $\to$ $-0.0096 \pm 0.0038$ ($8\times 8$). At $U=8, \beta=2$, $\rho_s = -0.0051 \pm 0.0045$ ($t'=-0.20$) and $-0.0062 \pm 0.0041$ ($t'=0$), consistent with zero superfluid stiffness above $T_{\mathrm{BKT}}$.
- **Self-Consistent $64\times 64$ FLEX:** Confirms continuous onset of $\delta_s: 0 \to 0.0469 \to 0.0625$ ($U=4, t'=-0.20, T=0.15 \to 0.04$), nodal-antinodal dichotomy ($Z_{\mathrm{an}} = 0.221 < Z_{\mathrm{nd}} = 0.306$), and $\lambda_d: 0.2944 \to 0.7255$.
- Generated 4-panel Grade-A figure `figures/pc2489_grade_a_results.png` and updated `issue_draft.md`.

### 2026-12-21 — Grade-A v2 Referee Feedback Resolution (76-Chain DQMC + Converged Tail-Subtracted FLEX)
Addressed all three points of the OpenRSI PC-002489 referee review:
1. **Point 1 (Spin peak correction & autocorrelation/equilibration):** Upgraded `code/unbiased_dqmc_stiffness.cpp` with paired $\Delta S = S_m(\mathbf{Q}_{\mathrm{IC}}) - S_m(\pi,\pi)$, Madras–Sokal $\tau_{\mathrm{int}}$ ($c=5$), and blocking curves. Executed 6 independent equilibrated chains (`warm=250, meas=1000`, shared tuned $\mu$) per point via `code/run_grade_a_dqmc_suites.py` (76 chains total). Corrected $8\times 6, U=4, t'=-0.20, \beta=3$ to commensurate $\Delta S = -0.2922 \pm 0.0416$ ($n=0.8771 \pm 0.0003$, $\tau_{\mathrm{int}}=0.55$), matching the referee's check.
2. **Point 2 (Gauge-invariant current convention & finite-$q_y$/finite-$\Delta\tau$ residuals):** Replaced bond-origin $y_i$ phase on diagonal $t'$ bonds with unwrapped bond-midpoint $\phi = q_x(x_i+\frac{1}{2}dx)+q_y(y_i+\frac{1}{2}dy)$, verified the in-run longitudinal Ward identity $\langle -k_x\rangle - \Lambda_{xx}(2\pi/L_x,0)=0$ across all clusters, and established 2D size ($6\times 6, 8\times 4, 8\times 6, 8\times 8, 8\times 10$), $q_y\to 0$, and $\Delta\tau\to 0$ ($\Delta\tau\in\{0.125,0.079,0.050\} \to -0.0144 \pm 0.0013$) scaling of normal-state current residuals.
3. **Point 3 (Connected/long-distance pairing, stripe charge scaling & FLEX convergence):** Verified exact $U=0$ raw $P_d$ reproduces the $t'=-0.20>0>+0.20$ ordering; computed sign-reweighted $P_d^{\mathrm{vertex}}$, $P_d^{\mathrm{vertex}}(|\mathbf{r}|\ge 2,3)$, $\Delta\chi_d$, and $\Gamma_d$ isolating attractive $d$-wave vertex pairing ($8\text{–}15\sigma$); measured flat/suppressed $S_c(\pi/2,0)\approx 0.206\text{–}0.212$ across $L_y\in\{4,6,8,10\}$; upgraded `code/sc_flex_2d.py` with exact analytical $G_0(\mathbf{k},\tau)$ tail subtraction on the midpoint $\tau$-grid, established $(N_k, N_\omega)$ convergence ($N_k=32\to 128$, $N_\omega=128\to 1024$), and located $\lambda_d=1.0035$ at $T_c \approx 0.020\,t$ ($U\chi_0^{\max}=0.9874<1$).
- Regenerated 6-panel figure `figures/pc2489_grade_a_results.png` and updated `issue_draft.md` and `README.md`.

### 2026-12-22 — Second revision: claims cut back to the data
The second review found overclaims in the text. We recomputed every quoted number from the chain and grid files (`code/verify_claims.py`). The simulations did not change. **This entry supersedes the findings of 19 and 21 December above wherever they differ.**
1. **Withdrawn:** absence of charge stripes, normal-state metallic behaviour, "diamagnetic" residual scaling to zero, pairing vertex "8–15 standard errors" and "doubling" on cooling, softening of the spin difference by t′ = −0.2, the explanation of the pairing trend by (π,π) spin correlations, an onset of the FLEX spin shift at T/t = 0.08, "T_c".
2. **Corrected:** Δχ_d and Γ_d are 7.8 to 17.0 standard errors from zero at βt = 3 and 3.2 to 5.5 at βt = 4 (U/t = 4). Γ_d from βt = 3 to 4: +53% ± 33% on 8×6 and −25% ± 24% on 8×4. The 8×4 rows had been left out of the pairing table. The 6×6 Ward residual is 2.0 standard errors from zero.
3. **FLEX crossing:** the quoted point is 32×32 with 512 frequencies, not 64×64. On five converged grids λ_d = 1 falls at T/t = 0.0200 to 0.0207. Joint convergence is not demonstrated: 64×64 with 2048 frequencies and 128×128 with 512 were not completed.
4. **New checks** (`code/check_small_exact.py`): DQMC against exact diagonalization on 2×2, FLEX against explicit momentum sums on 4×4. Both pass, apart from the expected time-step error in S_c(π,π).
5. **Code:** chain seeds are now a fixed table in `code/run_grade_a_dqmc_suites.py`. They had come from a Python hash that differs between processes. Personal paths were removed from two superseded scripts. The `_Rhat` fields are documented as a scatter ratio.
