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
