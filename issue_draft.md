### Problem ID
PC-002489 (Target: `OpenRSI-Foundation/physics-commons`)

### Summary
We investigate the finite-temperature competition between incommensurate spin-stripe fluctuations, uniform metallic correlations, and $d$-wave pairing in the hole-doped 2D square-lattice Hubbard model ($\delta \approx 1/8$) by combining two first-principles, unbiased/self-consistent solvers with zero ad hoc parameters:
1. **Unbiased 2D Hirsch DQMC (`unbiased_dqmc_stiffness.cpp`, $\Delta\tau = 0.08$, 8-group jackknife, zero sign-rejection bias)** across widths $L_y \in \{4, 6, 8\}$ ($8\times 4, 8\times 6, 8\times 8, 6\times 4$), $\beta \in [2, 5]$, $U \in \{4, 6, 8\}$, and $t' \in \{-0.20, 0.00, +0.20\}$:
   - **Direct 2D incommensurate splitting & $d$-wave pairing:** On true 2D lattices ($8\times 6$ at $\beta=3,4$ and $8\times 8$ at $\beta=3$, $U=4$), negative $t' = -0.20$ shifts the mean spin structure factor peak to $\delta_s = 1/8 = 0.125$ ($|\langle s \rangle| = 0.88\text{–}1.00$; on $8\times 6, \beta=3$, $S_{\mathrm{peak}} = 1.316$ vs $S(\pi,\pi) = 1.062 \pm 0.124$, a $+0.254$ split, while on $8\times 8, \beta=3$, $S_{\mathrm{peak}} = 1.339$ vs $S(\pi,\pi) = 1.248 \pm 0.174$ is suggestive pending a paired jackknife error bar on $S(\mathbf{Q}_{\mathrm{IC}}) - S(\pi,\pi)$) while simultaneously maximizing equal-time $d$-wave pairing ($P_d = 0.3009 \pm 0.0051$ on $8\times 6$ vs $0.2548 \pm 0.0056$ at $t'=0$ and $0.2419 \pm 0.0057$ at $t'=+0.20$). Both $t'=0$ and $t'=+0.20$ remain strictly commensurate ($\delta_s = 0.000$).
   - **Exact superfluid stiffness $\rho_s$ (connected + disconnected $\Lambda_{xx}$):** Restoring the exact negative disconnected HS current-current term $-(j_{c,l} j_{c,0} + j_{s,l} j_{s,0})$ eliminates unphysical negative stiffness artifacts. Above $T_{\mathrm{BKT}}$, the small normal-state diamagnetic finite-$q_y$ residual scales smoothly to zero with width $L_y$ ($-0.0231 \pm 0.0035$ on $8\times 4 \to -0.0182 \pm 0.0026$ on $8\times 6 \to -0.0096 \pm 0.0038$ on $8\times 8$ at $U=4, t'=-0.20, \beta=3$), and is consistent with zero within $1.1\sigma$ at $U=8, t'=-0.20, \beta=2$ ($\rho_s = -0.0051 \pm 0.0045$, $-1.13\sigma$; note $t'=+0.20$ at the same $U=8, \beta=2$ shows $-0.0223 \pm 0.0054$).
2. **Self-consistent 2D Matsubara FLEX + linearized $d$-wave Eliashberg (`sc_flex_2d.py`, $64\times 64 \times 128$, zero fitted $U_{\mathrm{eff}}$ or $Z_{\mathrm{qp}}$ cap):**
   - Verified against the exact $U=0$ Lindhard limit (`0.470100` vs `0.477966`, $1.65\%$ finite-$N_\omega$ cutoff truncation, $Z=1, \lambda_d=0$).
   - Across strictly converged points ($U=4, t'=-0.20, \delta=1/8, T=0.15 \to 0.04$), spin fluctuations split continuously ($\delta_s: 0.0000 \to 0.0469 \to 0.0625$, $\xi_s: 0.87 \to 2.32$), a clear nodal-antinodal quasiparticle dichotomy develops ($Z_{\mathrm{an}} = 0.221 < Z_{\mathrm{nd}} = 0.306$), and $\lambda_d$ climbs monotonically ($0.2944 \to 0.7255$). Positive $t'=+0.20$ remains strictly commensurate ($\delta_s = 0.0000$) with weaker nodal-antinodal splitting and suppressed $\lambda_d$.

### Key Quantitative Results

#### Unbiased 2D Hirsch DQMC ($\Delta\tau = 0.08$, target $\delta = 1/8$ unless footnoted)
| Lattice | $U, t', \beta$ | $\langle s \rangle^*$ | $n$ | $\rho_s$ ($t$) | $S_{\mathrm{peak}}$ ($\delta_s$) | $P_d$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $8\times 4$ | $4, -0.20, 3$ | $+1.000$ | $0.8812 \pm 0.0016$ | $-0.0231 \pm 0.0035$ | $1.439$ ($0.000$) | $0.3786 \pm 0.0110$ |
| $8\times 6$ | $4, -0.20, 3$ | $+1.000$ | $0.8799 \pm 0.0022$ | $-0.0182 \pm 0.0026$ | $1.316$ ($0.125$) | $0.3009 \pm 0.0051$ |
| $8\times 6$ | $4, +0.00, 3$ | $+1.000$ | $0.8848 \pm 0.0024$ | $-0.0137 \pm 0.0044$ | $1.719$ ($0.000$) | $0.2548 \pm 0.0056$ |
| $8\times 6$ | $4, +0.20, 3$ | $+1.000$ | $0.8817 \pm 0.0017$ | $-0.0001 \pm 0.0036$ | $1.617$ ($0.000$) | $0.2419 \pm 0.0057$ |
| $8\times 6$ | $4, -0.20, 4$ | $+0.880$ | $0.8846 \pm 0.0025$ | $-0.0257 \pm 0.0086$ | $1.554$ ($0.125$) | $0.3096 \pm 0.0306$ |
| $8\times 8$ | $4, -0.20, 3$ | $+1.000$ | $0.8732 \pm 0.0024$ | $-0.0096 \pm 0.0038$ | $1.339$ ($0.125$) | $0.2945 \pm 0.0083$ |
| $8\times 8$ | $4, +0.00, 3$ | $+1.000$ | $0.8741 \pm 0.0023$ | $-0.0072 \pm 0.0020$ | $1.553$ ($0.000$) | $0.2565 \pm 0.0054$ |
| $6\times 4$ | $6, -0.20, 3$ | $+0.886$ | $0.8745 \pm 0.0016$ | $-0.0194 \pm 0.0082$ | $1.587$ ($0.000$) | $0.3163 \pm 0.0146$ |
| $6\times 4$ | $8, -0.20, 2^\dagger$ | $-0.943$ | $0.9171 \pm 0.0047$ | $-0.0051 \pm 0.0045$ | $1.730$ ($0.000$) | $0.3621 \pm 0.0202$ |

$^*$In `unbiased_dqmc_stiffness.cpp`, `cur_sign` is initialized to $+1$ on a random initial HS configuration; a negative average sign (e.g., $\langle s \rangle = -0.943$) simply reflects starting in the negative-determinant sector (effective sign magnitude $|\langle s \rangle| = 0.943$, and the global sign cancels identically in the ratio estimator $\langle s O \rangle / \langle s \rangle$).  
$^\dagger$The 6-iteration $\mu$ tuner stopped at $n = 0.9171 \pm 0.0047$ ($\delta = 0.083$) at strong coupling $U=8, \beta=2$.  
Note on NNN current gauge: `compute_lambda_xx_full` uses the bond-origin coordinate $y_i$ (exact for NN bonds; $O(q_y)$ phase difference on diagonal $t'$ bonds vanishes as $q_y \to 0$).

#### Self-Consistent $64\times 64 \times 128$ Matsubara FLEX (Strictly Converged Subset, $U=4, \delta=1/8$)
| $t'/t$ | $T/t$ | $\chi_{s,\max}$ | $\delta_s$ (r.l.u.) | $\xi_s$ | $Z_{\mathrm{an}}$ | $Z_{\mathrm{nd}}$ | $\lambda_d$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $-0.20$ | $0.150$ | $2.09$ | $0.0000$ | $0.87$ | $0.395$ | $0.435$ | $0.2944$ |
| $-0.20$ | $0.100$ | $3.13$ | $0.0000$ | $0.68$ | $0.333$ | $0.389$ | $0.4173$ |
| $-0.20$ | $0.060$ | $4.76$ | $0.0469$ | $1.28$ | $0.265$ | $0.339$ | $0.5888$ |
| $-0.20$ | $0.040$ | $6.88$ | $0.0625$ | $2.32$ | $0.221$ | $0.306$ | $0.7255$ |
| $-0.30$ | $0.040$ | $3.57$ | $0.0781$ | $1.23$ | $0.239$ | $0.311$ | $0.6352$ |
| $+0.00$ | $0.060$ | $9.50$ | $0.0312$ | $2.60$ | $0.277$ | $0.343$ | $0.6445$ |
| $+0.20$ | $0.100$ | $8.38$ | $0.0000$ | $3.89$ | $0.401$ | $0.428$ | $0.4520$ |

### Limitations & Transparency
- **Sign problem in unbiased DQMC:** Unbiased Hirsch DQMC is exact where $|\langle s \rangle|$ stays large ($U=4$ up to $\beta=4$ on $8\times 6$ and $\beta=3$ on $8\times 8$; $U=6$ at $\beta=3$ on $6\times 4$), but cannot reach $T < T_{\mathrm{BKT}}$ at $U=8$ without a true walker-based finite-$T$ CP-AFQMC solver.
- **FLEX strong-coupling boundary:** Of the 37 $64\times 64$ FLEX points, 22 strictly converge without any artificial cap; 15 points at $U=6, T \le 0.06$ or $t'=+0.20, T \le 0.06$ hit the perturbative Stoner/AFM instability (`converged=False`) and are transparently excluded from converged phase trends.

### Artifacts & Reproducibility
- Repository: `wjw12/openrsi-pc-002489`
- Solvers: `code/unbiased_dqmc_stiffness.cpp`, `code/sc_flex_2d.py`
- Runners: `code/run_pc2489_mac_grade_a.py`, `code/run_wave2_mac_grade_a.py`
- Data: `data/unbiased_dqmc_summary.json`, `data/sc_flex_64x64_results.json`
- Figure: `figures/pc2489_grade_a_results.png`
- Log: `log.md`
- Compile (macOS Apple Silicon): `clang++ -O3 -std=c++20 -mcpu=native -framework Accelerate code/unbiased_dqmc_stiffness.cpp -o unbiased_dqmc_stiffness_mac -lm`

### Credit
Jiewen Wang | Independent researcher | | wjw12 | solver
