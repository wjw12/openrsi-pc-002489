# PC-2489: spin, charge, current and d-wave pair correlations of the doped 2D Hubbard model on finite grids

Materials for the Physics Commons problem PC-2489 (`PC-002489`), "Finite-temperature competition between stripe and uniform phases in the doped 2D Hubbard model".

**What is here.** Determinant quantum Monte Carlo (DQMC) on 6×4 to 8×10 clusters near n = 0.875 at βt = 3 and 4, and the self-consistent fluctuation-exchange approximation (FLEX) at U/t = 4. All results are finite-grid measurements or one approximation. They do not decide stripe order, metallic behaviour, superfluid stiffness or a superconducting transition.

![Results](figures/pc2489_grade_a_results.png)

## Results

Numbers in brackets are one standard error in the last digits, statistical only.

- **Spin.** S_m is largest at (π,π) in all 76 chains. On 8×6 (U/t = 4, t' = −0.2, βt = 3) S_m(3π/4,π) − S_m(π,π) = −0.292(42). The grid spacing along x is 0.125 reciprocal lattice units on the clusters of width 8, so a smaller shift cannot be seen. An earlier claim of an incommensurate peak is retracted.
- **Charge.** At U/t = 4, t' = −0.2, βt = 3 the equal-time S_c(π/2,0) is 0.206 to 0.212 on 8×4 to 8×10, below its U = 0 value of 0.370. S_c is largest at (π,π). S_c(π/4,0) and static susceptibilities were not recorded.
- **Currents.** R(q_y) = [⟨−k_x⟩ − Λ_xx(0,q_y)]/4 is a residual at finite wavevector and time step. At q_y = π/3 it is −0.0133(11) on 8×6 and −0.0256(11) on 6×6, so the size dependence in x is large. The longitudinal Ward residual is within 0.0 to 2.0 standard errors of zero at the 13 points (χ² = 8.6).
- **Pairing.** The d-wave vertex is positive at every point. Δχ_d and Γ_d are 7.8 to 17.0 standard errors from zero at βt = 3 and 3.2 to 5.5 at βt = 4 (U/t = 4). From βt = 3 to 4, Γ_d changes by +53% ± 33% on 8×6 and by −25% ± 24% on 8×4. No general growth is established. The vertex is short-ranged.
- **FLEX.** At U/t = 4, t' = −0.2, n = 0.875 the pairing eigenvalue λ_d reaches 1 at T/t = 0.0200 to 0.0207, depending on the grid (five grids, `data/flex_crossing_check.json`). The point first quoted, 0.020, is from 32×32 with 512 frequencies. Joint convergence is not demonstrated: 64×64 with 2048 frequencies and 128×128 with 512 were not completed. This is an instability within the FLEX approximation, not a transition temperature of the Hubbard model.

## Check it

```bash
python3 code/verify_claims.py       # recomputes every DQMC and FLEX number from the raw files, a few seconds
python3 code/check_small_exact.py   # both solvers against independent small-lattice results, under a minute
python3 code/flex_crossing_check.py # FLEX grids near the crossing: computes the four points still missing, 1 to 2 hours on one core and more than 2 GB
```
They need NumPy and SciPy. `data/verify_claims.txt` holds the output of the first script.

## Rerun it

```bash
# macOS
clang++ -O3 -std=c++20 -mcpu=native -framework Accelerate code/unbiased_dqmc_stiffness.cpp -o /tmp/unbiased_dqmc_stiffness_mac -lm
# Linux
g++ -O3 -std=c++20 -march=native code/unbiased_dqmc_stiffness.cpp -o /tmp/unbiased_dqmc_stiffness_mac -llapack -lblas

python3 code/run_grade_a_dqmc_suites.py   # 6 runs at U = 0 and 76 chains at 13 points
python3 code/sc_flex_2d.py
python3 code/generate_grade_a_figures.py
```
Another compiler or library gives other random configurations and agrees only within errors.

## Known limits

- Densities are tuned to 0.875 but come out between 0.8745 and 0.8821. Clusters and t' values are not compared at exactly equal density.
- Quoted DQMC values use Δτ ≈ 0.08. On 8×6 a fit in Δτ² moves S_c(π,π) by +0.007 and the P_d vertex by −0.003.
- χ_d uses a left-endpoint sum in imaginary time. It is 0.9 to 2.8% too high at U = 0. Δχ_d is unaffected and Γ_d is an estimated 3 to 7% too low.
- The chain files store means, 16-block jackknife errors, a blocking curve and autocorrelation times for spin and density. They do not store time series. For pairing and currents the only check on autocorrelation is the scatter between chains, which the errors include.
- In `data/grade_a_v2_dqmc_summary.json` the fields ending in `_Rhat` are not the Gelman–Rubin statistic. They are the scatter of the chain means divided by the jackknife error, with a floor of 1.
- FLEX points with `converged: false` are not used: t' = −0.2 at T/t = 0.015, and t' = +0.2 at T/t = 0.04 and 0.06.
- FLEX δ_s is not converged in momentum. At T/t = 0.06 it is 0.034 on 32×32 and 0.043 on 64×64.

## Files

- `code/unbiased_dqmc_stiffness.cpp`, `code/run_grade_a_dqmc_suites.py`: DQMC solver and driver. `data/grade_a_v2/`: one file per chain. `data/grade_a_v2_dqmc_summary.json`: averages.
- `code/sc_flex_2d.py`: FLEX and the linearized gap equation. `data/sc_flex_converged_results.json`, `data/sc_flex_convergence_study.json`, `data/flex_crossing_check.json`: results with grid and convergence flag for each point.
- `code/verify_claims.py`, `code/check_small_exact.py`, `code/flex_crossing_check.py`: checks. `data/check_2x2/`: DQMC runs used in the 2×2 check.
- `issue_draft.md`: text of the submission. `log.md`: research log. `trace/`: redacted record of the AI sessions.
- Superseded, kept for the record, not used in any result: `data/dqmc_*.json`, `data/unbiased_dqmc_summary.json` (short single chains, source of the retracted incommensurate peak), `data/sc_flex_64x64_results.json` (128 frequencies without tail correction), `code/run_pc2489_mac_grade_a.py`, `code/run_wave2_mac_grade_a.py`.

## Credit
Jiewen Wang | Independent researcher | | wjw12 | solver
