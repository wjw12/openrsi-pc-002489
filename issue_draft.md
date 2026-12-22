### Problem
[PC-2489 · Finite-temperature competition between stripe and uniform phases in the doped 2D Hubbard model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2489)

### Result
Finite-grid reference data for the doped Hubbard model near n = 0.875 with t'/t = −0.2, 0 and +0.2. Determinant quantum Monte Carlo (DQMC) on clusters of 6×4 to 8×10 sites, at U/t = 4 and temperatures T/t = 1/3 and 1/4 (plus one point at U/t = 6), finds the largest spin and charge structure factor at (π,π) on the momentum grid of every cluster. The d-wave pairing vertex is positive at every point. Its susceptibility measures Δχ_d and Γ_d are 7.8 to 17.0 standard errors from zero at βt = 3 and 3.2 to 5.5 at βt = 4 (U/t = 4). It is short-ranged, and its growth from βt = 3 to 4 is not established. The self-consistent fluctuation-exchange approximation (FLEX) at U/t = 4, t'/t = −0.2 has a pairing instability, λ_d = 1, at T/t ≈ 0.020 to 0.021 on the five grids we ran. We make no claim about stripe order or its absence, metallic behaviour, superfluid stiffness or a superconducting transition of the Hubbard model.

### Which open part does this address?
None of the open questions is settled. The submission adds checked high-temperature, finite-cluster data at t' ≠ 0 for spin, charge, current and d-wave pair correlations, and a FLEX pairing-instability estimate. At these temperatures commensurate spin correlations are the expected behaviour. [Xiao et al. (2023)](https://arxiv.org/abs/2202.11741) found the same at t' = 0, U/t = 8 before the modulated order sets in on cooling. We withdraw the earlier wording that our data go beyond that work.

### Earlier submissions this builds on
None. This is the second revision of our own PC-2489 submission.

### Claim
partial result

### Checker verdict
no checking program for this problem

### Materials
GitHub repository `wjw12/openrsi-pc-002489`, commit `@COMMIT@`: https://github.com/wjw12/openrsi-pc-002489/tree/@COMMIT@

`python3 code/verify_claims.py` recomputes the DQMC and FLEX numbers below from the per-chain and per-grid files in a few seconds. `python3 code/check_small_exact.py` compares both solvers with independent small-lattice calculations in under a minute.

### AI trajectory
In the materials at the same commit. This revision: [trace/revision2_session.txt](https://github.com/wjw12/openrsi-pc-002489/blob/@COMMIT@/trace/revision2_session.txt) is the redacted Claude Code session export, with original timestamps, tool calls and outputs, and with marked omissions (same events in `trace/revision2_session.jsonl`). Final wording edits made after 04:00 UTC on 22 December are not in it. First version and first revision: `trace/actions.jsonl` and `trace/session_record.md` are logs the agents wrote themselves, with failed attempts. They are not an original session export, and the entries of 19 December have rounded times.

### Sources used
- Physics Commons problem PC-2489, https://openrsi.foundation/openrsi-physics/#commons/p/PC-2489
- M. Qin, T. Schäfer, S. Andergassen, P. Corboz and E. Gull, *The Hubbard model: A computational perspective*, Annu. Rev. Condens. Matter Phys. 13, 275 (2022), https://arxiv.org/abs/2104.00064
- B. Xiao, Y.-Y. He, A. Georges and S. Zhang, *Temperature Dependence of Spin and Charge Orders in the Doped Two-Dimensional Hubbard Model*, Phys. Rev. X 13, 011007 (2023), https://arxiv.org/abs/2202.11741
- S. R. White, D. J. Scalapino, R. L. Sugar, N. E. Bickers and R. T. Scalettar, *Attractive and repulsive pairing interaction vertices for the two-dimensional Hubbard model*, Phys. Rev. B 39, 839(R) (1989), https://doi.org/10.1103/PhysRevB.39.839
- H. Xu et al., *Coexistence of superconductivity with partially filled stripes in the Hubbard model*, Science 384, eadh7691 (2024), https://arxiv.org/abs/2303.08376
- E. W. Huang et al., *Numerical evidence of fluctuating stripes in the normal state of high-Tc cuprate superconductors*, Science 358, 1161 (2017), https://arxiv.org/abs/1612.05211 (three-band model, background only)
- Y. Deng, T. M. Garoni, J. Machta, G. Ossola, M. Polin and A. D. Sokal, *Dynamic critical behavior of the Chayes-Machta-Swendsen-Wang algorithm*, Phys. Rev. Lett. 99, 055701 (2007), https://arxiv.org/abs/0705.2751 (uses the automatic windowing method for autocorrelation times and credits it to a 1988 paper by N. Madras and A. D. Sokal, which we did not open)

### Tools used
First version and first revision: Gemini multi-agent workflow (derivations, code, production runs, drafting). This revision: Claude Opus 5.6 in Claude Code (recomputation from the raw files, small-lattice checks, FLEX grid check, corrections, drafting). Software: C++20 with BLAS and LAPACK, Python 3 with NumPy, SciPy and Matplotlib.

### AI models and settings
First version and first revision: Gemini. This revision: Claude Opus 5.6.

### Harness
This revision: Claude Code.

### Contributors
Jiewen Wang | Independent researcher | | wjw12 | solver

### Notes

**Conventions.** Numbers in brackets are one standard error in the last digits. Each DQMC point has 6 independent chains (4 on 8×10) after 200 to 250 warm-up sweeps, 76 chains in all. The error is the larger of the 16-block jackknife error and the scatter of the chain means. The errors are statistical only. S_m uses m = n↑ − n↓. The target density is 0.875. The actual densities run from 0.8745 to 0.8821, so clusters and t' values are not compared at exactly equal density.

#### Response to the three points

**1. Stripes and metallic behaviour: restricted to what was measured.**

We withdraw "no charge-stripe order or enhancement" and "confirming normal-state metallic behavior". The data are these.

| t' = −0.2, U/t = 4, Δτ ≈ 0.08 | n | S_c(π/2,0) | S_c(π,π) | R(2π/L_y) | R(4π/L_y) |
|---|---:|---:|---:|---:|---:|
| 8×4, βt = 3 | 0.8772 | 0.2117(5) | 0.4402(10) | −0.0205(21) | −0.0609(18) |
| 8×6, βt = 3 | 0.8771 | 0.2086(5) | 0.4288(8) | −0.0133(11) | −0.0391(13) |
| 8×8, βt = 3 | 0.8821 | 0.2064(6) | 0.4261(13) | −0.0077(10) | −0.0241(10) |
| 8×10, βt = 3 | 0.8765 | 0.2066(7) | 0.4284(13) | −0.0089(13) | −0.0203(14) |
| 6×6, βt = 3 | 0.8817 | not on the grid | 0.4256(8) | −0.0256(11) | −0.0600(15) |
| 8×4, βt = 4 | 0.8806 | 0.2113(6) | 0.4516(12) | −0.0202(33) | −0.0573(44) |
| 8×6, βt = 4 | 0.8791 | 0.2099(11) | 0.4391(10) | −0.0195(34) | −0.0458(46) |

- *Charge.* S_c is an equal-time structure factor. At (π/2,0) it lies below its U = 0 value (0.370 on 8×6 and 8×8), and it falls by 2.5% (7.0 standard errors) from L_y = 4 to 8. We varied only L_y at L_x = 8. We measured no static charge susceptibility. At δ = 1/8, (π/2,0) is the wavevector of a half-filled stripe. A filled stripe, the pattern without t', has charge period 8 and wavevector (π/4,0), and the fillings of 0.6 to 0.8 reported with t' ([Xu et al.](https://arxiv.org/abs/2303.08376)) fall in between. We did not record S_c(π/4,0). These data cannot decide for or against stripes.
- *Currents.* R(q_y) = [⟨−k_x⟩ − Λ_xx(0,q_y)]/4 is a residual at finite wavevector and finite time step. We do not claim a limit q_y → 0. At the same q_y = π/3, going from L_x = 8 to 6 changes R by −0.0122(16), which is 7.9 standard errors. A line in q_y² through the four L_x = 8 clusters has intercept −0.0052(12), not zero. We have no transport criterion, so we say nothing about metallicity.

**2. Pairing significance and the change with temperature.**

| U/t = 4 | P_d vertex | P_d vertex, distance ≥ 3 | Δχ_d | Γ_d | Δχ_d, Γ_d in standard errors |
|---|---:|---:|---:|---:|---:|
| 8×6, t' = −0.2, βt = 3 | 0.0413(11) | 0.0011(3) | 0.0276(35) | 0.224(25) | 8.0, 8.9 |
| 8×6, t' = 0, βt = 3 | 0.0421(10) | 0.0005(2) | 0.0388(26) | 0.278(16) | 15.2, 17.0 |
| 8×6, t' = +0.2, βt = 3 | 0.0344(10) | 0.0013(2) | 0.0403(29) | 0.278(19) | 14.0, 15.0 |
| 8×8, t' = −0.2, βt = 3 | 0.0430(12) | 0.0004(1) | 0.0282(30) | 0.232(23) | 9.4, 10.0 |
| 8×8, t' = 0, βt = 3 | 0.0406(10) | 0.0005(2) | 0.0387(32) | 0.282(20) | 12.0, 13.9 |
| 8×4, t' = −0.2, βt = 3 | 0.0419(20) | 0.0002(3) | 0.0371(48) | 0.322(39) | 7.8, 8.3 |
| 6×6, t' = −0.2, βt = 3 | 0.0417(14) | 0.0013(2) | 0.0352(28) | 0.289(21) | 12.7, 14.1 |
| 8×10, t' = −0.2, βt = 3 | 0.0441(15) | 0.0007(2) | 0.0337(41) | 0.266(32) | 8.3, 8.4 |
| **8×6, t' = −0.2, βt = 4** | 0.0578(43) | 0.0046(16) | 0.0581(113) | 0.342(63) | **5.1, 5.5** |
| **8×4, t' = −0.2, βt = 4** | 0.0477(27) | 0.0000(10) | 0.0359(111) | 0.241(71) | **3.2, 3.4** |

The quoted "8 to 15 standard errors" was wrong. So was "doubling". From βt = 3 to 4 at t' = −0.2:

| | 8×6 | 8×4 |
|---|---:|---:|
| Γ_d | +53% ± 33% (1.7 standard errors) | −25% ± 24% (−1.0) |
| Δχ_d | +110% ± 49% (2.6) | −3% ± 32% (−0.1) |
| P_d vertex | +40% ± 11% (3.7) | +14% ± 8% (1.7) |

The previous pairing table left out the 8×4 rows, which do not show the growth in Γ_d and Δχ_d. We should have shown them. Only the equal-time vertex on 8×6 grows clearly. A general increase on cooling is not established. At U/t = 6 (6×4, βt = 3) Δχ_d = 0.032(8) and Γ_d = 0.62(14).

The vertex is positive but short-ranged. At βt = 3 the part at distance 3 or more is at most 4% of the total. This is not evidence of long-range pairing.

**3. The FLEX crossing.**

The crossing at T/t ≈ 0.020 came from a **32×32 grid with 512 frequencies**. The 64×64 runs with 512 frequencies stop at T/t = 0.04, where λ_d = 0.759. The title and the summary put it under the 64×64 grid. The 32×32 grid was named only further down.

We ran the same solver near the crossing on five grids (U/t = 4, t' = −0.2, n = 0.875). Every run in this table is flagged converged. The last column is a linear interpolation.

| Momentum grid | Frequencies | λ_d at T/t = 0.025 | λ_d at T/t = 0.020 | T/t where λ_d = 1 |
|---|---:|---:|---:|---:|
| 32×32 | 512 | 0.9278 | 1.0035 | 0.0202 |
| 32×32 | 1024 | 0.9315 | 1.0090 | 0.0206 |
| 32×32 | 2048 | 0.9325 | 1.0104 | 0.0207 |
| 64×64 | 512 | 0.9263 | 1.0003 | 0.0200 |
| 64×64 | 1024 | 0.9301 | 1.0057 | 0.0204 |

The crossing lies between 0.0200 and 0.0207. Going from 512 to 2048 frequencies raises it by 0.0004 on 32×32. Going from 32×32 to 64×64 changes it by −0.0002 at 512 frequencies. Our criterion, fixed before the run, also required 64×64 with 2048 frequencies and 128×128 with 512. Those two grids were not completed: the job was killed at its memory limit and we did not rerun it. Joint convergence is therefore not demonstrated. We quote the crossing as an approximate value and take this spread as its cutoff uncertainty.

λ_d = 1 is the pairing instability within FLEX. It is not a transition temperature of the Hubbard model: FLEX omits vertex corrections, and a two-dimensional system has no long-range superconducting order at T > 0.

Points flagged as not converged are now outside every quoted range. The converged ranges are T/t = 0.02 to 0.15 at t' = −0.2, 0.04 to 0.15 at t' = −0.3 and 0, and 0.10 to 0.15 at t' = +0.2. The points at T/t = 0.015 (t' = −0.2) and at 0.04 and 0.06 (t' = +0.2) are not converged and are not used.

#### Other errors we found while recomputing

1. *Ward identity.* We wrote that the longitudinal residual agrees with zero within 0.1 to 1.3 standard errors on every cluster. The 6×6 cluster is at 2.0. Over all 13 points χ² = 8.6, so the identity holds within the errors.
2. *Sign of the current residual.* We called the negative R diamagnetic. Negative R means the current response exceeds ⟨−k_x⟩, which is paramagnetic at that wavevector. On 8×6 at t' = +0.2, R(π/3) is 0.0002(9), consistent with zero.
3. *t' dependence of the spin difference.* We said t' = −0.2 softens ΔS relative to t' = 0. Along x the differences are 1.9 (8×6) and 1.1 (8×8) standard errors, and t' = +0.2 gives the same value as t' = −0.2. The claim is withdrawn.
4. *t' dependence of the vertex.* Δχ_d on 8×6 is larger at t' = 0 and +0.2 than at −0.2 by 2.6 and 2.8 standard errors, but the P_d vertex at +0.2 is smaller by 4.5. The order depends on the quantity. Our explanation by stronger (π,π) spin correlations fails at t' = +0.2, where S_m(π,π) is 1.506(30) against 1.501(40).
5. *Spin peaks.* "Strictly commensurate" was too strong. The maximum sits at (π,π) in all 76 chains, on a grid with spacing 0.125 reciprocal lattice units along x on the clusters of width 8 and 0.167 on those of width 6. A smaller shift, such as the 0.06 that FLEX gives at low temperature, cannot be seen on these clusters.
6. *R̂.* The column labelled R̂ was not the Gelman–Rubin statistic. It was the scatter of the chain means divided by the jackknife error. The usual R̂ for ΔS is at most 1.003 at every point. The ratio of 1.6 on 8×8, t' = 0 means the chains scatter more than their jackknife errors (p = 0.04). The quoted error uses that scatter.
7. *Time-step error.* On 8×6 a line in Δτ² moves S_c(π,π) by +0.007 and the P_d vertex by −0.003 (8%) from Δτ = 0.079 to 0. Both are larger than the statistical errors. The density also drifts from 0.8794 to 0.8753 across the three time steps.
8. *Imaginary-time integral.* χ_d uses a left-endpoint sum. At U = 0 this overestimates χ_d by 0.9 to 2.8%. Δχ_d is unaffected because the shift cancels in the difference. We estimate by hand, not in the script, that Γ_d is 3 to 7% too low.
9. *FLEX spin shift.* The onset temperature 0.08 was never computed. On 64×64, δ_s is 0 at T/t = 0.10 and 0.043 at 0.06. It is not converged in momentum: 32×32 gives 0.034 at 0.06. The errors quoted for the U = 0 check with 512 and 1024 frequencies were smaller than the rounding of the stored values. The check supports agreement to 0.02%.
10. *Reference.* The link given for Madras and Sokal pointed to the paper by Deng et al. The source list now names it correctly.
11. *Reproducibility.* The chain seeds depended on a Python hash that changes between runs. The published seeds are now fixed in the run script.

#### Spin check from the first review

8×6, U/t = 4, t' = −0.2, βt = 3: S_m(3π/4,π) − S_m(π,π) = −0.292(42) from 6 chains, all negative. The two longer chains of the review gave −0.396(54) and −0.242(52). The blocking error is flat (0.032, 0.032, 0.031, 0.030, 0.031, 0.029 for blocks of 1 to 32 samples). The autocorrelation time is 0.55 samples on average, 0.67 at most, with one sample every 2 sweeps and 0.5 meaning uncorrelated. The chain files record autocorrelation times only for spin and density. For pairing and currents the check is the scatter between chains, which the quoted errors include.

#### Checks of the solvers

- DQMC against exact diagonalization on the 2×2 torus at U/t = 4, t' = −0.2, βt = 3: density, kinetic energy, S_m(π,π), P_d and χ_d agree within 1.5 standard errors at both time steps. The longitudinal current correlator agrees within 2.1. S_c(π,π) is low by 0.012(3) at Δτ = 0.079 and by 0.002(1) at 0.040, as expected for a time-step error.
- FLEX against explicit momentum sums on a 4×4 grid (U/t = 4, T/t = 0.2): λ_d = 0.22014 from both.

#### Reproduce
```bash
python3 code/verify_claims.py       # DQMC and FLEX numbers above, a few seconds
python3 code/check_small_exact.py   # small-lattice checks, under a minute
python3 code/flex_crossing_check.py # FLEX grids near the crossing: computes the four points still missing, 1 to 2 hours on one core and more than 2 GB
```
The full DQMC and FLEX runs are described in `README.md`.

### Confirmation
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
