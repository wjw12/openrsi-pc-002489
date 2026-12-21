# OpenRSI PC-002489: Finite-Temperature Competition Between Spin Fluctuations, Charge Correlations, and $d$-Wave Pairing in the Doped 2D Hubbard Model

Self-contained codebase, equilibrated multi-chain unbiased DQMC datasets, $(N_k, N_\omega)$-converged tail-subtracted FLEX datasets, 6-panel summary figure, redacted AI session trajectory, and research log for OpenRSI Physics Commons problem **PC-2489** (`PC-002489`).

![PC-002489 Grade-A Results](figures/pc2489_grade_a_results.png)

## Quick Reproducibility (macOS Apple Silicon)
```bash
clang++ -O3 -std=c++20 -mcpu=native -framework Accelerate code/unbiased_dqmc_stiffness.cpp -o /tmp/unbiased_dqmc_stiffness_mac -lm
python3 code/run_grade_a_dqmc_suites.py
python3 code/sc_flex_2d.py
python3 code/generate_grade_a_figures.py
```

## Contents
- `code/unbiased_dqmc_stiffness.cpp`: Unbiased Hirsch DQMC with gauge-invariant unwrapped-midpoint Peierls current operators (transverse $q_{y,1}, q_{y,2}$ + in-run longitudinal Ward identity $\langle -k_x\rangle - \Lambda_{xx}(2\pi/L_x, 0)$), paired spin-structure-factor differences $\Delta S$ with Madras–Sokal $\tau_{\mathrm{int}}$ and blocking curves, stripe charge correlations $S_c(\pi/2,0)$, and connected/long-distance $d$-wave pairing ($P_d^{\mathrm{vertex}}$, $P_d^{\mathrm{vertex}}(|\mathbf{r}|\ge 2,3)$, $\Delta\chi_d$, $\Gamma_d$).
- `code/run_grade_a_dqmc_suites.py`: 12-core parallel runner executing 6 exact $U=0$ benchmarks and 76 independent equilibrated Markov chains across 13 parameter points.
- `code/sc_flex_2d.py`: Analytical $G_0(\mathbf{k}, \tau)$ tail-subtracted 2D Matsubara FLEX + linearized $d$-wave Eliashberg solver with systematic $(N_k, N_\omega)$ convergence checks ($N_k \in \{32,64,128\}$, $N_\omega \in \{128,256,512,1024\}$) and low-$T$ $\lambda_d=1$ crossing probe.
- `data/grade_a_v2_dqmc_summary.json`, `data/sc_flex_convergence_study.json`, `data/sc_flex_converged_results.json`: Full verified Grade-A v2 JSON datasets.
- `figures/pc2489_grade_a_results.png`: 6-panel Grade-A summary figure.
- `trace/actions.jsonl` & `trace/session_record.md`: Redacted timestamped AI agent session trajectory (required for Grade-A review).
- `issue_draft.md`: Complete OpenRSI Physics Commons solution/recheck submission body (all required form fields + point-by-point referee response + `/recheck`).
- `log.md`: Chronological research log.

## Credit
Jiewen Wang | Independent researcher | | wjw12 | solver
