# OpenRSI PC-002489: Finite-Temperature Competition Between Stripe and Uniform Phases in the Doped 2D Hubbard Model

Self-contained codebase, raw Grade-A JSON datasets, 4-panel summary figure, and research log for OpenRSI Physics Commons problem **PC-002489** (unbiased 2D Hirsch DQMC with exact full connected+disconnected $\Lambda_{xx} \to \rho_s$ + self-consistent $64\times 64\times 128$ 2D Matsubara FLEX).

![PC-002489 Grade-A Results](figures/pc2489_grade_a_results.png)

## Quick Reproducibility (macOS Apple Silicon)
```bash
clang++ -O3 -std=c++20 -mcpu=native -framework Accelerate code/unbiased_dqmc_stiffness.cpp -o unbiased_dqmc_stiffness_mac -lm
./unbiased_dqmc_stiffness_mac --Lx 8 --Ly 6 --U 4.0 --tp -0.20 --n 0.875 --beta 3.0 --dtau 0.08 --warm 35 --meas 100 --seed 201 --out test.json
python3 code/sc_flex_2d.py
```

## Contents
- `code/unbiased_dqmc_stiffness.cpp`: 100% unbiased Hirsch DQMC ($\Delta\tau=0.08$, 8-group jackknife) measuring exact connected+disconnected $\Lambda_{xx}\to \rho_s$, $S_s(\mathbf{q})$, $S_c(\mathbf{q})$, and $P_d$.
- `code/sc_flex_2d.py`: Self-consistent 2D Matsubara FLEX + linearized $d$-wave Eliashberg solver with exact Dyson self-energy feedback and exact $\mu$ bisection.
- `data/`: All 18 unbiased DQMC JSON files + `unbiased_dqmc_summary.json` + `sc_flex_64x64_results.json`.
- `figures/pc2489_grade_a_results.png`: 4-panel summary figure.
- `log.md`: Full chronological research log.
- `issue_draft.md`: Submission draft for `OpenRSI-Foundation/physics-commons`.

## Credit
Jiewen Wang (`wjw12`, Independent researcher)
