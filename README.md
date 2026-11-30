# SSbD-guided MPC tuning for continuous silver nanoparticle synthesis

Code and data accompanying the article

> G. Mikedakis, A. Nikolakopoulos, H. Sarimveis, **"Model Predictive Control tuning guided by Safe and Sustainable by Design criteria in continuous silver nanoparticle synthesis: Evolutionary versus Bayesian multi-objective optimization"**, *Computers & Chemical Engineering* (submitted). DOI: _to be added_

School of Chemical Engineering, National Technical University of Athens (NTUA). Archived on Zenodo: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24593020.svg)](https://doi.org/10.5281/zenodo.24593020)

The code tunes the seven weights `x = [q1, r1, ..., r6]` of a dynamic matrix controller (DMC) that regulates the mean particle diameter of a five-reactor continuous AgNP platform. Each tuning is scored by a 24 h closed-loop simulation with three SSbD indicators: indirect CO2 emission deviation (f1), E-factor (f2) and off-specification product (f3, "Lost Product" in the code). TS-EMO and NSGA-II are compared on the two-objective (f1, f2) and three-objective (f1, f2, f3) problems.

## Contents

**`code/`**

| File | Purpose |
|---|---|
| `MoM_Model.m`, `DMC.m`, `Closed_Loop.slx`, `sim_data.mat` | Plant model (method of moments), DMC and closed-loop Simulink model |
| `objective_evaluation.m` | Function that evaluates the three objectives f1, f2, f3 for one DMC tuning by simulating the 24 h closed-loop scenario; called by NSGA-II and TS-EMO |
| `s00_single_Q_R_run.m`, `post_sim_visual.m` | Runs and plots one tuning (e.g. the baseline or a selected tuning, Section 4.4) |
| `NSGAII_Main_2D.m`, `NSGAII_Main_Continue_2D.m` | NSGA-II (`gamultiobj`), two objectives: start / resume |
| `TSEMO_Main_2D.m`, `TSEMO_Main_Continue_2D.m` | TS-EMO, two objectives: start / resume |
| `NSGAII_Main_3D.m`, `NSGAII_Main_Continue_3D.m` | NSGA-II, three objectives: start / resume |
| `TSEMO_Main_3D.m`, `TSEMO_Main_Continue_3D.m` | TS-EMO, three objectives: start / resume |
| `Algorithm_Comparison_2D_NSGAII_vs_TSEMO_publish_ready.m` | Two-objective benchmark (Section 4.1) |
| `Algorithm_Comparison_3D_TSEMO_vs_NSGAII_publish_ready.m` | Three-objective benchmark, consolidated front, admissibility screen, TOPSIS (Sections 4.1–4.3) |

**`data/`**

| File | Content |
|---|---|
| `dataset_raw.xlsx` | Historical database of 4604 closed-loop simulations; source of the Kennard–Stone initial designs (Section 3.5) |
| `baseline.xlsx` | Trial-and-error baseline tuning and its objective values |
| `NSGAII_Streaming_Evaluations_2D_v5.xlsx`, `TSEMO_Streaming_Evaluations_2D_v6.xlsx` | All designs evaluated in the two-objective runs (weights, objectives, timing) |
| `NSGAII_Streaming_Evaluations_3D_v1.xlsx`, `TSEMO_Streaming_Evaluations_3D_v8.xlsx` | All designs evaluated in the three-objective runs |
| `*_Log_*.txt` | Console logs of the successive restarts of each run; the comparison scripts read the wall-clock times from them |

**`results/admissible_tunings.xlsx`**: the 140 admissible designs of the consolidated three-objective front with their objective values (Section 4.3 and Supplementary Information).

## Requirements

- MATLAB and Simulink (tested with MATLAB R2026a)
- Global Optimization Toolbox (`gamultiobj`), Parallel Computing Toolbox (parallel simulations), Statistics and Machine Learning Toolbox
- [CasADi](https://web.casadi.org/get/) with IPOPT, for `DMC.m`
- [TS-EMO v4](https://github.com/Eric-Bradford/TS-EMO) (Bradford et al., 2018), not redistributed here. It is needed by the TS-EMO drivers and by the comparison scripts (`paretofront`, hypervolume).

## How to run

Start MATLAB in the repository root and run `setup_paths`. It adds `code/` and TS-EMO to the path (edit `tsemo_dir` if TS-EMO is not in a sibling folder `../TS-EMO`) and makes `data/` the current folder, because the scripts read and write their files there.

1. **Reproduce the benchmark tables and figures (minutes, no Simulink needed).** Run `Algorithm_Comparison_2D_NSGAII_vs_TSEMO_publish_ready` and `Algorithm_Comparison_3D_TSEMO_vs_NSGAII_publish_ready`. Each creates a time-stamped `Results_...` folder with the hypervolume and timing figures, the milestone and dominance tables, the consolidated front, the admissible set and the TOPSIS rankings.
2. **Simulate one tuning.** Run `s00_single_Q_R_run`; the tuning is set at the top of the script.
3. **Re-run the optimizations (several days each).** `NSGAII_Main_2D`, `TSEMO_Main_2D`, `NSGAII_Main_3D` and `TSEMO_Main_3D` start a run from the Kennard–Stone seed. The `*_Continue_*` scripts resume a run from its streaming file and append to it, so work on a copy of `data/` if you want to keep the published evaluations unchanged.

The historical database was generated with random, Latin hypercube and Sobol sampling scripts that are not needed to reproduce the results; they are available from the authors on request.

## Licence

- **Plant model and controller** (`MoM_Model.m`, `DMC.m`, `sim_data.mat`, `Closed_Loop.slx`) originate from Kardamaki et al. (2025) and are distributed under the **Creative Commons Attribution-NonCommercial-ShareAlike 4.0** licence (`LICENSE-CC-BY-NC-SA.txt`), including any modifications made here.
- **TS-EMO** is © 2017 E. Bradford, A. M. Schweidtmann and A. Lapkin under the **BSD 2-Clause** licence; the hypervolume helper functions in the TS-EMO driver and comparison scripts are adapted from it and remain under that licence.
- **All other code and data** are © 2026 G. Mikedakis under the **MIT** licence (`LICENSE`).

## Citation

Please cite the article above (metadata in `CITATION.cff`). If you use the plant model or the DMC, please also cite Kardamaki et al. (2025); if you use TS-EMO, Bradford et al. (2018).

- Kardamaki, A., Nikolakopoulos, A., Kavousanakis, M., et al., 2025. The SABYDOMA Safety by Process Control framework for the production of functional, safe and sustainable nanomaterials. *Computers & Chemical Engineering* 199, 109113. https://doi.org/10.1016/j.compchemeng.2025.109113
- Bradford, E., Schweidtmann, A.M., Lapkin, A., 2018. Efficient multiobjective optimization employing Gaussian processes, spectral sampling and a genetic algorithm. *Journal of Global Optimization* 71, 407–438. https://doi.org/10.1007/s10898-018-0609-2

## Contact

Georgios Mikedakis (first author); corresponding author: Haralambos Sarimveis (hsarimv@mail.ntua.gr).
