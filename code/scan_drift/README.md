# Scanning-probe drift experiments

This directory contains the main paired reconstruction studies from the JMIV draft and the later experiments on scan order. It uses the TwIST solver and ray geometry in [XH201202](../XH201202). Run commands from `code/scan_drift` in a checkout of this repository.

| Study | Data | Calibration | Entry point |
| --- | --- | --- | --- |
| Main synthetic comparison | 256 × 256, 90 views, 374 positions | Nominal or cubic, fixed μ | [run_manuscript.m](run_manuscript.m) |
| Paunesku row 85 | 82 × 82, 48 measured angles, 82 positions | Per-view, cubic, endpoint, matched image weight | [run_row85.m](run_row85.m) |
| Adaptive calibration | 64 × 64, 24, 48 or 96 views, 100 positions | Nominal, cubic or image registration | [run_mu_grid.m](run_mu_grid.m) |
| Group count and refinement | Subsets of the same 64 × 64 scans | Vary temporal groups or refine a displacement surface | [run_group_count.m](run_group_count.m), [run_time_refinement.m](run_time_refinement.m), [run_ordered_rays.m](run_ordered_rays.m) |

The last two rows are exploratory. Their image resolution, drift fields and calibration rules differ from the manuscript comparison. This package covers the main comparisons and the recent scan-order study. The earlier sensitivity sweeps and network experiments remain outside this package.

## Setup

The local checks used MATLAB R2025a with Image Processing Toolbox, Python 3.12, NumPy 2.5.1, SciPy 1.18.0 and Matplotlib 3.11.1. Use the serial commands below to avoid requiring a parallel pool. Use a fresh MATLAB session for each command to keep the three projector implementations separate.

```sh
python3 -m pip install -r requirements.txt
python3 verify_manuscript.py
python3 verify_row85.py
python3 plot_manuscript.py
```

These commands check the archived synthetic arrays and the guarded error means, then plot the synthetic comparison. MATLAB reruns use the individual commands below. Generated files go under the ignored directory `single_image_smooth256/`, including the smaller studies for compatibility with the original scripts. Keep [fixtures](fixtures) and [reference](reference) unchanged. The grid drivers resume existing results by filename. Use an empty output directory after changing a solver or its settings.

## Main synthetic comparison

```sh
matlab -singleCompThread -batch "run_manuscript"
python3 verify_manuscript.py --rerun
python3 plot_manuscript.py --rerun
```

The four [input files](fixtures/manuscript) contain the original clean and noisy measurements, reference image, simulated offsets, and scalar simulation settings. Cases 334 and 434 are Phantom fields 3 and 4. Cases 344 and 444 are Brain fields 3 and 4. For one pair use `run_manuscript(334)` and `python3 verify_manuscript.py --rerun --ids 334`.

Each procedure adapts its own TV weight λ. The cubic fit uses a bound of four scan steps, quarter-step projection samples and a squared first-difference penalty with μ = 0.0003. Both procedures use the half-allowance discrepancy schedule, ten outer rounds and a final reconstruction at frozen positions. The checks compare both λ histories, the two final images and the fitted offsets with the archived outputs. PSNR uses the reference image peak. Within-scan RMSE removes each view's mean offset error.

| Mean over the four pairs | Nominal | Cubic |
| --- | ---: | ---: |
| PSNR (dB) | 19.449 | 19.881 |
| SSIM | 0.6940 | 0.7157 |
| Within-scan RMSE (steps) | 0.9640 | 0.9281 |

## Paunesku prediction study

[Per-fold errors](reference/row85/guarded.csv) and [means](reference/row85/means.csv) are included. The acquisition files, processed measurements and reconstructed experimental arrays stay outside the repository. For a local rerun set `ROW85_MAT` to the absolute path of the processed file `matlab_inputs_row85_roi_joint82_row80cal.mat`. Its inputs are `angles_deg` and six 48 × 82 matrices named `P_global`, `S_global`, `Ca_global`, `Ti_global`, `Fe_global` and `Zn_global`. The driver begins after vertical registration and projection prealignment using row 80.

```sh
matlab -singleCompThread -batch "run_row85(getenv('ROW85_MAT'))"
python3 verify_row85.py "$ROW85_MAT"
python3 plot_manuscript.py --row85
```

The all-data reconstruction is fold 0. Folds 1–3 each train on 64 positions and hold out six per view, with three guard positions on either side of each withheld block. Ca determines the geometry and TV weights. The other elements share them. The 0.012 discrepancy margin is a sensitivity setting. The verification script recomputes the relative prediction error on the held-out rays. This metric cannot establish ground-truth spatial resolution or position recovery.

## Adaptive calibration and scan order

For a short check, generate the inputs and run interleaved Phantom case 10 and sequential Brain case 125. The latter exercises all eight group counts and all twelve methods in the sequential comparison.

```sh
python3 prepare_mu_grid.py
matlab -singleCompThread -batch "run_mu_grid([125 10]); check_mu_grid_tv([125 10]); run_group_count(125); run_time_refinement(125,{'plain','split','smooth','both'}); run_ordered_rays(125)"
python3 verify_examples.py
```

The preparation script regenerates the two objects by block averaging and constructs smooth fields 5 and 6. It verifies them against [frozen inputs](fixtures/grid.npz) and uses the original double-precision arrays for fitting. Small numerical changes can alter which trial the adaptive cubic update accepts. Reference comparisons use absolute tolerance 1e-7 on the reported metrics. Different MATLAB versions and numerical libraries can affect individual trajectories.

The [264-scan design](reference/adaptive_grid/design.csv) varies drift bound, noise level, view count, object, field and acquisition order. It includes zero-drift and within-scan-only controls. The cubic solver adapts μ using a residual weighted by displacement sensitivity. Group registration updates μ using the deformation roughness. Each driver finishes with a reconstruction at fixed geometry. The separate common-weight check uses a fixed budget of 120 iterations.

The group sweep reuses 120 scans at 2% noise. Each group has a two-component 5 × 5 displacement grid, with zero mean across groups. The sequential refinement comparison uses 60 of these scans. Registration can split 3 → 6 → 12 groups with or without a temporal penalty. The ray model can refine 3 → 5 → 9 control nodes in acquisition time, scan position, or both. All variants preserve the original acquisition order.

To run the complete study, allow space for several GB of intermediate results.

```sh
python3 prepare_mu_grid.py
matlab -singleCompThread -batch "run_mu_grid; check_mu_grid_tv; sweep_group_count(1); run_time_refinement; run_ordered_rays"
python3 check_mu_grid.py
python3 analyze_mu_grid.py
python3 analyze_group_count.py
python3 analyze_time_refinement.py
python3 analyze_ordered_rays.py
python3 plot_group_count.py
python3 plot_time_refinement.py
```

The analysis scripts write tables under `single_image_smooth256/`. Compare them with the saved [adaptive](reference/adaptive_grid), [group-count](reference/group_count) and [sequential](reference/time_refinement) results. Runtime columns depend on the machine.

## Data attribution

The Brain test object adapts Aaron G. Filler's [MRI T2 Brain axial image](https://commons.wikimedia.org/wiki/File:MRI_T2_Brain_axial_image.jpg) by resizing and intensity normalization, with further averaging for the small grid. The source and adapted Brain image are available under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The Paunesku acquisition is described by Di et al., [Optimization-based simultaneous alignment and reconstruction in multi-element tomography](https://doi.org/10.1364/OL.44.004331), Optics Letters 44, 4331–4334 (2019).
