# Tomography calibration and reconstruction

Start with [the scan-drift experiments](code/scan_drift/README.md) for the manuscript comparisons. The multilevel studies in [Tomo_MAGMA](Tomo_MAGMA) investigate a separate question about accelerating image reconstruction.

| Directory | Contents |
| --- | --- |
| [code/scan_drift](code/scan_drift) | Cubic position calibration, adaptive TV, registration, acquisition order, synthetic fixtures and reference scores |
| [code/XH201202](code/XH201202) | Tomography projector, TwIST library and original experiments |
| [Tomo_MAGMA](Tomo_MAGMA) | Four MAGMA variants, MR-FISTA, shared restriction and prolongation operators, and [the original findings](Tomo_MAGMA/STATUS_AND_FINDINGS_for_Wendy.txt) |
| [writing/ref](writing/ref) | Earlier ICIP paper |

## Check the manuscript results

From the repository root, use a Python environment with the [listed dependencies](code/scan_drift/requirements.txt).

```sh
cd code/scan_drift
python3 verify_manuscript.py
python3 verify_row85.py
```

These commands check the saved synthetic reconstructions and the reported Paunesku prediction errors. The [reproduction guide](code/scan_drift/README.md) covers MATLAB reruns and the input format for locally held experimental data.

## Run the multilevel comparisons

Start MATLAB at the repository root with Image Processing Toolbox available. Run one command at a time. The drivers display figures and return the view count and final PSNR values.

```matlab
original = run_multilevel('smoothing');
moreViews = run_multilevel('smoothing', 50);
mr = run_multilevel('mr_fista');
```

The smoothing driver defaults to the 25-view configuration from `master`. The 50-view setting preserves the configuration from `main`. MR-FISTA uses 50 views. Each comparison includes FISTA and AGM. All three methods in the MR-FISTA driver have a cap of 200 fine-grid iterations. Coarse solves have an additional cost, so these counts do not imply equal work.

Use [the launcher](run_multilevel.m) from the root. Adding the entire repository to the MATLAB path can select an incompatible projector or objective function. The launcher selects the appropriate variant, reuses the smoothing directory's FISTA and AGM helpers, and restores the previous path and random-number state on exit.

**Known MR-FISTA issue.** In the 50-view Phantom run with MATLAB R2025a, the solver skipped coarse corrections that failed its descent test. After 200 iterations it returned the all-zero starting image (12.20 dB). The driver now warns when the output equals the initial image. This experiment needs further investigation before its output can serve as a reconstruction baseline.

The integration preserves the MR-FISTA solver equations. It fixes the comparison scripts’ iteration budget, AGM call and plot limits. The archived [multilevel findings](Tomo_MAGMA/STATUS_AND_FINDINGS_for_Wendy.txt) explain the limitations of those experiments. The other MAGMA variants are retained in their original directories for reference.

## Repository history

The integration uses the original directory structure of `master` and the [scan-drift package](code/scan_drift) from `codex/scan-drift`. The matching MATLAB files from `main` live under `Tomo_MAGMA/`, together with [MR-FISTA](Tomo_MAGMA/MR_FISTA) and the status report. Git history retains the original snapshots, including MATLAB autosaves and Finder metadata.
