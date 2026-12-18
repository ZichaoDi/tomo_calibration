"""Check the main 90-view comparison from archived arrays or new MATLAB runs."""
import argparse
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from analyze_mu_grid import center, rms, ssim

HERE = Path(__file__).resolve().parent
CASES = {334: "Phantom 3", 434: "Phantom 4", 344: "Brain 3", 444: "Brain 4"}


def inputs(case):
    return loadmat(HERE / "fixtures" / "manuscript" / f"case_{case}.mat", simplify_cells=True)


def results(case, rerun):
    root = "single_image_smooth256" if rerun else "reference"
    return loadmat(HERE / root / "manuscript" / f"case_{case}.mat", simplify_cells=True)


def check(case, rerun):
    d = inputs(case)
    expected = results(case, False)
    fit = results(case, rerun) if rerun else expected
    x = d["truth"]
    assert x.shape == (256, 256) and d["measured"].shape == (90, 374)
    np.testing.assert_allclose(np.linalg.norm(d["measured"]-d["clean"]), d["noiseNorm"])
    values = []
    for metric in ("PSNR", "SSIM"):
        for arm in ("nominal", "cubic"):
            image = fit[arm+"Image"]
            value = 20*np.log10(x.max()/rms(image-x)) if metric == "PSNR" else ssim(image, x)
            np.testing.assert_allclose(value, expected[arm+metric], rtol=0, atol=1e-7)
            values.append(value)
    drift = fit["drift"]
    assert drift.shape == d["driftGT"].shape and abs(drift).max() <= 4 + 1e-8
    if rerun:
        for key in ("nominalLambda", "cubicLambda", "nominalImage", "cubicImage", "drift"):
            np.testing.assert_allclose(fit[key], expected[key], rtol=1e-7, atol=1e-9, err_msg=key)
    values.extend([rms(center(d["driftGT"])), rms(center(drift-d["driftGT"]))])
    return np.array(values)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rerun", action="store_true", help="compare run_manuscript outputs to the archive")
    parser.add_argument("--ids", type=int, nargs="+", choices=list(CASES), default=list(CASES))
    args = parser.parse_args()
    print("MATLAB rerun" if args.rerun else "Archived arrays")
    print("Case         PSNR (N/C)      SSIM (N/C)      Within-scan RMSE (N/C)")
    rows = []
    for case in args.ids:
        row = check(case, args.rerun)
        rows.append(row)
        print(f"{CASES[case]:11s}", " ".join(f"{v:.4f}" for v in row))
    print("Mean       ", " ".join(f"{v:.4f}" for v in np.mean(rows, axis=0)))


if __name__ == "__main__":
    main()
