"""Check two regenerated scans, their forward models and the reference scores."""
from pathlib import Path

import numpy as np

import analyze_group_count as groups
import analyze_mu_grid as grid
import analyze_ordered_rays as rays
import analyze_time_refinement as time
from check_mu_grid import verify

REFERENCE = Path(__file__).resolve().parent / "reference"


def compare(rows, table, keys, metrics):
    def index(row):
        return tuple(str(row[key]) for key in keys)

    expected = {index(r): r for r in groups.read(REFERENCE / table)}
    errors = []
    for row in rows:
        key = index(row)
        got = np.array([row[m] for m in metrics])
        target = np.array([float(expected[key][m]) for m in metrics])
        np.testing.assert_allclose(got, target, atol=1e-7, rtol=0, err_msg=str(key))
        errors.extend(abs(got - target))
    print(f"{table}   {len(rows)} rows   max absolute difference {max(errors):.3g}")


def main():
    design = groups.read(groups.OLD / "design.csv")
    assert design == groups.read(REFERENCE / "adaptive_grid/design.csv")
    inputs = groups.load(groups.OLD / "inputs.mat")
    scale = float(inputs["normalizer"])
    rows = []
    for i in (10, 125):
        case, tv, *_ = groups.views_and_checks(i, scale)
        verify(case, scale)
        scores, _, _ = grid.audit_case(case, design[i-1], inputs, tv)
        rows.extend(scores)
    compare(rows, "adaptive_grid/scores.csv", ["id", "method"],
            [p+m for p in ("", "matched_", "noise_")
             for m in ("psnr", "ssim", "relative_residual")])

    i = 125
    args = groups.views_and_checks(i, scale)
    by_group = [groups.audit(i, g, *args, True) for g in groups.G_VALUES]
    metrics = ["psnr", "ssim", "common_psnr", "common_ssim", "projection_error"]
    compare(by_group, "group_count/scores.csv", ["id", "G"], metrics + ["residual"])
    prior = {(i, r["G"]): r for r in by_group}
    combined, _, _ = time.pack(i, scale, prior, True)
    case, tv, _, seq, meta = args
    for name in rays.RAY_METHODS:
        row, _, _ = rays.audit(i, name, case, tv, seq, meta, scale)
        combined.append(row)
    compare(combined, "time_refinement/all_scores.csv", ["id", "method"],
            metrics + ["relative_residual"])


if __name__ == "__main__":
    main()
