"""Verify six-channel prediction errors and the guarded splits for row 85."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
OUT = HERE / "single_image_smooth256" / "row85"
CHANNELS = ("P", "S", "Ca", "Ti", "Fe", "Zn")
NAMES = ("per_view", "cubic", "endpoint_h1", "per_view_cubic_weight")


def reference(table):
    with (HERE / "reference" / "row85" / table).open() as f:
        return list(csv.DictReader(f))


def expected(rows):
    assert [r["element"] for r in rows] == list(CHANNELS)
    return np.array([[float(r[key]) for key in NAMES] for r in rows])


def check_run(data, fold):
    arms = []
    for mode in ("main", "endpoint"):
        d = loadmat(OUT / f"cubic_{mode}" / f"fold{fold}.mat", simplify_cells=True)
        assert d["fold"] == fold and d["mode"] == mode
        assert tuple(d["channels"]) == CHANNELS
        train, test = (d[key].astype(bool) for key in ("train", "test"))
        assert np.all(train.sum(axis=1) == 64) and np.all(test.sum(axis=1) == 6)
        assert not (train & test).any()
        for k in (1, 2, 3):
            assert not (train[:, k:] & test[:, :-k]).any()
            assert not (train[:, :-k] & test[:, k:]).any()
        errors = []
        for j, channel in enumerate(CHANNELS):
            y = data[channel+"_global"][test]
            prediction = d["predictions"][:, :, j, :][test]
            errors.append(np.linalg.norm(prediction-y[:, None], axis=0)/np.linalg.norm(y))
        np.testing.assert_allclose(errors, d["testResidual"], atol=1e-10, rtol=0)
        arms.append(d)
    a, b = arms
    for key in ("train", "test", "p", "T"):
        np.testing.assert_array_equal(a[key], b[key])
    cubic, endpoint = a["testResidual"], b["testResidual"]
    np.testing.assert_allclose(cubic[:, 0], endpoint[:, 0], atol=1e-10, rtol=0)
    return np.column_stack((cubic[:, 0], cubic[:, 1], endpoint[:, 1], cubic[:, 2]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path, help="processed MAT file for checking regenerated predictions")
    args = parser.parse_args()
    data = loadmat(args.input, simplify_cells=True) if args.input else None
    rows = reference("guarded.csv")
    print("Regenerated predictions" if data is not None else "Archived prediction errors")
    scores = []
    for fold in (1, 2, 3):
        target = expected([r for r in rows if int(r["fold"]) == fold])
        result = check_run(data, fold) if data is not None else target
        np.testing.assert_allclose(result, target, rtol=0, atol=1e-7)
        scores.append(result)
    means = np.mean(scores, axis=0)
    np.testing.assert_allclose(means, expected(reference("means.csv")), rtol=0, atol=1e-7)
    print("Element", *NAMES)
    for channel, values in zip(CHANNELS, means):
        print(channel, " ".join(f"{v:.4f}" for v in values))


if __name__ == "__main__":
    main()
