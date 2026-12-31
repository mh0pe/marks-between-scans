"""Cluster-bootstrapped landmark & support-tube registration audit and shift-sensitivity controls."""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path
import sys
from typing import Callable, Iterable, Sequence

import numpy as np

LIMIT = 65.0
WIDE = 130.0
SHARE = 0.8
NAMES = ("depth", "row", "column")


def read(path: str | os.PathLike[str]) -> list[dict[str, str]]:
    """Read a CSV file into a list of row dictionaries."""
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def middle(v: np.ndarray | Sequence[float]) -> float:
    """Median absolute residual."""
    return float(np.median(np.abs(v)))


def interval(
    groups: Iterable[Sequence[float]],
    f: Callable[[np.ndarray], float],
    n: int = 4000,
    seed: int = 0,
) -> list[float]:
    """Two-stage cluster bootstrap 95% confidence interval for ``f``.

    Draws whole depth-range clusters with replacement first, then resamples
    individual landmark residuals within each selected cluster with replacement.
    """
    rng = np.random.default_rng(seed)
    clusters = [np.asarray(g, dtype=np.float64) for g in groups if len(g)]
    out: list[float] = []
    for _ in range(n):
        picked_clusters = rng.integers(len(clusters), size=len(clusters))
        sample = np.concatenate(
            [
                clusters[idx][rng.integers(len(clusters[idx]), size=len(clusters[idx]))]
                for idx in picked_clusters
            ]
        )
        out.append(f(sample))
    return [float(q) for q in np.percentile(out, [2.5, 97.5])]


def judge(
    ends: Sequence[dict[str, str | float | int]],
    tube: Sequence[dict[str, str | float | int]],
    shift: tuple[float, float, float] = (0.0, 0.0, 0.0),
    column: str = "residual_um",
    boot: int = 4000,
) -> dict:
    """Evaluate registration residuals for stroke-end landmarks and support-tube circles."""
    out: dict = {"directions": {}, "tube": {}}
    ok: list[bool] = []

    for axis, name in enumerate(NAMES):
        chosen_rows = [
            row
            for row in ends
            if int(row["axis"]) == axis and not row.get("binned_reason", "")
        ]
        valid = [
            (str(row["range"]), float(row[column]) + shift[axis])
            for row in chosen_rows
            if row.get(column, "") != "" and abs(float(row[column]) + shift[axis]) <= 390.0
        ]
        by_range: dict[str, list[float]] = {}
        for key, val in valid:
            by_range.setdefault(key, []).append(val)

        vals = np.array([val for _, val in valid], dtype=np.float64)
        direction_report: dict = {"chosen": len(chosen_rows), "measured": len(vals)}
        if len(vals) >= 8 and len(by_range) >= 3:
            ci95 = interval(by_range.values(), middle, n=boot)
            has_dense_range = any(len(bucket) >= 4 for bucket in by_range.values())
            worst = (
                max(abs(float(np.median(bucket))) for bucket in by_range.values() if len(bucket) >= 4)
                if has_dense_range
                else float("nan")
            )
            direction_report.update(
                median_abs=middle(vals),
                median_abs_95=ci95,
                median=float(np.median(vals)),
                share_within_65=float((np.abs(vals) <= LIMIT).mean()),
                share_within_130=float((np.abs(vals) <= WIDE).mean()),
                largest_range_median=worst,
            )
            direction_report["passes"] = bool(
                ci95[1] <= LIMIT
                and direction_report["share_within_130"] >= SHARE
                and not (worst > LIMIT)
                and len(vals) >= 0.6 * len(chosen_rows)
            )
        else:
            direction_report["passes"] = False

        out["directions"][name] = direction_report
        ok.append(direction_report["passes"])

    tube_offsets = np.array(
        [[float(row["row_um"]) + shift[1], float(row["col_um"]) + shift[2]] for row in tube],
        dtype=np.float64,
    )
    out["tube"] = {
        "depths": len(tube_offsets),
        "largest_offset": float(np.abs(tube_offsets).max()),
        "median_offset": float(np.median(np.abs(tube_offsets))),
        "largest_scale_error": float(max(abs(float(row["scale"]) - 1.0) for row in tube)),
        "passes": bool(np.abs(tube_offsets).max() <= LIMIT),
    }
    out["passes"] = all(ok) and out["tube"]["passes"]
    return out


def shifted(
    ends: Sequence[dict[str, str | float | int]],
    tube: Sequence[dict[str, str | float | int]],
    sizes: Sequence[float] = (65.0, 130.0, 260.0),
    boot: int = 500,
) -> dict[str, dict[str, bool]]:
    """Synthetic perturbation control: inject ``+-s`` um along one axis at a time.

    Returns ``{shift_label: {direction: passes}}`` for each tested perturbation.
    """
    return {
        f"{int(s):+d}": {
            name: judge(
                ends,
                tube,
                tuple(s if idx == axis else 0.0 for idx in range(3)),  # type: ignore[arg-type]
                boot=boot,
            )["directions"][name]["passes"]
            for axis, name in enumerate(NAMES)
        }
        for mag in sizes
        for s in (-mag, mag)
    }


def noticed(
    ends: Sequence[dict[str, str | float | int]],
    tube: Sequence[dict[str, str | float | int]],
    step: int = 5,
    boot: int = 500,
) -> dict[str, int]:
    """Smallest additional shift (in steps of ``step`` um) from which each axis rule always fails."""
    out: dict[str, int] = {}
    for axis, name in enumerate(NAMES):
        passing_shifts = [
            mag
            for mag in range(0, 131, step)
            if any(
                judge(
                    ends,
                    tube,
                    tuple(float(val) if idx == axis else 0.0 for idx in range(3)),  # type: ignore[arg-type]
                    boot=boot,
                )["directions"][name]["passes"]
                for val in (-mag, mag)
            )
        ]
        out[name] = (max(passing_shifts) + step) if passing_shifts else 0
    return out


def main(
    argv: Sequence[str] | None = None,
    *,
    boot: int = 4000,
    control_boot: int = 500,
) -> dict:
    """CLI entrypoint reading ``ends.csv`` and ``tube.csv`` from ``DIR`` and printing JSON."""
    import argparse

    parser = argparse.ArgumentParser(
        description="Evaluate multi-resolution landmark and support-tube registration residuals."
    )
    parser.add_argument("directory", help="Directory containing ends.csv and tube.csv")
    parser.add_argument("--boot", type=int, default=boot, help="Bootstrap replicates for main result")
    parser.add_argument(
        "--control-boot",
        type=int,
        default=control_boot,
        help="Bootstrap replicates for shift-sensitivity controls",
    )
    parsed = parser.parse_args(argv)
    directory = Path(parsed.directory)
    ends_rows = read(directory / "ends.csv")
    tube_rows = read(directory / "tube.csv")
    summary = {
        "result": judge(ends_rows, tube_rows, boot=parsed.boot),
        "turned_by_90_degrees": judge(
            ends_rows,
            tube_rows,
            column="turned_um",
            boot=min(200, parsed.control_boot),
        )["directions"],
        "known_shifts": shifted(ends_rows, tube_rows, boot=parsed.control_boot),
        "smallest_shift_always_noticed_um": noticed(
            ends_rows,
            tube_rows,
            boot=parsed.control_boot,
        ),
    }
    print(json.dumps(summary, indent=1))
    return summary


if __name__ == "__main__":
    main()
