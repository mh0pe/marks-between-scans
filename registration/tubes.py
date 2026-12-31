"""Support-tube inner-edge comparison across paired native slabs and a binned CT volume."""

from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path
from typing import Sequence

import numpy as np

from .landmarks import C, UM, inner_edge, to_binned


def row(
    z: float,
    S: np.ndarray,
    V: np.ndarray,
    *,
    native_init: tuple[float, float, float] = (1560.0, 1614.0, 524.0),
    scale_ratio: float = 9.0,
    um: float = UM,
    transform: np.ndarray = C,
) -> dict[str, float | int | str]:
    """Compare the support-tube inner circle on native slab ``S`` at depth ``z`` against ``V``."""
    native_circle = inner_edge(
        np.asarray(S, dtype=np.float64),
        native_init[0],
        native_init[1],
        native_init[2],
    )
    binned_centre = to_binned([z, native_circle[0], native_circle[1]], C=transform)
    s_idx = int(np.floor(binned_centre[0]))
    frac = float(binned_centre[0] - s_idx)
    binned_slice_img = np.asarray((1.0 - frac) * V[s_idx] + frac * V[s_idx + 1], dtype=np.float64)
    binned_circle = inner_edge(
        binned_slice_img,
        float(binned_centre[1]),
        float(binned_centre[2]),
        native_circle[2] / scale_ratio,
        scale_ratio,
    )
    return {
        "range": "",
        "plane": z,
        "native_row": native_circle[0],
        "native_col": native_circle[1],
        "native_radius": native_circle[2],
        "native_spread": native_circle[3],
        "native_points": native_circle[4],
        "binned_slice": float(binned_centre[0]),
        "binned_row": binned_circle[0],
        "binned_col": binned_circle[1],
        "binned_radius": binned_circle[2],
        "binned_spread": binned_circle[3],
        "binned_points": binned_circle[4],
        "row_um": (float(binned_centre[1]) - binned_circle[0]) * um,
        "col_um": (float(binned_centre[2]) - binned_circle[1]) * um,
        "scale": (native_circle[2] / scale_ratio) / binned_circle[2],
    }


def measure_slabs(
    slabs_dir: str | os.PathLike[str],
    out_csv: str | os.PathLike[str],
    planes: Sequence[int],
    *,
    binned_path: str | os.PathLike[str],
    native_init: tuple[float, float, float] = (1560.0, 1614.0, 524.0),
    scale_ratio: float = 9.0,
) -> list[dict[str, float | int | str]]:
    """Measure tube alignment across saved ``{z}.npz`` slabs (key ``'m'``) and write ``out_csv``."""
    slabs_root = Path(slabs_dir)
    binned_vol = np.load(Path(binned_path), mmap_mode="r")
    rows = [
        row(
            int(z),
            np.load(slabs_root / f"{int(z)}.npz")["m"],
            binned_vol,
            native_init=native_init,
            scale_ratio=scale_ratio,
        )
        for z in planes
    ]
    out_path = Path(out_csv)
    with out_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return rows


def main(argv: Sequence[str] | None = None) -> list[dict[str, float | int | str]]:
    """CLI entrypoint: ``python -m registration.tubes [--binned PATH] SLABS_DIR OUT.csv z ...``."""
    parser = argparse.ArgumentParser(
        description="Measure support-tube inner-edge offsets between native slabs and a binned volume."
    )
    parser.add_argument("slabs_dir", help="Directory containing {z}.npz files with key 'm'")
    parser.add_argument("out_csv", help="Destination CSV path")
    parser.add_argument("planes", nargs="+", type=int, help="Native plane indices z to evaluate")
    parser.add_argument(
        "--binned",
        default=os.environ.get("REGISTRATION_BINNED_PATH"),
        help="Path to binned.npy (defaults to $REGISTRATION_BINNED_PATH or $NIST_HOME/data/binned.npy)",
    )
    parser.add_argument(
        "--native-init",
        nargs=3,
        type=float,
        metavar=("ROW", "COL", "RADIUS"),
        default=(1560.0, 1614.0, 524.0),
        help="Initial (row, col, radius) guess on native slabs",
    )
    args = parser.parse_args(argv)
    binned_path = args.binned or os.path.join(os.environ.get("NIST_HOME", "."), "data", "binned.npy")
    rows = measure_slabs(
        args.slabs_dir,
        args.out_csv,
        args.planes,
        binned_path=binned_path,
        native_init=(args.native_init[0], args.native_init[1], args.native_init[2]),
    )
    for item in rows:
        print(
            item["plane"],
            "native radius",
            round(float(item["native_radius"]), 1),
            "offset um",
            round(float(item["row_um"]), 1),
            round(float(item["col_um"]), 1),
            "scale",
            round(float(item["scale"]), 4),
        )
    return rows


if __name__ == "__main__":
    main()
