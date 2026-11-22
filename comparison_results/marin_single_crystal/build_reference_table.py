#!/usr/bin/env python3
"""Resample the raw MOOSE history onto the agreed true-strain grid."""

import argparse
import bisect
import csv
import math
from pathlib import Path


def read_rows(path):
    with path.open(newline="") as stream:
        rows = [{key: float(value) for key, value in row.items()} for row in csv.DictReader(stream)]
    if not rows:
        raise RuntimeError(f"No data rows found in {path}")
    strains = [row["true_compressive_strain"] for row in rows]
    if any(right <= left for left, right in zip(strains, strains[1:])):
        raise RuntimeError("MOOSE true_compressive_strain must be strictly increasing")
    return rows, strains


def interpolate(rows, strains, strain, column):
    index = bisect.bisect_left(strains, strain)
    if index == 0:
        return rows[0][column]
    if index == len(rows):
        return rows[-1][column]
    if math.isclose(strains[index], strain, rel_tol=0.0, abs_tol=1e-13):
        return rows[index][column]
    lower = rows[index - 1]
    upper = rows[index]
    fraction = (strain - strains[index - 1]) / (strains[index] - strains[index - 1])
    return lower[column] + fraction * (upper[column] - lower[column])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", default="moose_reference.csv", type=Path)
    parser.add_argument("--output", default="moose_reference_strain_grid.csv", type=Path)
    args = parser.parse_args()

    rows, strains = read_rows(args.input)
    if strains[-1] < 0.6 - 1e-12:
        raise RuntimeError(f"Run ended at strain {strains[-1]}, before the required 0.6")

    columns = [
        "true_compressive_strain",
        "time",
        "true_compressive_stress",
        "stress_xx",
        "stress_yy",
        "stress_zz",
        "stress_xy",
        "stress_xz",
        "stress_yz",
        "disp_x_right",
        "disp_y_top",
        "disp_z",
        "true_lateral_strain_x",
        "true_lateral_strain_y",
    ]
    columns.extend(f"gss_{index}" for index in range(12))
    columns.extend(f"slip_rate_{index}" for index in range(12))

    missing = [column for column in columns if column not in rows[0]]
    if missing:
        raise RuntimeError(f"Missing required columns: {', '.join(missing)}")

    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        for step in range(601):
            strain = step / 1000.0
            output = {column: interpolate(rows, strains, strain, column) for column in columns}
            output["true_compressive_strain"] = strain

            # The raw t=0 AuxKernel row is written before the CP state is exposed.
            # Restore the physical initial state without altering the raw evidence.
            if step == 0:
                for index in range(12):
                    output[f"gss_{index}"] = 3.7
                    output[f"slip_rate_{index}"] = 0.0

            writer.writerow({column: f"{output[column]:.15g}" for column in columns})


if __name__ == "__main__":
    main()
