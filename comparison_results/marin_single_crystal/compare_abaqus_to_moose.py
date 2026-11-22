#!/usr/bin/env python3
"""Compare an Abaqus CSV with the packaged MOOSE strain-grid reference."""

import argparse
import bisect
import csv
import math
from pathlib import Path


STRAIN = "true_compressive_strain"


def read_csv(path):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        rows = []
        for row in reader:
            rows.append({key: float(value) for key, value in row.items() if value.strip()})
    if not rows:
        raise RuntimeError(f"No data rows found in {path}")
    if STRAIN not in rows[0]:
        raise RuntimeError(f"{path} must contain a {STRAIN} column")
    rows.sort(key=lambda row: row[STRAIN])
    strains = [row[STRAIN] for row in rows]
    if any(right <= left for left, right in zip(strains, strains[1:])):
        raise RuntimeError(f"{path} contains duplicate or non-increasing strain values")
    return rows, strains


def interpolate(rows, strains, strain, column):
    index = bisect.bisect_left(strains, strain)
    if index < len(strains) and math.isclose(strains[index], strain, abs_tol=1e-13):
        return rows[index][column]
    if index == 0 or index == len(rows):
        raise RuntimeError(f"Cannot interpolate {column} at strain {strain}")
    lower = rows[index - 1]
    upper = rows[index]
    fraction = (strain - strains[index - 1]) / (strains[index] - strains[index - 1])
    return lower[column] + fraction * (upper[column] - lower[column])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("abaqus_csv", type=Path)
    parser.add_argument("--moose", default="moose_reference_strain_grid.csv", type=Path)
    parser.add_argument("--curves", default="abaqus_vs_moose_on_common_grid.csv", type=Path)
    parser.add_argument("--metrics", default="comparison_metrics.csv", type=Path)
    args = parser.parse_args()

    moose, _ = read_csv(args.moose)
    abaqus, abaqus_strains = read_csv(args.abaqus_csv)
    common_columns = [
        column
        for column in moose[0]
        if column != STRAIN and column in abaqus[0]
    ]
    if "true_compressive_stress" not in common_columns:
        raise RuntimeError("Abaqus CSV must contain true_compressive_stress")

    lo = max(moose[0][STRAIN], abaqus_strains[0])
    hi = min(moose[-1][STRAIN], abaqus_strains[-1])
    common_rows = [row for row in moose if lo - 1e-13 <= row[STRAIN] <= hi + 1e-13]
    if len(common_rows) < 2:
        raise RuntimeError("The Abaqus and MOOSE strain ranges do not overlap sufficiently")

    curve_fields = [STRAIN]
    for column in common_columns:
        curve_fields.extend((f"moose_{column}", f"abaqus_{column}", f"difference_{column}"))

    paired = []
    with args.curves.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=curve_fields)
        writer.writeheader()
        for moose_row in common_rows:
            strain = moose_row[STRAIN]
            row = {STRAIN: f"{strain:.15g}"}
            values = {}
            for column in common_columns:
                abaqus_value = interpolate(abaqus, abaqus_strains, strain, column)
                moose_value = moose_row[column]
                difference = abaqus_value - moose_value
                row[f"moose_{column}"] = f"{moose_value:.15g}"
                row[f"abaqus_{column}"] = f"{abaqus_value:.15g}"
                row[f"difference_{column}"] = f"{difference:.15g}"
                values[column] = (moose_value, abaqus_value, difference)
            paired.append(values)
            writer.writerow(row)

    metric_fields = [
        "quantity",
        "n_points",
        "max_abs_difference",
        "relative_l2_to_moose",
        "moose_endpoint",
        "abaqus_endpoint",
        "endpoint_difference",
    ]
    with args.metrics.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=metric_fields)
        writer.writeheader()
        for column in common_columns:
            triples = [row[column] for row in paired]
            numerator = sum(difference * difference for _, _, difference in triples)
            denominator = sum(moose_value * moose_value for moose_value, _, _ in triples)
            relative_l2 = math.sqrt(numerator / denominator) if denominator > 0.0 else math.nan
            endpoint = triples[-1]
            writer.writerow(
                {
                    "quantity": column,
                    "n_points": len(triples),
                    "max_abs_difference": f"{max(abs(item[2]) for item in triples):.15g}",
                    "relative_l2_to_moose": f"{relative_l2:.15g}",
                    "moose_endpoint": f"{endpoint[0]:.15g}",
                    "abaqus_endpoint": f"{endpoint[1]:.15g}",
                    "endpoint_difference": f"{endpoint[2]:.15g}",
                }
            )


if __name__ == "__main__":
    main()
