#!/usr/bin/env python3
"""Plot the Marin single-crystal Abaqus and MOOSE comparison."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
STRAIN = "true_compressive_strain"
MOOSE_COLOR = "#0072B2"
ABAQUS_COLOR = "#D55E00"


def read_csv(path):
    with path.open(newline="") as stream:
        return [
            {key: float(value) for key, value in row.items()}
            for row in csv.DictReader(stream)
        ]


def column(rows, name):
    return np.asarray([row[name] for row in rows], dtype=float)


def total_absolute_slip_rate(rows):
    return np.asarray(
        [sum(abs(row[f"slip_rate_{index}"]) for index in range(12)) for row in rows],
        dtype=float,
    )


def style_axis(axis):
    axis.set_xlim(0.0, 0.6)
    axis.grid(True, color="0.88", linewidth=0.7)
    axis.tick_params(direction="in", top=True, right=True)


def plot_summary(moose, abaqus):
    moose_strain = column(moose, STRAIN)
    abaqus_strain = column(abaqus, STRAIN)
    moose_stress = column(moose, "true_compressive_stress")
    abaqus_stress = column(abaqus, "true_compressive_stress")
    moose_gss = column(moose, "gss_0")
    abaqus_gss = column(abaqus, "gss_0")
    moose_slip = total_absolute_slip_rate(moose)
    abaqus_slip = total_absolute_slip_rate(abaqus)

    abaqus_stress_on_moose = np.interp(moose_strain, abaqus_strain, abaqus_stress)
    stress_difference = abaqus_stress_on_moose - moose_stress

    figure, axes = plt.subplots(2, 2, figsize=(11.2, 8.0), constrained_layout=True)

    axis = axes[0, 0]
    axis.plot(moose_strain, moose_stress, color=MOOSE_COLOR, linewidth=2.2, label="MOOSE")
    axis.plot(
        abaqus_strain,
        abaqus_stress,
        color=ABAQUS_COLOR,
        linewidth=1.8,
        marker="o",
        markersize=3.2,
        markevery=max(1, len(abaqus) // 16),
        label="Abaqus",
    )
    axis.set_ylabel("Compressive Cauchy stress (MPa)")
    axis.set_title("(a) Axial stress response")
    axis.legend(frameon=False)
    style_axis(axis)

    axis = axes[0, 1]
    axis.axhline(0.0, color="0.25", linewidth=0.8)
    axis.plot(moose_strain, stress_difference, color="#009E73", linewidth=2.0)
    axis.fill_between(moose_strain, 0.0, stress_difference, color="#009E73", alpha=0.16)
    axis.set_ylabel("Abaqus − MOOSE stress (MPa)")
    axis.set_title("(b) Axial stress difference")
    style_axis(axis)

    axis = axes[1, 0]
    axis.plot(moose_strain, moose_gss, color=MOOSE_COLOR, linewidth=2.2, label="MOOSE")
    axis.plot(
        abaqus_strain,
        abaqus_gss,
        color=ABAQUS_COLOR,
        linewidth=1.8,
        marker="o",
        markersize=3.2,
        markevery=max(1, len(abaqus) // 16),
        label="Abaqus",
    )
    axis.set_xlabel("True compressive strain")
    axis.set_ylabel("Slip resistance (MPa)")
    axis.set_title("(c) Representative slip resistance")
    style_axis(axis)

    axis = axes[1, 1]
    axis.plot(moose_strain, moose_slip, color=MOOSE_COLOR, linewidth=2.2, label="MOOSE")
    axis.plot(
        abaqus_strain,
        abaqus_slip,
        color=ABAQUS_COLOR,
        linewidth=1.8,
        marker="o",
        markersize=3.2,
        markevery=max(1, len(abaqus) // 16),
        label="Abaqus",
    )
    axis.set_xlabel("True compressive strain")
    axis.set_ylabel(r"$\sum_\alpha |\dot{\gamma}^\alpha|$ (s$^{-1}$)")
    axis.set_title("(d) Total absolute slip rate")
    style_axis(axis)

    figure.suptitle("Marin [421] single-crystal compression: MOOSE vs Abaqus", fontsize=15)
    figure.savefig(HERE / "marin_single_abaqus_moose_comparison.png", dpi=300)
    figure.savefig(HERE / "marin_single_abaqus_moose_comparison.pdf")
    plt.close(figure)


def active_systems(rows, threshold=1.0e-6):
    active = []
    for index in range(12):
        rate = np.abs(column(rows, f"slip_rate_{index}"))
        if np.max(rate) >= threshold:
            active.append((index, rate))
    return active


def plot_slip_systems(moose, abaqus):
    moose_strain = column(moose, STRAIN)
    abaqus_strain = column(abaqus, STRAIN)
    datasets = (
        ("MOOSE", moose_strain, active_systems(moose), MOOSE_COLOR),
        ("Abaqus", abaqus_strain, active_systems(abaqus), ABAQUS_COLOR),
    )

    figure, axes = plt.subplots(1, 2, figsize=(11.2, 4.2), constrained_layout=True, sharey=True)
    line_styles = ("-", "--", "-.", ":")
    for axis, (solver, strain, systems, color) in zip(axes, datasets):
        for position, (index, rate) in enumerate(systems):
            axis.plot(
                strain,
                rate,
                color=color,
                linestyle=line_styles[position % len(line_styles)],
                linewidth=2.0,
                label=f"slip_rate_{index}",
            )
        axis.set_xlabel("True compressive strain")
        axis.set_title(f"{solver}: active indexed systems")
        axis.legend(frameon=False)
        style_axis(axis)

    axes[0].set_ylabel(r"$|\dot{\gamma}^\alpha|$ (s$^{-1}$)")
    figure.suptitle(
        "Individual active slip rates (indices are solver-specific until crystallographic mapping)",
        fontsize=13,
    )
    figure.savefig(HERE / "marin_single_slip_system_rates.png", dpi=300)
    figure.savefig(HERE / "marin_single_slip_system_rates.pdf")
    plt.close(figure)


def main():
    moose = read_csv(HERE / "moose_reference_strain_grid.csv")
    abaqus = read_csv(HERE / "abaqus_results.csv")

    if abs(abaqus[-1][STRAIN] - 0.6) < 1.0e-6:
        abaqus[-1][STRAIN] = 0.6
    for index in range(12):
        if abs(abaqus[0][f"gss_{index}"]) < 1.0e-14:
            abaqus[0][f"gss_{index}"] = 3.7

    plot_summary(moose, abaqus)
    plot_slip_systems(moose, abaqus)


if __name__ == "__main__":
    main()
