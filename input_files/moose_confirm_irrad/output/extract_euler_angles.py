import argparse
import numpy as np
from netCDF4 import Dataset, chartostring

parser = argparse.ArgumentParser(
    description="Extract Euler angles from Exodus output."
)

parser.add_argument("file", help="Exodus filename")
parser.add_argument("--step", type=int, default=-1)
parser.add_argument("--out", default="final.ori")

args = parser.parse_args()

variables = [
    "euler_angle_1",
    "euler_angle_2",
    "euler_angle_3"
]

with Dataset(args.file, "r") as exo:

    # Simulation times
    times = exo.variables["time_whole"][:]
    step = args.step

    # Elemental variable names
    names = [
        str(name).strip()
        for name in chartostring(
            exo.variables["name_elem_var"][:]
        )
    ]

    # Euler angle variable indices
    indices = [
        names.index(name) + 1
        for name in variables
    ]

    # Number of element blocks
    nblocks = len(exo.dimensions["num_el_blk"])

    orientations = []

    for block in range(1, nblocks + 1):

        angles = np.column_stack([
            exo.variables[
                f"vals_elem_var{idx}eb{block}"
            ][step, :]
            for idx in indices
        ])

        orientations.append(angles)

    orientations = np.vstack(orientations)

    np.savetxt(
        args.out,
        orientations,
        fmt="%.10f"
    )

    print(f"Simulation time : {times[step]}")
    print(f"Grain blocks    : {nblocks}")
    print(f"Orientations    : {len(orientations)}")
    print(f"Output file     : {args.out}")