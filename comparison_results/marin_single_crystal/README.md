# Marin single-crystal MOOSE reference package

## Successful reference run

The strict-Marin single-crystal case completed successfully through
`godzilla.sbatch`.

| Item | Value |
| --- | --- |
| SLURM job | `26029275` |
| State / exit code | `COMPLETED` / `0:0` |
| Node | `t481` |
| Allocation | 10 MPI ranks × 4 threads |
| Elapsed time | 4 min 45 s |
| Final simulation time | 600 s |
| Final true compressive strain | 0.600000000000 |
| Final true compressive Cauchy stress | 55.0175498961 MPa |
| Final resistance on every slip system | 25.5774646196 MPa |

The submitted command was:

```bash
sbatch --job-name=marin_sc_ref \
  --output=comparison_results/marin_single_crystal/slurm-%j.out \
  --error=comparison_results/marin_single_crystal/slurm-%j.err \
  godzilla.sbatch -i marin_single_crystal.i \
  Outputs/file_base=comparison_results/marin_single_crystal/moose_reference \
  Outputs/exodus=false
```

## Package contents

- `moose_reference.csv`: raw adaptive-time-step MOOSE history; 1,693 data
  rows plus the header.
- `moose_reference_strain_grid.csv`: canonical 0.001 true-strain grid from
  0 to 0.6, with columns ordered numerically by slip-system index.
- `abaqus_results_template.csv`: required Abaqus column names.
- `extract_abaqus_odb.py`: Abaqus-Python extractor for the completed ODB.
- `compare_abaqus_to_moose.py`: dependency-free comparison utility.
- `build_reference_table.py`: reproducibly creates the strain-grid reference
  from the raw history.
- `slurm_summary.txt`: scheduler and endpoint evidence.
- `SHA256SUMS`: checksums for the comparison artifacts and exact model inputs.

The accompanying archive also contains `marin_single_crystal.i`,
`slip_systems_FCC.txt`, `ABAQUS_MOOSE_MARIN_COMPARISON.md`, and
`MARIN_VOCE_VERIFICATION.md` from the repository root.

## Required Abaqus quantities

Export a CSV using the header in `abaqus_results_template.csv`:

- `true_compressive_strain = -log(1 + average(TOP.U3)/L0)`, with `L0=1 mm`;
- `true_compressive_stress = -sum(S33*IVOL)/sum(IVOL)` in MPa;
- `stress_xx` through `stress_yz`: current-volume-averaged Cauchy components;
- `gss_0` through `gss_11`: slip resistances, after confirming UMAT `STATEV`
  indices; and
- `slip_rate_0` through `slip_rate_11`: slip rates, after confirming UMAT
  `STATEV` indices.

Only `true_compressive_strain` and `true_compressive_stress` are mandatory for
the comparison script. Any additional columns with matching names are compared
automatically. Use positive values for compressive true strain and stress.

## Run the comparison on the Abaqus machine

First extract the completed ODB with the Python interpreter supplied by
Abaqus:

```bash
abaqus python extract_abaqus_odb.py marin_single_abaqus.odb abaqus_results.csv
```

Inspection of the completed `marin_single_abaqus.odb` showed that Abaqus did
not retain `TOP` or `Z0`; its stored sets are `ORIGIN`, `X_EDGE`, and `GRAIN_1`.
The extractor therefore identifies the top face from the maximum initial
z-coordinate and calculates `L0` from the initial z-coordinate range. It will
still use `TOP` when that set is available at assembly or instance scope. It
uses current integration-point volume `IVOL` for stress and state averaging,
and the inferred `SDV11`–`SDV22` / `SDV59`–`SDV70` mappings. Confirm those SDV
indices against the UMAT source compiled for the Abaqus run.

Then, from this directory, run the solver-independent comparison:

```bash
python3 compare_abaqus_to_moose.py abaqus_results.csv
```

This produces:

- `abaqus_vs_moose_on_common_grid.csv`, containing both interpolated curves
  and their signed differences; and
- `comparison_metrics.csv`, containing maximum absolute difference, relative
  L2 error, and endpoint difference for every common quantity.

The Abaqus data may use different increments. The script interpolates it onto
the MOOSE true-strain grid and does not extrapolate beyond the common range.

## Initial-state note

The raw MOOSE CSV writes the auxiliary resistance variables as zero at its
initial output row because that row precedes exposure of the initialized CP
state to the AuxKernels. The physical initial resistance is 3.7 MPa on all
twelve systems. `moose_reference_strain_grid.csv` restores 3.7 MPa at zero
strain while preserving the raw CSV unchanged.
