# Abaqus–MOOSE comparison protocol for the Marin Voce tests

## Purpose

This protocol reproduces the three MOOSE tests in Abaqus/Standard using the
crystal-plasticity UMAT only:

- `marin_single_crystal.i`: one FCC crystal;
- `marin_bicrystal.i`: two perfectly bonded FCC grains; and
- `marin_polycrystal.i`: eight perfectly bonded FCC grains.

Do **not** include the cohesive UEL, duplicated interface nodes, cohesive
properties, or `CZ_INTERFACE` elements. The objective is a constitutive and
boundary-value comparison of the generalized Voce hardening implementation.

The strict E.B. Marin comparison uses `n_gss = 1` and `r = 1`. The previously
tested `r = 1.4` case is a separate generalized-hardening sensitivity study and
must not be used as the Marin reference.

The Abaqus UMAT, its include files, and `params_xtal.inc` are not present in
this repository. UMAT-specific names and indices below are taken from the
Fortran listing supplied separately during this work. Treat them as a setup
checklist and verify them against the source actually compiled by Abaqus.

## Common model definition

Use consistent mm–MPa–s units in both solvers.

| Quantity | MOOSE value | Abaqus/UMAT value |
| --- | ---: | ---: |
| `C11` | 108200 MPa | 108200 MPa |
| `C12` | 61300 MPa | 61300 MPa |
| `C44` | 28500 MPa | 28500 MPa |
| Reference slip rate, `gamma_dot_0` | 1e-3 1/s | `gam0 = 1e-3` |
| Rate sensitivity, `m` | 0.01 | `xm = 0.01` |
| Initial hardening rate, `h0` | 28.4 MPa | `h0 = 28.4` |
| Initial strength, `g0` | 3.7 MPa | `tausi = 3.7`, `crss0 = 3.7` |
| Reference saturation strength, `gs0` | 37.8 MPa | `taus0 = 37.8` |
| Saturation-rate exponent, `m_prime` | 5e-4 | `xms = 5e-4` |
| Reference saturation slip rate | 5e10 1/s | `gamss0 = 5e10` |
| Voce exponent, `n` | 1 | UMAT's Marin form is linear in the hardening ratio |
| Interaction coefficients | all 1 | self and latent entries of `hardmtx` all 1 |

The separately supplied listing showed `SetCrystalPlasticity` reading the
single-crystal material data in this order:

```text
xm      gam0
bdrag
h0      tausi      taus0      xms      gamss0
crss0
```

If the compiled source matches that listing, retain a valid existing `bdrag`;
the listed constitutive path calls `SSKineticEqn`, not `SSKineticEqnDrag`.
Configure the active FCC mode's latent hardening coefficients as 1.0 so the
resulting 12-by-12 `hardmtx` contains ones. Confirm both points in the compiled
source because they are not independently verifiable from this repository.

### Elements and integration

Use `C3D8` elements, not `C3D8R`. A MOOSE first-order `HEX8` normally uses
full quadrature, so `C3D8` is the closest direct Abaqus counterpart. Use one
element per grain in these regression tests.

All grain interfaces must share nodes. Different grains are distinguished by
element sets and material names, not by disconnected parts or contact.

### Material names

The separately supplied UMAT listing parsed `CMNAME` as `MAT#_GRN#`. If the
compiled source matches it, use:

```text
MAT1_GRN1
MAT1_GRN2
...
MAT1_GRN8
```

All names use `MatID=1`, so they share the same material properties. `GrainID`
selects the corresponding orientation. Each material uses:

```abaqus
*Material, name=MAT1_GRN1
*Depvar
70,
*User Material, constants=2
768., 1.
```

Repeat that block with the appropriate grain number. The two user constants
are retained for compatibility with the existing Abaqus setup. Verify whether
the compiled UMAT loads its crystal data through `UEXTERNALDB` and companion
material files before relying on this block.

### Orientation convention

The MOOSE files specify Bunge angles in degrees. The separately supplied UMAT
listing indicated that the same triplets should be placed in `texture.txti`
with these convention flags:

```text
iikc = 1
iidr = 0
```

In that listing, these flags convert the input `(ph, th, om)` angles to the
internal Kocks convention. Confirm this behavior in the compiled source and
compare the initial rotation tensor from both codes before running the
constitutive comparison. Do not also apply an Abaqus `*Orientation` if lattice
rotation is handled by the UMAT.

Use this orientation table:

| Grain | Bunge angle 1 | Bunge angle 2 | Bunge angle 3 |
| ---: | ---: | ---: | ---: |
| 1 | 270.0 | 77.4 | 63.4 |
| 2 | 0.0 | 0.0 | 0.0 |
| 3 | 35.0 | 45.0 | 10.0 |
| 4 | 90.0 | 35.0 | 55.0 |
| 5 | 125.0 | 65.0 | 20.0 |
| 6 | 180.0 | 50.0 | 75.0 |
| 7 | 225.0 | 80.0 | 40.0 |
| 8 | 315.0 | 25.0 | 85.0 |

The first row corresponds to Marin's `[421]` compression orientation. The
single-crystal file needs row 1, the bicrystal needs rows 1–2, and the
polycrystal needs rows 1–8.

## Geometry and element sets

### Single crystal

Create a 1 mm cube over `[0,1] x [0,1] x [0,1]` with one `C3D8` element. Assign
the element to `MAT1_GRN1`.

### Bicrystal

Create the same cube with two elements along x and one element along y and z.
The shared interface is at `x=0.5`.

| Element region | Element set | Material |
| --- | --- | --- |
| `0 <= x <= 0.5` | `GRAIN_1` | `MAT1_GRN1` |
| `0.5 <= x <= 1` | `GRAIN_2` | `MAT1_GRN2` |

### Polycrystal

Create a `2 x 2 x 2` structured mesh of the same cube. Assign one material to
each element using the MOOSE ordering:

| Grain | x interval | y interval | z interval |
| ---: | --- | --- | --- |
| 1 | 0–0.5 | 0–0.5 | 0–0.5 |
| 2 | 0.5–1 | 0–0.5 | 0–0.5 |
| 3 | 0–0.5 | 0.5–1 | 0–0.5 |
| 4 | 0.5–1 | 0.5–1 | 0–0.5 |
| 5 | 0–0.5 | 0–0.5 | 0.5–1 |
| 6 | 0.5–1 | 0–0.5 | 0.5–1 |
| 7 | 0–0.5 | 0.5–1 | 0.5–1 |
| 8 | 0.5–1 | 0.5–1 | 0.5–1 |

## Boundary conditions and loading

Create the following node sets:

- `Z0`: every node on `z=0`;
- `TOP`: every node on `z=1`;
- `ORIGIN`: the node at `(0,0,0)`; and
- `X_EDGE`: the node at `(1,0,0)`.

Apply the same minimal constraints used in MOOSE:

```abaqus
*Boundary
Z0,      3, 3, 0.
ORIGIN,  1, 2, 0.
X_EDGE,  2, 2, 0.
```

The lateral surfaces remain traction-free. Do not replace these conditions
with three symmetry planes; that would change the crystal constraint and
stress response.

The top displacement is

\[
u_z(t)=\exp(-10^{-3}t)-1\quad\text{mm},
\]

which gives a constant true compressive strain rate of `1e-3 1/s` for a
1 mm-high cube. Use a tabular amplitude sampled sufficiently finely to
represent this exponential, then apply it with unit boundary magnitude:

```abaqus
*Boundary, amplitude=COMP_Z
TOP, 3, 3, 1.0
```

The exact final displacements are:

| Test | End time | Positive compressive true strain | Final `U3` |
| --- | ---: | ---: | ---: |
| Single crystal | 600 s | 0.60 | -0.4511883639 mm |
| Bicrystal | 50 s | 0.05 | -0.0487705755 mm |
| Polycrystal | 20 s | 0.02 | -0.0198013267 mm |

Suggested Abaqus step controls matching the MOOSE limits are:

```abaqus
** Single crystal
*Static
0.04, 600., 1e-5, 4.

** Bicrystal
*Static
0.04, 50., 1e-5, 1.

** Polycrystal
*Static
0.04, 20., 1e-5, 0.5
```

Use separate input files; only one of these `*Static` definitions belongs in
each model.

## Abaqus outputs

Request Cauchy stress, logarithmic strain, integration-point volume, and all
state variables:

```abaqus
*Output, field, frequency=1
*Node Output
U, RF
*Element Output, directions=YES
S, LE, IVOL, SDV
```

For the separately supplied UMAT listing and `numslip=12`, `NVECS=5`,
`NSTAV=5`, and `NEQVA=8`, the per-grain `STATEV` layout was inferred to be:

| State variables | Quantity |
| --- | --- |
| `SDV1`–`SDV5` | crystal stress vector |
| `SDV6`–`SDV10` | elastic strain vector |
| `SDV11`–`SDV22` | twelve slip resistances |
| `SDV23`–`SDV27` | scalar internal variables |
| `SDV28`–`SDV31` | equivalent quantities |
| `SDV32`–`SDV58` | initial/current/relative rotation tensors |
| `SDV59`–`SDV70` | twelve slip rates |

These indices are not independently verifiable from this repository. Confirm
them against the compiled `params_xtal.inc` and the actual `SetUpStateVars`,
`RecoverStateVars`, and `SaveStateVars` routines before extracting results.

## Canonical stress–strain comparison

Both codes should produce the same primary curve:

> **Positive volume-averaged axial Cauchy stress versus positive macroscopic
> axial logarithmic strain in compression.**

The loading direction is global z. Use true measures because the
single-crystal test reaches 45% displacement compression and engineering and
true measures differ substantially.

### Strain definition

Compute macroscopic strain from the prescribed top-surface displacement, not
from an average of element strain output:

\[
\varepsilon_c=-\ln\left(\frac{L}{L_0}\right)
=-\ln\left(1+\frac{\overline{U}_3}{L_0}\right),
\qquad L_0=1\text{ mm}.
\]

Compression is therefore positive. Use:

| Code | Strain used for the primary curve |
| --- | --- |
| MOOSE | `true_compressive_strain = -log(1 + disp_z)` |
| Abaqus | `-log(1 + average(TOP.U3)/L0)` |

Do not use MOOSE `strain_zz` against Abaqus `LE33` for the primary curve. Those
fields are useful for local diagnostics, but averaging a nonlinear strain
measure does not generally reproduce the macroscopic boundary strain.

### Stress definition

Abaqus `S33` and MOOSE `stress_zz` are the axial Cauchy-stress components.
Their raw values are negative in compression. Define the plotted stress as

\[
\sigma_c=-\overline{\sigma}_{33}.
\]

Use a **current-volume average** in both codes:

\[
\overline{\sigma}_{33}=
\frac{\int_{V(t)}\sigma_{33}\,dV}{\int_{V(t)}dV}.
\]

For Abaqus, calculate it from integration-point output:

\[
\overline{\sigma}_{33}^{\mathrm{Abaqus}}=
\frac{\sum_p S33_p\,IVOL_p}{\sum_p IVOL_p}.
\]

For MOOSE, explicitly set `use_displaced_mesh = true` on every
`ElementAverageValue` used for the comparison:

```text
[stress_zz]
  type = ElementAverageValue
  variable = stress_zz
  use_displaced_mesh = true
[]
```

Apply the same setting to the bicrystal grain postprocessors. Without this
explicit setting, `ElementAverageValue` defaults to undisplaced/reference-mesh
integration, which is not the same weighting as Abaqus `IVOL` at finite
deformation. The choice has no effect on a spatially uniform one-element
stress, but it can affect bicrystal and polycrystal averages.

Do not compare any of these mixed pairs:

- Abaqus reaction force divided by initial area against volume-averaged Cauchy
  stress;
- engineering strain against logarithmic strain;
- nominal/engineering stress against Cauchy stress; or
- MOOSE reference-volume weighting against Abaqus current-volume weighting.

A reaction-force curve may be used as an independent equilibrium check only if
both codes convert it to Cauchy stress using the same current top-surface area.

### Curves required from each test

| Test | Required primary curve | Additional comparison curves |
| --- | --- | --- |
| Single crystal | aggregate `sigma_c` versus `epsilon_c` | all 12 slip resistances and slip rates; optional lateral strains |
| Bicrystal | aggregate `sigma_c` versus `epsilon_c` | grain 1 and grain 2 current-volume-averaged `sigma_c` versus the same macro strain |
| Polycrystal | aggregate `sigma_c` versus `epsilon_c` | eight grain-average curves and selected local integration-point histories |

Also check that the aggregate lateral Cauchy stresses are close to zero because
the lateral surfaces are traction-free. Local lateral stresses need not vanish
inside a bicrystal or polycrystal.

### Common sampling grid

Solver increments will not generally coincide. Interpolate both curves in
true strain—not time or increment number—onto these grids:

| Test | Comparison strain grid |
| --- | --- |
| Single crystal | `0.0000, 0.0010, ..., 0.6000` |
| Bicrystal | `0.0000, 0.0005, ..., 0.0500` |
| Polycrystal | `0.0000, 0.0002, ..., 0.0200` |

Use monotone piecewise-linear interpolation. Do not extrapolate beyond the
strain range completed by both solvers.

### Constitutive-state comparisons

After confirming the UMAT `STATEV` layout, compare at every integration point:

1. the twelve UMAT slip resistances with the twelve MOOSE
   `slip_resistance` components;
2. the twelve UMAT slip rates with the twelve MOOSE `slip_increment`
   components; and
3. the active slip-system ordering before comparing individual components.

Equivalent plastic strain should be treated only as a diagnostic unless both
codes are shown to use the same definition. Abaqus `PEEQ` and a MOOSE
crystal-plasticity equivalent strain are not automatically interchangeable.

The single-crystal MOOSE input exposes indices 0–11 of both
`slip_resistance` and `slip_increment` through `MaterialStdVectorAux`. The
packaged reference CSV orders those components numerically as `gss_0`–`gss_11`
and `slip_rate_0`–`slip_rate_11`.

## Comparison metrics

Apply the metrics below to the canonical `sigma_c`–`epsilon_c` curve on the
common strain grid and then, separately, to confirmed constitutive-state
histories.

Interpolate both solutions onto the same strain grid. For a quantity `y`,
report:

\[
e_{\max}=\max_k |y_k^{\mathrm{Abaqus}}-y_k^{\mathrm{MOOSE}}|,
\]

\[
e_{L_2}=\sqrt{
\frac{\sum_k (y_k^{\mathrm{Abaqus}}-y_k^{\mathrm{MOOSE}})^2}
{\sum_k (y_k^{\mathrm{Abaqus}})^2}}.
\]

Use the following staged checks:

1. **Elastic check:** compare the initial slope before appreciable slip.
2. **Flow check:** compare slip onset and the twelve slip-rate histories.
3. **Hardening check:** compare all twelve resistance histories.
4. **Global check:** compare the stress–true-strain curves and endpoint values.
5. **Refinement check:** reduce the maximum time increment in both codes until
   the remaining discrepancy no longer changes materially.

The separately supplied UMAT listing appeared to use a different finite-step
hardening integration path from MOOSE's backward-Euler predictor/corrector.
Confirm that path in the source compiled by Abaqus. If confirmed, finite-step
values need not be bitwise identical, and convergence under time-step
refinement is the relevant verification criterion.

## Run sequence

Run the MOOSE references from the repository root:

```bash
./godzilla-opt -i marin_single_crystal.i
./godzilla-opt -i marin_bicrystal.i
./godzilla-opt -i marin_polycrystal.i
```

Run the corresponding Abaqus jobs with the UMAT source that also contains or
includes its required modules and `UEXTERNALDB` routine:

```bash
abaqus job=marin_single_abaqus user=<umat_source>.f interactive
abaqus job=marin_bicrystal_abaqus user=<umat_source>.f interactive
abaqus job=marin_polycrystal_abaqus user=<umat_source>.f interactive
```

Keep each job's external crystal-property and texture files in the directory
layout expected by `SetUpCrystalProps`. Archive the exact files with the result
database so the comparison is reproducible.

## Interpretation

Treat the comparison as two separate questions:

1. **Cross-code verification:** do Abaqus/UMAT and MOOSE converge to the same
   response for identical geometry, orientation, material law, loading, and
   time-step refinement?
2. **Marin validation:** does the verified implementation reproduce the
   published experimental/specimen-scale response?

The MOOSE one-element strict-Marin result currently reaches approximately
55.02 MPa at true compressive strain 0.6. Marin's approximately 62 MPa endpoint
comes from a full cylinder simulation and is not, by itself, the expected
cross-code target for this one-element cube.

