# E.B. Marin Voce hardening verification

## Constitutive comparison

Marin's published scalar hardening law (SAND2006-4170, Eqs. 2.47-2.48) is

\[
\dot{g}=h_0\frac{g_s-g}{g_s-g_0}\sum_\beta |\dot\gamma^\beta|,
\qquad
g_s=g_{s0}\left(\frac{\sum_\beta|\dot\gamma^\beta|}
{\dot\gamma_{s0}}\right)^{m'}.
\]

`CrystalPlasticityKalidindiVoceUpdate` reduces to this law when

- `n_gss = 1`,
- `r = 1`, so every entry of the interaction matrix is one, and
- all twelve FCC systems start from the same `gss_initial`.

The MOOSE parent class multiplies the rate returned by
`calculateStateVariableEvolutionRateComponent()` by the constitutive substep
size and repeatedly updates the end-of-substep resistance. It is therefore a
backward-Euler predictor/corrector implementation of the rate equation.

The Fortran listing supplied separately during this work appeared to use a
`kHARD_ANAL` finite-step update. That UMAT source and its include files are not
stored in this repository, so its exact compiled behavior cannot be audited
here. Before making a cross-code claim, confirm the hardening path in the
actual Abaqus source. If it uses the supplied finite-step path, the Abaqus and
MOOSE results should be compared under time-step refinement rather than
expected to be bitwise identical at a finite step size.

The options `n_gss != 1` and `r != 1` are generalized anisotropic extensions;
they must not be described as the Marin (2006) scalar law.  In particular,
`r = 1.4` makes systems on different `{111}` planes harden faster than systems
on the same plane.

Two implementation-domain details remain important:

- At exactly zero total slip rate the code uses `gss_sat_initial`, but the
  weighted slip rate is also zero, so the hardening rate remains zero.
- The implementation assumes the evolving saturation strength does not equal
  `gss_initial`; that equality would make the Voce ratio singular.  For
  `n_gss != 1` it also applies the exponent to the absolute value of the ratio,
  so users should keep the calibrated state in the intended `g <= g_s` domain.

## Parameter map for Marin's single-crystal Al case

| Marin symbol | MOOSE parameter | Value |
| --- | --- | ---: |
| \(C_{11}\) | `C_ijkl` | 108200 MPa |
| \(C_{12}\) | `C_ijkl` | 61300 MPa |
| \(C_{44}\) | `C_ijkl` | 28500 MPa |
| \(\dot\gamma_0\) | `ao` | 1e-3 1/s |
| \(m\) | `xm` | 0.01 |
| \(h_0\) | `h` | 28.4 MPa |
| \(g_0\) | `gss_initial` | 3.7 MPa |
| \(g_{s0}\) | `gss_sat_initial` | 37.8 MPa |
| \(m'\) | `xm_gss` | 5e-4 |
| \(\dot\gamma_{s0}\) | `ao_sat` | 5e10 1/s |

Marin gives Kocks angles `(180, 77.4, 26.6)` degrees for compression along
`[421]`.  The input uses the corresponding Bunge angles
`(270, 77.4, 63.4)` degrees expected by `ComputeElasticityTensorCP`.

## Inputs

- `marin_single_crystal.i`: one-element constitutive benchmark run to true
  compressive strain 0.6 at 1e-3 1/s, matching Marin's loading duration.
- `marin_bicrystal.i`: two perfectly bonded grains, no CZM, run to strain 0.05.
- `marin_polycrystal.i`: eight HEX8 grains with deterministic orientations, no
  CZM, run to strain 0.02.  It is a regression test, not an RVE claim.

Run from the repository root so `slip_systems_FCC.txt` resolves:

```text
./godzilla-opt -i marin_single_crystal.i
./godzilla-opt -i marin_bicrystal.i
./godzilla-opt -i marin_polycrystal.i
```

For a direct UMAT comparison, export Cauchy axial stress, true axial strain,
all twelve slip rates, and all twelve strengths at matched times.  Compare the
MOOSE single-crystal response to Marin's Fig. 4.14 target (about 62 MPa at true
strain 0.6), then repeat with successively smaller `dtmax` to separate time
integration error from formulation differences.

## Results from the one-element benchmark

Using the exact scalar mode (`n_gss=1`, `r=1`), the full run completed at true
strain 0.6 with an axial Cauchy stress magnitude of **55.02 MPa** and
`gss_0=25.58 MPa`.  This is about 11% below the approximately 62 MPa endpoint
read from Marin's Fig. 4.14.  The equation and parameter mapping are verified,
but this one-element result does not reproduce the full 14,976-element cylinder
boundary-value problem, its platen constraints, or its deformation
heterogeneity.

As a sensitivity check only, overriding `r=1.4` produced **61.65 MPa** at true
strain 0.6.  That agreement must not be called a Marin-law validation because
the plane-based latent interaction changes Eq. 2.47.  It is best interpreted as
evidence that the extra hardening can compensate for the missing specimen-scale
constraint in a one-element calculation.

## Sources

- E.B. Marin, *On the Formulation of a Crystal Plasticity Model*,
  SAND2006-4170 (2006), especially Eqs. 2.47-2.48, Eq. 3.39, Table 4.3, and
  Figs. 4.13-4.14.
- MOOSE documentation and source for `CrystalPlasticityKalidindiUpdate` and
  `ComputeMultipleCrystalPlasticityStress`.
