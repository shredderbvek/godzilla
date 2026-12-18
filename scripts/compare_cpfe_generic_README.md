# Generic CPFEM CSV comparison and plotting

`compare_cpfe_generic.py` compares **Abaqus and MOOSE** histories for **single-crystal, bicrystal, and polycrystal** simulations. The same command can process multiple cases, chosen with CLI flags. It does not need Abaqus or MOOSE installed, only exported CSVs.

## 1. Install

```bash
python3 -m pip install --user numpy matplotlib
```

If using a virtual environment, omit `--user`.

## 2. Single crystal

```bash
python3 compare_cpfe_generic.py \
  --abaqus abaqus_results.csv --moose moose_results.csv \
  --name single --kind single single \
  --slip-map marin --outdir results --format both
```

For the original Marin benchmark, `--slip-map marin` applies the twelve-system FCC correspondence and signed-rate adjustments provided in this project. For **other** slip-system files use the default `--slip-map identity` unless you have independently checked the numbering and signs.

## 3. Bicrystal or polycrystal with **macroscopic** history CSVs

```bash
python3 compare_cpfe_generic.py \
  --case bicrystal bicrystal_abaqus_macro.csv bicrystal_moose_macro.csv \
  --kind bicrystal bicrystal \
  --outdir results

python3 compare_cpfe_generic.py \
  --case poly poly_abaqus_macro.csv poly_moose_macro.csv \
  --kind poly polycrystal \
  --outdir results
```

A minimal macroscopic CSV for each solver has:

```csv
time,true_compressive_strain,true_compressive_stress
0,0,0
1,0.001,8.1
2,0.002,8.3
```

The two files can have **different adaptive time grids**. The script aligns histories by a shared true compressive strain interval (or use `--x time`). Optional `gss_0`, `gss_1`, etc., and more stress fields are accepted; for 12-system Marin outputs, all 12 GSS and rate columns are recognized.

The stress input can instead be called `stress_zz`, `sigma_zz`, or `S33`, in which case the script negates it to obtain **positive compression**. If your convention differs, use `--stress-as-is`. The strain input can instead be `LE33` or `strain_zz`, where compression-negative values are negated by default; note that element-local strain is NOT necessarily a macroscopic strain. A single global strain repeated at each output time is necessary for stress-vs-global-strain plots.

## 4. Analyze multiple cases simultaneously

```bash
python3 compare_cpfe_generic.py \
  --case single single_abaqus.csv single_moose.csv \
  --kind single single \
  --case poly poly_abaqus.csv poly_moose.csv \
  --kind poly polycrystal \
  --slip-map marin --outdir all_cases --format both
```

Outputs include `all_cases/overview_all_cases_stress.{png,pdf}` and `all_cases/overview_metrics.csv`, plus independent folders for `single` and `poly`. `--slip-map marin` is used for single-crystal system-specific plots only. Do not assume that other slip files share that correspondence.

## 5. Grain-wise comparisons (optional)

If your macroscopic CSVs contain one row per frame, export a **separate long-form CSV per solver** with at least these columns:

```csv
time,grain_id,IVOL,true_compressive_stress,gss_0,slip_rate_0
0,1,0.75,0,3.7,0
0,2,0.25,0,3.7,0
1,1,0.75,15,3.9,0.001
1,2,0.25,17,4.0,0.002
```

Real data may contain any number of integration-point rows per grain per time. Include `IVOL` or another integration-point volume column to ensure volume-weighted averages. Add as many `gss_<k>` and `slip_rate_<k>` columns as you have available.

```bash
python3 compare_cpfe_generic.py \
  --case poly poly_abaqus_macro.csv poly_moose_macro.csv \
  --kind poly polycrystal \
  --grain-case poly abaqus_grain_ip.csv moose_grain_ip.csv \
  --max-grains 12 --outdir poly_figures --format both
```

The per-grain plots are against **time**, since local grain strains may differ. It outputs all matched grain metrics to `grain_metrics.csv` and plots the first `--max-grains` matched grains. If grain IDs differ across the models, use:

```csv
abaqus_grain,moose_grain
1,17
2,35
```

```bash
# append to the command
--grain-map poly grain_mapping.csv
```

Alternatively, the files supplied directly under `--case` may themselves be **long-form** grain/IP data with `grain_id`, `time`, `IVOL`, a scalar stress, and **consistent global strain**. In that case the script creates the macroscopic and grain-wise comparisons automatically. If no global strain is available, use `--x time` or provide separate macroscopic CSVs.

**Important:** A global or volume-averaged signed slip rate is *not* a valid measure of polycrystal slip activity, because signed rates can cancel across grains. The script suppresses macro-only multigrain rate plots. From long-form records it first computes the local sum of absolute slip rates, then volume averages that scalar.

## 6. Extra options

```bash
--x strain                 # default; or 'time'
--npoints 501              # shared interpolation stations
--format png               # png, pdf, both
--dpi 220                  # raster quality
--extra-field stress_xy    # plot extra identically named numeric field
--height 1.0               # derive true strain from disp_z when needed
--stress-col MY_STRESS      # common custom stress name
--strain-col MY_STRAIN      # common custom strain name
--time-col MY_TIME          # common custom time name
--grain-col MY_GRAIN       # grain ID field
--weight-col MY_IVOL       # per-integration-point volumes
--assume-equal-volume      # permits equal row weighting when no IVOL (caution)
--max-grains 8             # max plotted grains; metrics include all matches
--top-slip 4               # number of active systems plotted for single crystal
```

Run `python3 compare_cpfe_generic.py --help` to see all flags.

## 7. Output interpretation

Per-case outputs include:

- `01_stress.png`: stress–strain or stress–time overlap
- `02_stress_error.png`: MOOSE minus Abaqus
- `03_gss.png`, `04_gss_error.png`: mean slip-system resistance and discrepancy when GSS columns exist
- `05_total_abs_slip_rate.png`: local/aggregate absolute slip rate, **only when physically meaningful**
- `05_dominant_slip_rates.png` and `06_all_slip_rates.png`: **single-crystal only**
- `07_grain_stress.png`, `08_grain_gss.png`, `09_grain_slip_activity.png`: grain-wise plots when grain data are available
- `metrics.csv`: stress/hardening/slip RMSE, peak-normalized RMSE, final discrepancies
- `grain_metrics.csv`: grain-wise metrics when available
- `aligned_results.csv`: interpolated Abaqus/MOOSE values and differences

For `--format both` each figure has **PNG and vector PDF** versions.

### Caveats

- Run the Abaqus ODB extractor in Abaqus Python **before** using this script. The script takes **CSV**, not `.odb` or `.e`/Exodus files.
- Export macroscopic stress and strain consistently. Averaging grain-wise local strain is not a substitute for the imposed global strain.
- Both data sets should use the **same stress units** and a common sign/frame convention.
- Volume weighting across grain/IP data requires `IVOL` or equivalent. The optional `--assume-equal-volume` is only appropriate when equal volume per row is justified.
- The integrated mean GSS is a descriptive aggregate; it does not replace grain-resolved validation or local field comparison.
- This script compares exported numerical results; it does not prove discretization convergence or constitute independent material-model validation.
