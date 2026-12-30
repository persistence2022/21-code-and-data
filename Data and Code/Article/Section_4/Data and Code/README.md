# Matched cable paths and tuning transfer

The [article workflow](../../../README.md) creates an isolated copy before running this calculation. Use a writable copy of this entire section directory for the commands below. The reference directory and its file inventory must remain intact.

## Rebuilding the displays

Retain the relative positions of `Figures`, `Tables` and `Data and Code`. Run the following command from `Data and Code` using Python with NumPy, pandas and Matplotlib. Times New Roman is required for the figure labels. The Windows drawing backend also writes enhanced metafiles.

```text
python -B Rebuild.py
```

The script writes to `Rendered` and leaves the supplied data and artwork untouched. For one figure, run the corresponding script such as `python -B Figure_9.py`. Run `python -B Tables.py` for the tabular results alone. The table script compares its output with all three supplied CSV files and stops on a discrepancy. Numerical display uses decimal rounding for the settings and outward rounding for interval endpoints. The scripts draw from numerical solutions and do not repeat the rotor optimization.

## Figure inputs

- Figure 7 uses the six-guide configuration at a reflection amplitude of 1.20 m. In `geometry.csv`, profile 0 is P and profile 1 is Q. Coordinates and moment arms are in meters. Transverse force is normalized by cable tension. Position and guaranteed displacement separation are in meters and nanometers per newton. In `transfer.csv`, use method 0. The owner supplies the setting and the receiver supplies the individual optimum. Owner 2 denotes the joint design. The joint bounds in `optimum.csv` are gain ratios. Subtract one and multiply by 100 to obtain percentage loss.
- Figure 8 uses the unrounded geometry. Strings in `sign_cases.csv` list the signs of the transverse increments from guide 1 to guide 6. The letter m denotes a negative increment and p a positive increment. The radii in meters apply independently to the five internal lengths. The step counts refer to sign patterns. In `admissible_examples.csv`, rows with a first indicator of 1 form the additional path in panel (c). A signed reaction is positive in the direction of increasing offset.
- Figure 9 uses the sampled continuation in `path.csv` and the enclosing intervals in `inclusion.csv`. The normalized inertial difference is measured in nm s²/(N m). The value at zero is a limit. The transfer columns in `amplitude.csv` use the setting owner followed by the receiving path. The 1.20 m setting is held fixed across amplitudes in panel (d). In `focus.csv`, panel (c) uses amplitudes from 0.75 through 0.81 m. Horizontal shifts affect only the drawing.

## Table inputs

- Table 2 uses both profiles in `Figures/Figure_7/data/geometry.csv`. Rounded coordinates are for display. The column M_m is the signed moment per unit tension.
- Table 3 uses `Tables/data/Matched_settings.csv`. The three finite element readings are the modal projection and the two compliances. For each reading, divide the value on P by the value on Q and subtract one. The largest absolute result measures mismatch. Stiffness and damping are in kN/m and kN s/m. The last two columns give upper bounds from evaluating the printed coefficients on each path. The two joint ratio columns use full precision.
- Table 4 uses `Tables/data/Grid_comparison.csv`. Each pair of optimum bounds refers to the receiving grid. The last two columns identify the setting transferred at the same amplitude. The entry H is the harmonic order on each side. The suffix pct denotes a percentage. The comparison level of 0.1% is a numerical design criterion.

## Artwork

The SVG files retain editable text and paths. Keep the SVG image relationships when combining the chapter in Word. The companion PDF and EMF files have the same panel geometry. Use the SVG or its vector PDF counterpart when the document exporter converts an inserted EMF to pixels.
