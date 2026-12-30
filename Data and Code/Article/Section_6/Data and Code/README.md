# Robust tuning under path uncertainty

The [article workflow](../../../README.md) creates an isolated copy before running this calculation. Use a writable copy of this entire section directory for the commands below. The reference directory and its file inventory must remain intact.

## Reconstruct the chapter

Keep the chapter directory intact. Run the following command from its root in a writable location.

```text
python -B "Data and Code/Rebuild.py"
```

Use Python with NumPy, SciPy, pandas, Matplotlib and Times New Roman. The default Windows workflow uses GDI for EMF output. On other systems the plotting scripts produce SVG and PDF. On Windows, setting `EXPORT_EMF` to `0` skips only EMF generation. No network access or running Office application is required. Keep assertions enabled. The driver checks the input and program digests in `Files.csv` before computation. It fixes the thread count and the Python hash seed and runs the modules in order. The calculations use deterministic searches.

All regenerated files go to `Data and Code/Rendered`. The supplied evidence remains in place. Each run replaces its own outputs. A nonzero exit code identifies a failed check. Compare only files from a completed run. To study new inputs, keep a separate copy, document the changes and update the corresponding checks and digests in that copy.

## Inputs and calculations

The two paths P and Q refer to different guide offsets on the same reference blade. The three cases are the unloaded pair and two pairs matched at their prescribed pretensions. Load indices 0, 100 and 500 identify the three cases in order of increasing tension. Use the dimensional tensions in the tables. The number in a load index does not denote kilonewtons. Route identifiers 0 and 1 denote P and Q. Where single letters are used, C identifies the grid with 576 elements and eight sidebands per side. F identifies the grid with 768 elements and ten sidebands per side.

- `Station.py` integrates the piecewise flexibility from the blade and path data, locates the branch switch and inverts the precision requirement. Compare `Sensor_thresholds.csv` with Table 5. `Reference_precision.csv` gives the contact value for an absolute error of 12 nm/N. The error bound must be strictly smaller than the threshold for separation.
- `Targets.py` reconstructs the model error margins, checks the stationary fits and transferred geometries, and compares individual and common performance targets. The input peak bounds describe numerical model outputs. The common reference is recomputed for each relevant grid and load.
- `Delivery.py` checks command rounding, sign combinations, full frequency coverage, leading corners, reduced stability bounds and complete command partitions. Compare `Delivery.csv` and `Design_rectangle.csv` with Table 6. Fixed failure concerns one command. Each other failure excludes the entire command rectangle.
- `Contrasts.py` computes the grid differences at identical joint commands, checks the delivered coefficients and all fixed-carrier comparisons, tests both decisions under a uniform model error at each tension and separates the interpolation bound from the strict corner bound in `Information_gain.csv`.
- `Figure_13.py` through `Figure_18.py` regenerate the panels from their local data folders. `Graphics.py`, `style.py` and `emf_backend.py` supply plotting and export functions. See each figure's `data_sources.csv` for panel assignments. Captions accompany the figures. The table captions and notes accompany the two table files. The two tables are editable in the manuscript.

The chapter package evaluates the decisions from the enclosed response bounds, frequency partitions and command covers. The underlying finite element solves are upstream calculations. Replaying the chapter does not repeat the full rotor solution. The 25 configurations, 54 carrier comparisons and 144 reduced systems are model cases. They share geometry and inputs.

## Units and interpretation

Displacement per unit force is in nm/N for sensor thresholds and in μm/N for peak gains. Positions are in metres and guide changes in millimetres. Commands use kN/m and kN s/m. Speeds and carriers use rad/s. Output columns ending in `pct` give percentages, `pp` refers to percentage points and `ppm` to parts per million. One percentage point equals 10000 ppm. A radius in ppm applies independently to stiffness and damping. A difference from the cap in ppm is signed and normalized by the nominal reference. Use full precision for decisions.

A realized command is evaluated at both paths and all required errors. For a path-specific rule, the path is known before realization. Under joint tuning, the same command is used on both grids at a given tension. The grids have distinct nominal references. A failure at a fixed carrier suffices to reject a command. Acceptance requires the response and corner bounds for the entire prescribed range.
