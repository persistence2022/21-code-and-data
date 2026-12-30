# Graphical abstract

The editable slide and the vector PDF are named Graphical_Abstract and are supplied alongside the manuscript. To reproduce them in a separate directory, keep the four data and artwork directories together. Run the following command from Data and Code on Windows with desktop Microsoft PowerPoint and the Python packages in requirements-office.txt.

```text
python -B run_all.py --task graphical-abstract --work ../../../work-abstract
```

Use a new work directory outside the supplied files. If the numerical and Office interpreters differ, set OFFICE_PYTHON or pass --office-python with the Office interpreter. The two outputs appear in the Graphical Abstract subdirectory of the work directory. Embedded workbooks hold the chart data. The geometry, connectors, text and chart annotations are PowerPoint objects. The difference in the first inertial cross moment is an editable equation.

## Inputs and interpretation

All paths below start in the numerical directory. The 5 MW comparison uses zero pretension, exact delivery of the stiffness and damping commands, 576 elements per blade and eight harmonics per side. The three rotor speeds are 0.75, 1.00 and 1.27 rad/s. The carrier band extends from 5 to 9 rad/s.

- The turbine is schematic. The taper follows input/chord5.csv. The inset uses the eight stations in anchor_results/locked/refined/geometry.csv. Longitudinal and transverse scales differ. The reflection amplitude is half the Euclidean distance between the two vectors of offsets. The blue and violet paths share seven lengths and the end segments. The first-mode projection and the two integrated compliances come from static.csv in the same directory.
- The left chart uses all positions in profiles.csv in that directory. Its ordinate is the static deflection on P minus that on Q per unit cable tension. The two annotated extrema are evaluated at the sampled stations. The positive maximum is also checked against station.csv. For the first inertial cross moment, the integrand is the product of this difference, the deflection under unit tip force and the blade mass per unit length. The sign is checked on the intervals in continuum_results/refined/branch.csv.
- The right chart uses peak_results/n576_H8_load0. The peak is the maximum edgewise tip displacement norm per unit force norm. For each common pair of stiffness and damping settings, take the larger of the two ratios of peak to reference, then minimize over the settings. The plotted excess in percent is one hundred times the amount by which the minimum ratio exceeds one. Under the first target the denominator is the optimum peak on the path being evaluated. Under the second it is the larger of the two optima for both paths. These are separate optimizations.
- The lower and upper bounds in optimum.csv are matched by settings to weights.csv and by reference to denominators.csv. The results are checked against peak_results/summary.csv. The bars use interval midpoints. The two endpoints of each numerical interval round to the same printed percentage. The embedded column chart workbook retains both bounds and the allowed excess. Decisions compare the full intervals to the limit.

Run `python -B evidence.py` from this program directory for the input checks and numerical bounds alone. The drawing uses the archived response fields and bounded optima. Solver instructions are in the parent directory.
