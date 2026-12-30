# Figure 1 data

The editable drawing is in `Figures/Figure_1/Figure_1.pptx`. The PDF and EMF use the same slide. Word embeds the SVG at the aspect ratio of the complete slide.

## Panel a

The three rows show collective, lower travelling and upper travelling harmonic loads. Phase angles in blade order are (0, 0, 0), (0, 120, −120) and (0, −120, 120) degrees. Arrows show phase. The combined force norm is 1 N.

## Panel b

`geometry.csv` contains eight stations for each path. Profiles 0 and 1 denote P and Q. Station numbers run from 0 at the root to 7 at the tip. The four interior stations 2 through 5 differ between paths. Each path has seven straight segments. The two terminal segments coincide.

The columns `x_m`, `e_m` and `chord_m` give span position, offset and chord in metres. The span fraction is `eta`. The components `fx` and `fy` and the magnitude `resultant` are forces divided by tension. The moment per unit tension `M_m` and the projected arms `arm_left_m` and `arm_right_m` have units of metres. The drawing enlarges the transverse coordinate. The reflection amplitude is half the Euclidean distance between the two vectors of offsets.

## Panel c

`optimum.csv` gives three markers for a pair with a reflection amplitude of 1.20 m and zero pretension. The columns `k_kNm` and `d_kNsm` give spring stiffness in kN/m and viscous damping in kN s/m. The two individual optima have owner codes 0 and 1. Their lower and upper bounds refer to peak tip displacement per unit force in μm/N. Owner 2 denotes the common setting that minimizes the larger of the two ratios of peak gain to the corresponding individual optimum. Its bounds are dimensionless. Subtract one before converting this ratio to percentage excess.

The square in the diagram illustrates tuning relative to the individual optima. A single cap based on the larger of those optima defines a different design problem. The decision bounds for the two criteria are reported in Section 6. The figure uses the settings of the matched pair in Section 4.

## Checking the drawing

Keep the folder structure and run `python check_figure.py` from this directory. Only the Python standard library is required. The check reads the native slide without starting PowerPoint. It tests 9 phase arrows, 16 station records, the cable polylines and 3 tuning markers. It also computes the segment lengths and forces and moments per unit tension from the station coordinates. The position tolerance is 0.002 pt. The tolerance for each numerical match is 1e-12 in the stated units. A change to a shape name, a coordinate transform or a data value can trigger a check failure. This comparison checks the drawing against the supplied numerical results. It does not solve the rotor equations.
