# Data for the coupled rotor and inerter model

The [article workflow](../../../README.md) creates an isolated copy before running this calculation. Use a writable copy of this entire section directory for the commands below. The reference directory and its file inventory must remain intact.

Keep this folder beside the Figures and Table folder. Run the following commands from this folder. The scripts write separate outputs to the Rendered folder and leave the inputs unchanged.

    python Table_1.py
    python Figure_4.py

The table script uses the Python standard library. The figure requires NumPy, pandas, Matplotlib and an installed copy of Times New Roman. The Windows graphics backend also writes EMF. PDF and SVG are generated directly from the plotting objects. On Windows, setting the environment variable P21_EMF to 0 skips EMF output. Device dimensions in EMF records can vary between displays.

## Rotor geometry and cable loading

The editable drawings for Figs. 2 and 3 are PowerPoint slides. Figure 2 defines the sign conventions and the three input patterns. In the table of guide coordinates for Fig. 3, profile 0 denotes the cable with a turn and profile 1 denotes the straight cable. Coordinates and bending arms are in metres. The force components and the resultant are divided by tension. The section moment per unit tension is in metres. The two arm values describe the adjacent segments. A zero outside the end anchors denotes the absence of another segment. Drawings with an enlarged transverse scale should be read using the numerical coordinates.

## Flexibility

Figure 4 uses three CSV files. The eight subdivisions in each of the 48 span intervals give 384 elements. In span.csv, fixed equal to 1 denotes the constant arm and 0 denotes the taper. The density is in inverse newtons and the cumulative fraction runs from the root. The zero density of the taper at the tip is omitted only from the logarithmic plot. In ports_basis.csv, paths 1 and 2 denote the constant arm and the taper. The cumulative fraction is plotted against the number of bending modes. In static_flexibility.csv, fraction is the constant-offset fraction. The columns polynomial and mesh contain residual compliances in metres per newton. The column loading is the modal result multiplied by the nominal cable stiffness. The ratio of loading to mesh recovers this common stiffness for the integral curve.

## Mechanical parameters

Table_1.py reads rotors.csv and Operating_conditions.json. It converts dimensional quantities to the displayed units, rounds only the output and checks all rows against Table_1.csv. The speed unit is radians per second for the smaller rotor and revolutions per minute for the larger rotor. Both carrier bands use radians per second. The frequency obtained from the reference polynomial is used for scaling. The damping model uses the stationary frequency of the discrete beam.

These scripts reproduce the figure and table from their numerical inputs. They do not carry out the rotor optimization.
