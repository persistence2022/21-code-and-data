# Figure 1

The native source is Figure_1.pptx in the numbered Figure_1 directory. In the full figure collection this directory is inside Main_Manuscript. Use the slide as a single drawing and keep the embedded workbook with it. Open the chart data to inspect the response curves and the worksheets for the rotor, offsets, time comparison and tuning coordinates.

Run the following from Data and Code with Python and assertions enabled.

    python -B Figure_1/check_figure.py

The comparison reads the actual PowerPoint drawing, chart data and embedded workbook. The panel links in Drawing.json identify each copy in this folder and its computational source. Run the artwork task to compare every copy byte for byte against those sources and the slide against the supplied master.

* In (a) the three tip forces have a combined norm of one newton. The arrows depict the phases of the blade forces relative to the hub. Opposite hub reactions cancel direct tower work. The chord distribution also sets the planform in (b).
* In (b) eight stations define seven segments on each path. The two profiles use opposite reflections. The physical coordinates and stationary readings are in geometry.csv and static.csv. The transverse scale is enlarged.
* In (c) all three elements connect the same cable port and support. The topology comes from the model.
* In (d) open markers compare 36 symmetric first-mode cases in cycle_checks.csv. The three stiffness and damping markers use the refined anchor search in optimum.csv. The harmonic coupling sketch shows adjacent frequency orders.
* In (e) the regions show the existence of a common tuning for a prescribed loss cap. Their areas and shapes are schematic. Use peak_bounds.csv, command_error.csv and separate_settings.csv at zero pretension and 1.20 m reflection amplitude. The cap is 0.1 percent above the larger of the two optimal gains. At fixed inertance the stiffness and damping errors range independently from minus 0.1 to plus 0.1 percent.
* In (f) select n576_H8_T500, retain and receiver 0. At each carrier take the largest response over the nine speed and loading combinations. Normalize each quantity by its own full-band peak on path P. The graph shows 57 carriers from 6.2 to 7.6 rad/s. Use envelopes.csv for the refined maxima. The design calculation uses the entire band from 5 to 9 rad/s and both paths. Elastic force and travel have separate maxima.

The plotted spectra in (f) use an individual cyclic load. The calculation of mixed loads combines complex coefficients at a common frequency, azimuth and speed. The four load families and their admissible inputs are in operating/results/allocation.csv.
