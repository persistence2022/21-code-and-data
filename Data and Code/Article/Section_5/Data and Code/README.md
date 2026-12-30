# Rotating response and transfer of absorber settings

The [article workflow](../../../README.md) creates an isolated copy before running this calculation. Use a writable copy of this entire section directory for the commands below. The reference directory and its file inventory must remain intact.

## Running the analysis

Keep the Data and Code and Figures directories next to each other. In Data and Code, run

```text
python -B Rebuild.py
```

The entry point runs the calculations before drawing the figures. It requires Python, NumPy, pandas, Matplotlib and Times New Roman. Use Windows for native EMF output. PDF and SVG use the noninteractive Matplotlib backend. The environment setting `EXPORT_EMF=0` skips EMF on Windows. Run Python with assertions enabled. Calculation and drawing output goes to Rendered. The input files remain unchanged. No network service or random sampling is used.

For a numerical replay with NumPy alone, run `python -B Receptances.py` followed by `python -B Peak_bounds.py`. For a single figure, run the corresponding script, such as `python -B Figure_11.py`. Each drawing script takes its inputs from the data directory of that figure. Edit the drawing script or the text and paths in the SVG for layout changes.

## Calculation boundary

These calculations start with simulated blade receptances before tower and device feedback, together with numerical band and design bounds. They evaluate the coupled response, reconstruct the signed gain contributions and combine bounds for the transfer decisions. Mesh assembly, frequency interval subdivision and optimization over the design domain precede these inputs. Use the rotor model and its numerical routines in the study data for those upstream operations.

## Receptance calculations

The rows of Inputs/Port_conditions.csv index paired arrays in Inputs/Blade_receptances.npz. The first row corresponds to U001. Array axes are path, response and load. Path indices zero and one denote P and Q. The remaining axes follow harmonic order from minus H to plus H. Each harmonic contains the tip, cable and tower participation coordinates in that order. The first two coordinates are displacements in metres with forces in newtons. The last is the blade displacement projected onto the tower coupling vector in kilogram metres with a conjugate acceleration in metres per second squared. Cable coordinates include the geometric scale. The complex arrays preserve the signed harmonic response.

Omega is rotor speed and omega is carrier frequency, both in rad/s. Sectors 1, 2 and 3 are collective, lower travelling and upper travelling. M_T, D_T and K_T are the effective tower mass, damping and stiffness in kg, N s/m and N/m. The cable stiffness k_c is in N/m. The cable mass coefficient m_c and inertance m_i are in kg. Multiply k_kNm and d_kNsm by 1000 to obtain N/m and N s/m. Initial tension is zero for the receptance arrays.

Receptances.py implements Eqs. (29) to (34). It solves first for the response including tower feedback and then for the controlled response. A second solve retains both tower and device coordinates. Transposes enter the symmetric matrix decomposition. A Hermitian product projects the two terms onto the sum of the two tip response columns. All signed changes subtract Q from P.

The band group contains two sweeps of 162 carriers. The two rows flagged by peak give the endpoint comparisons. The switch group contains 32 additional paired evaluations at two speeds on four discretizations. At each speed and discretization, the reference path selects a carrier for each sector. Combining the two upper and two collective carrier choices gives four comparisons. The 34 points used for the retained-coordinate comparison comprise the switch group and the two flagged rows. The program also reports the maximum over all 356 pairs. The fully assembled feedback solve and the low-rank calculation can differ at roundoff level.

Rendered/Analysis/Gain_components.csv gives the contributions and the two path gains in micrometres per newton. Sector_contrasts.csv gives differences of upper minus collective gains in the same unit. The correction is the difference after separate maximization minus the difference at matched carriers. Figure 11(f) multiplies this correction by 1000 to report nanometres per newton. Absolute agreement with the input gain and contribution columns is checked to within 1e-8 micrometres per newton. The relative matrix and normalized gain checks use a numerical tolerance of 1e-10.

## Sector peaks and tuning decisions

The code uses bounds on the continuous carrier band from 5 to 9 rad/s at discrete rotor speeds. Intervals describe numerical bounds. The comparisons share models, settings and carriers. Counts describe deterministic combinations.

- Figure 10 uses channels.csv. Owner 2 is the shared setting. Owners 0 and 1 are the individual settings for P and Q. The four nested speed sets retain 1.00 rad/s. Individual_and_joint.csv gives the original optimum bounds for each path and the shared ratio. Speed_sets.csv contains the corresponding reference calculations for each speed set. Sector_bounds.csv records the band bounds and the multiblade response at each selected peak carrier. Peak_bounds.py writes Sector_ordering.csv, Coordinate_comparison.csv and Nested_speeds.csv.
- Figure 11 uses port_sweep.csv, its two selected rows in port_witness.csv and the gap comparisons in contrast_check.csv. Receptances.py checks the plotted quantities against the response reconstructed from the arrays.
- Figure 12 uses G for periodic gravity and T for tower motion. Digits 0 and 1 indicate an omitted or retained term. Spin stiffening remains active. The row of the transfer matrix identifies the receiver and the column identifies the design. The reference optimum is always that of the receiving path. Exchange_bands.csv supplies three sectors at three speeds per path and setting. Path_peaks.csv gives the corresponding individual denominators. A scan is indexed within its receiving model. The display group applies the printed coefficients. The exchange group uses the full coefficients from the chosen models. Peak_bounds.py computes Exchanges.csv, Additional_loss.csv and Retuned_effects.csv. The tolerance on these loss comparisons is 1e-9 percentage points.
- Stationary_readings.csv contains the two paths at two initial tensions on two meshes. The field role selects P or Q. The original offsets stay fixed. The outputs in Pretension_readings.csv give P divided by Q minus one in parts per million. In preload.csv, preset denotes retention of the setting for zero tension and joint denotes retuning. Figure 12(f) uses the 576-element results and the zero-tension entries in cells.csv.
