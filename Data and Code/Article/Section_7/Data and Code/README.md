# Device sizing under force and travel limits

The [article workflow](../../../README.md) creates an isolated copy before running this calculation. Use a writable copy of this entire section directory for the commands below. The reference directory and its file inventory must remain intact.

## Reproduce the chapter

Keep the chapter directory intact. In a writable copy, run this command from the directory containing the chapter document.

```text
python -B "Data and Code/Rebuild.py"
```

Use Python with NumPy, SciPy, Matplotlib and Times New Roman. On Windows the driver also draws an enhanced metafile with the native graphics interface. Setting `EXPORT_EMF` to `0` disables this step. Other systems produce PDF and SVG. The numerical calculations require no network connection or Office process. Leave assertions enabled. The driver checks the relative paths and SHA-256 digests in `Files.csv` before reading the inputs. It uses one numerical thread per library, a fixed hash seed and deterministic searches. A nonzero exit status indicates a failed check.

Regenerated results go to `Data and Code/Rendered`. The driver replaces its own generated outputs and preserves the inputs, the supplied plot and the printed table. Use the results of a completed run. Copies on different systems can have different font metrics, device bounds and rendering metadata.

## Inputs and physical conventions

The supplied data are frequency response calculations for one rotor. Each case identifies a beam discretization, a harmonic cutoff and a prestrain. Commands specify physical stiffness and damping. The pair of paths shares one command. Cases at the same physical command and resolution are counted once. The field `paired` identifies the original comparisons. The fixed joint command is labelled `joint` on the reference grid and `reference` when transferred to other grids. The label `retain` denotes the unloaded calibration.

The fields `n`, `H` and `micro` give the element count, orders on each side of the carrier and prestrain in microstrain. Use the supplied force in N to convert prestrain to a reported tension in kN. The fields `k_kNm` and `d_kNsm` are in kN/m and kN s/m. The two receivers, numbered 0 and 1, are P and Q. The sectors numbered 1, 2 and 3 are collective, lower travelling and upper travelling. A channel code consists of C, L or U and the speed index 1, 2 or 3 for 0.75, 1.00 or 1.27 rad/s. The identifier strings instead count the speed index from zero. Channel assignments use the sector and speed columns.

The input has unit norm across three blade tips. Each cyclic input acts separately. The fields `tip`, `elastic` and `stroke` give tip displacement gain, elastic increment and terminal travel. Device gains are in N/N and μm/N. The columns in `demand/exchange/paired_spectra.csv` already have the single-blade normalization. Convert travel from μm to m before applying the complex terminal relation. Frequencies are angular frequencies in rad/s. A ratio in N/μm has the same numerical value in MN/m. For travel allowance in μm, multiply the admissible input per unit allowance by this value to recover the tip force norm in N.

The five tables under `Figures/Figure_19/data` supply the plot and the peak summaries. Other inputs are organized under `Data and Code/Inputs`. Their interval endpoints are numerical bounds for the specified finite systems. Differences across meshes include rematching. The cases describe numerical comparisons on the same rotor. The chapter driver starts from response coefficients, peak enclosures and frequency intervals. Recomputing the underlying beam and rotor solutions requires the full study solver and the mechanical input files.

## Calculations and outputs

1. `Comparisons.py` reconstructs peak contrasts and joins order selections by the path pair and the signed orders actually retained. `Limit_shifts.csv` and `Order_pairs.csv` separate sample, interval and independent peak comparisons. The latter file distinguishes effects outside the refined span from changes that persist under separate maximization.
2. `Limits.py` treats decimal endpoints as rational numbers. It retains common maximizers exactly and rounds bounds outwards for export. `Controlling_channels.csv` records the leading channels by path. `Channel_pairs.csv` tests the four pairings of the two candidate channels. `Searches.csv` compares the switches at the tip peaks, in the selected channels and over the full band. `Common_interval.csv` gives bounds on the two ends of the intersection. `Admissible_inputs.csv` records both the selected constraint and the input error. The label `tip` fixes each path at its tip maximum, `freq` varies the frequency in its governing tip channel and `band` searches every channel.
3. `Evidence.py` reconstructs `Table_7.csv` from the unrounded bounds and checks every byte against the supplied table. It also writes `Peak_locations.csv`, `Peak_ranges.csv`, `Impedance.csv` and `Solver_comparisons.csv`. The last two tables check frequency ordering and the reported equation and coordinate discrepancies. Comparisons use dimensionless ratios before conversion to percentages or parts per million.
4. `Spectra.py` reconstructs the single-blade envelopes by Fourier summation and local refinement of candidate angular maxima. It checks the signed-frequency multiplier, exchanges normalized magnitudes and phases, and compares individual and paired sideband additions and deletions against stored intervals. `Exchanges.csv` gives the additive decomposition on a logarithmic scale. `Sidebands.csv` gives contrasts in parts per million. Selections act on the output from the full harmonic solution.
5. `Figure_19.py` uses `style.py` and, on Windows, `emf_backend.py` to draw the figure. The output directory `Rendered/Figure_19` contains the vector formats, plotting data, their digests and measured layout information. Marker offsets within each speed group separate the three discrete inputs. Thin bars indicate the ranges across settings. The remaining tabular outputs are in `Rendered/Tables`.

The table reports interval midpoints to four decimal places. Use the bounds in `Searches.csv` and `Common_interval.csv` for threshold comparisons. An allowance ratio inside a threshold enclosure requires more precise bounds before assigning a unique active constraint.
