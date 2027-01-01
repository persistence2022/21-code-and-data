# Numerical evidence for the supplementary analyses

Keep this folder beside `Figures`, `Tables` and `References`. Relative links and content checks use that layout. All text files use UTF-8. CSV headers identify the quantities. The working data are numerical model inputs and computed responses. [Input sources](Input_sources.md) explains the structural profiles, their transformations and the comparison records. The [data dictionary](Data_dictionary.md) gives units, indices and the scope of the individual studies. [Files.csv](Files.csv) identifies the files supplied here by relative name, byte count and SHA-256 digest.

## Check the results

From this directory run the following command with Python and assertions enabled. This check uses only the standard library.

```powershell
python -B -X utf8 .\Verify.py
```

The first two lines give the number of matching source files and the full inventory count. A CSV table follows with 81 tests of the article and Sections S1 to S21. Each row reports the computed quantity, the comparison rule and the input files for that group of checks. A missing file, a changed digest or a failed test stops the calculation. Resolve the cause before interpreting subsequent results. Leave the manifest unchanged.

The calculations use the stored full precision of each input. For printed values, the tolerance is half a unit at the last reported place with a small floating point allowance. Directional bounds use the specified inequalities. Decimal comparisons preserve the ordering of close limits. A setting can recur in several analyses. Count each combination of inputs and loading once when pooling the numerical comparisons. In particular, the two travel studies share 1104 cases.

The device comparison in [Verify.py](Verify.py) calls [Gravity.py](Gravity.py) to assemble the coupled equations for the 432 terminal and force records in [demand.csv](numerical/results/demand.csv). Each calculation uses the stored carrier and sector. A discrete average over 64 azimuths integrates the squared response exactly for the retained orders. The result reports the norm of the harmonic coefficients followed by the lower and upper bounds on the maximum amplitude at one device over 4096 azimuths, the rotor speed and carrier in rad/s and the signed sector index. The first entry uses micrometres per newton for travel and the second uses newtons per newton for force. The band search for the matched paths uses separate carriers for the two device limits.

## Recreate the figures and tables

Use Windows, Times New Roman and a Python environment with the packages in [requirements.txt](requirements.txt). Use the interpreter directly if several Python environments are installed. Choose a new, empty directory outside the complete data package. This example uses a separate directory three levels above the working folder.

```powershell
$work = Join-Path (Split-Path -Parent (Split-Path -Parent (Get-Location).Path)) ('RotorOutputs_' + [guid]::NewGuid().ToString('N').Substring(0,8))
python -B -X utf8 .\Rebuild.py --work $work
```

[Drawing.json](Drawing.json) maps numerical inputs to their working names and gives the program order and output paths. Each program reads the corresponding result tables. The driver uses one numerical thread and sets the temporary and Matplotlib directories inside the work folder. The numerical source files and the published artwork remain unchanged.

Read `Comparison.csv` in the output directory. The 250 rows cover 73 quantitative figures in SVG, PDF and EMF, two native PowerPoint illustrations with their PDF, EMF and SVG exports and 23 tables. The driver verifies table data. The supplied captions and table notes are in [Captions.csv](Captions.csv). Rebuilt files appear under `Supplement`. PowerPoint is needed to edit Figs. S8 and S38. The driver preserves those two illustrations and verifies their digests. It generates the remaining figures from numerical records. A change in an SVG, PDF or table stops the comparison. For EMF, [Vector_check.py](Vector_check.py) also compares record types, sizes and contents after masking device dependent bounds and device dimensions. The frame, curves, paths, text and drawing commands remain in the comparison. The count of differing records is reported separately. Exact binary matches require consistent fonts and graphics libraries.

The article program for Fig. S63 is [joint_display.py](checks/joint_display.py). It draws the comparison of the two grids and the recalibrated tolerance bounds from all five source links in [Drawing.json](Drawing.json). Panels (e) and (f) use the additional calculation in [calibration](calibration/). See the [reproduction guide](Reproduction.md#curvature-and-damping) for the input choices and the test of the integer limits.

For Fig. S39 the first four panels use all 108 source rows. The final two use the 90 distinct solutions in [curves.csv](gravity/curves.csv). The plotting routine first compares both peak gains by physical setting. For panel (e), multiply the positive odd contribution and the negative of the even change by one million. Panel (f) uses the refined shift minus the original shift. Multiply the difference of the two percentages by ten thousand to obtain parts per million.

The [figure map](numerical/Figure_map.csv) gives the printed number and solver identifier. Use the rows with location SI. The section and first_topic fields distinguish the location of the caption from the first discussion. The panels field lists the letters in the manuscript. The supplementary workflow collects the figures and tables identified by an S number.

The table files contain one row per table row and may contain line breaks within quoted cells. Use a CSV parser. Inline mathematical expressions in these files are typesetting sources for the editable Word equations. The caption and explanatory notes accompany each table in the supplement.

## Recompute the effect of periodic gravity

[Gravity.py](Gravity.py) solves the first-mode system for Section S8.1 directly. Use the numerical Python environment listed below. Choose two new work folders outside this supplement. The short test and full run read the same inputs.

```powershell
$outer = Split-Path -Parent (Split-Path -Parent (Get-Location).Path)
python -B -X utf8 .\Gravity.py --smoke --work (Join-Path $outer 'RotorShortTest')
if ($LASTEXITCODE -ne 0) { throw 'Check the short calculation' }
python -B -X utf8 .\Gravity.py --work (Join-Path $outer 'RotorHarmonics')
if ($LASTEXITCODE -ne 0) { throw 'Check the sector and parameter values' }
```

The direct solution uses the first shape in [shapes.csv](numerical/input/shapes.csv) and the columns of [blade5.csv](numerical/input/blade5.csv) for radius, line mass and edgewise rigidity. It integrates the squared shape derivative from the root to each mass element and uses 12 Gauss points on each station interval. The [speed sweep](numerical/results/speed_sweep.csv) supplies fixed settings. Only the command and operating parameters enter the new response calculation. The [reference responses](numerical/results/gravity_bounds.csv) enter the subsequent comparison. The guard for the projections is a relative difference of 3e-11. Both peak gains use a relative tolerance of 5e-10. The two fractions use an absolute tolerance of 5e-10.

[Projection](gravity/projection.csv) compares 14 physical coefficients. [Curves](gravity/curves.csv) gives one row per distinct setting, speed and cyclic load. The first five columns identify inertance ratio, stiffness in N/m, damping in N s/m, rotor speed in rad/s and cyclic index. The methods field lists the equivalent tuning rules. Repeated settings are identified by equality of their binary double precision inputs. [Comparison](gravity/comparison.csv) reports errors against all 108 reference rows, including repeated settings. A new full run writes the same three tables to the work folder.

| Curve field | Interpretation |
|---|---|
| no_gravity, full | Separate peak gains in μm/N, with zero and nominal periodic gravity |
| omega_no_rad_s, omega_full_rad_s | Respective maximizing carriers in rad/s |
| max_relative_change, odd_fraction | Largest absolute relative change at a fixed frequency and largest odd component norm divided by the full norm |
| change_pct | Signed relative change in the peak, in percent |
| odd_sq, even_change_sq | Squared odd norm and change in squared even norm at the full peak frequency, each divided by the squared peak gain without modulation |
| frequency_shift_sq | Change in the unmodulated squared gain from its own maximum to the frequency of the full maximum, on the same scale |
| total_change_sq, closure_error | Relative change in squared peak gain and absolute error in the sum of the three terms |
| even_at_original_sq, odd_at_original_sq | Even change and added odd component at the frequency of the unmodulated peak, with the same denominator |
| max_residual, parity_error | Largest scaled equation residual and relative error after reversing the modulation and the odd blade coefficients |

Unprefixed results use 801 equally spaced carriers. The prefix `fine_` selects 1601 carriers. The solver keeps the terminal and allowed tower harmonics in the complex matrix. The residual denominator is the matrix Frobenius norm times the solution norm plus the norm of the forcing vector. The residual, parity and squared norm checks use limits of 1e-12, 1e-9 and 3e-12, respectively. The two grids compare sampled maxima for the given commands.

## Computational conditions

The numerical and drawing calculations use the following environment. The numerical checks use double precision unless the specified enclosures, decimal comparisons or rational operations require another representation.

| Component | Environment |
|---|---|
| Host | 64-bit Windows |
| Interpreter | Python |
| Numerical work | NumPy, SciPy, pandas and mpmath |
| Drawing | Matplotlib and fontTools |
| Native beam and tower calculations in the full calculation | MATLAB |
| Native illustration and document editing | Microsoft PowerPoint and Word for Windows, Times New Roman and Cambria Math |

## Inputs to the full solver

The ten structural and comparison inputs are in [numerical/input](numerical/input/). The [input inventory](numerical/config/inputs.csv) identifies them individually. The [study settings](numerical/config/study.json) specify SI units, seed 215021 and one numerical thread per process. The reference rotor speeds are 0.75, 1.00 and 1.27 rad/s. The main carrier band is 5 to 9 rad/s. Use the mesh, harmonic cutoff, path, tension, command and receiver specified for each comparison. Each sideband cutoff counts orders on one side of the carrier.

The [main workflow](README.md) and [solver commands](Reproduction.md) describe the new calculation, its independent controls and the comparisons with the stored numerical records.

## Sections S18 to S21

See [the operating calculations](Operating.md) for the force and reaction boundary, matched-carrier decomposition, joint uncertainty, calibration, phase selection, periodic integration and resolution studies. Tables S18 to S23 are generated by [operating_tables.py](design/operating_tables.py). The six associated figures run from S70 to S75. Section S21 compares the value of the two measurements using the same true inertance range for all strategies. Table S23 tests the effect of updating the nominal reference after damping calibration.
