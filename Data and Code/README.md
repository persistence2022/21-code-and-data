# Cable path identifiability and the transfer of inerter tuning in rotating wind turbine blades

This directory holds the structural inputs, solver, computed responses and figure programs. The main entry point is [run_all.py](run_all.py). Keep this directory next to Figures, Tables and References. [Files.csv](Files.csv) contains the relative paths, byte counts and SHA-256 digests for these four directories except the inventory itself. Extract the complete directory tree before running the programs. Preserve UTF-8 text and CSV line endings.

[Captions.csv](Captions.csv) links each figure and table to the corresponding English caption and file location. Subscripts and superscripts in the text export use underscores and carets. Use the Word equations for the typeset notation. The editable diagrams are in the numbered figure folders. The `artwork` task produces the article figures. The `figures` task groups the numerical results into solver diagnostics. Their panel counts differ from those of the article in Figs. 1, 11, 12, 15, 18 and S63. Figure 20 and Figs. S70 to S72 are drawn directly from the operating and design calculations. Figures S73 to S75 use the measurement and speed tables. Each Sources directory contains an Index.csv file listing the source files for the quantitative plots and the scripts they import. Run those scripts through this directory so their input paths resolve relative to the data.

## Choose the calculation

| Aim | Task | Comparison |
|---|---|---|
| Recreate the [graphical abstract](Graphical%20Abstract/README.md) | `graphical-abstract` | Draw the editable slide and export the vector PDF with desktop Microsoft PowerPoint |
| Check the supplied evidence | `evidence` | File digests, 81 numerical tests and a separate check of the geometry and coordinates in Fig. 1 |
| Check the numerical conclusions | `audit` | Recompute bounds, record identities, equation checks, channel selections and decision tables using the supplied responses |
| Recreate the manuscript artwork | `artwork` | Reconstruct 94 quantitative figures and 30 tables, retain five editable PowerPoint illustrations and check 500 data links |
| Compare forces and tuning | `operating` | Paired and tip-only loads, individual and joint settings, three delivery errors and four blade loading classes |
| Delimit the feasible error boxes | `frontier` and `precision` | Integer thresholds, periodic stability, interior probes and the displayed commands |
| Size for bounded amplitude | `concentration` | Five intermediate amplitude limits on each blade |
| Test gain and selection mechanisms | `mechanisms` and `periodic-response` | Matched-carrier interference, resolution and time integration |
| Compare measurements | `information` | Worst-case excess for overlapping and disjoint sets of stationary readings |
| Check policies | `policy-controls` and `policy-transfer` | Calibration controls, local derivatives, interior solutions and fixed commands on two finer grids |
| Evaluate decision bounds | `distance` | Competing vertices, information value and measurement priority |
| Check the decision bounds | `information-audit` | Test the information and distance tables |
| Extend the speed set | `speed-coverage` and `speed-audit` | Keep the commands and three-speed references fixed at 63 additional rotor speeds |
| Plot the decisions | `information-figure` | Draw Figs. S73 to S75 from the measurement and speed tables together |
| Check the damping calibration | `damping-transfer` and `damping-audit` | Rebuild 356 carrier responses and evaluate four fixed rules under a second damping calibration on all four grids |
| Compare fresh responses | `compare-design` | Check all 111 operating and design tables from the eleven linked tasks. The damping calculation compares another twelve tables |
| Select one group of displays | `article` or `supplement` | Main text or Supplementary Information, respectively |
| Recalculate the periodic gravity comparison | `gravity` | Reduced test followed by all 108 records including the 90 distinct solutions in Fig. S39 |
| Compare execution environments | `environment` | Match executable, package and font identities in [environment.csv](environment.csv) |
| Exercise the solver | `modules` or `smoke` | MATLAB module tests alone or followed by a reduced calculation |
| Reconstruct the tests and the load contrasts | `curvature` | Reassemble the blade in curvature coordinates and compare integration rules, damping coefficients and matched carriers |
| Test sensitivity to damping | `calibration` | Recompute the common reference, continuous error bounds, periodic metrics and exclusion of the next integer error radius |
| Compare these two studies | `sensitivity` | Check the supplied tables or compare a new calculation with all five curvature tables and 136 calibration tables |
| Calculate from structural inputs | `rebuild` | Solve the base model, compute the controls and compare the new results with the supplied results |

For Sections 5 to 7 and S18 to S21 see [Force conventions, tolerance boundaries and device sizing](Operating.md). The eleven numerical tasks and the damping calculation there run separately from the base solver and the artwork task.

## Commands

For setup instructions, tested package releases and third-party notices, see [Computing environment](Environment.md).

Run these commands from this directory in PowerShell. Set `NUMERICAL_PYTHON` to the full path of the Python executable with the [numerical dependencies](requirements.txt). Use a short local path with write access to a different directory for results. The code uses assertions. Keep them enabled. The files in this directory are the reference data.

```powershell
$calc = $env:NUMERICAL_PYTHON
$parent = Split-Path -Parent (Split-Path -Parent (Get-Location).Path)
$work = Join-Path $parent ('BladeRun_' + [guid]::NewGuid().ToString('N').Substring(0,8))
$scratch = Join-Path $work 'scratch'
New-Item -ItemType Directory -Force -Path $scratch | Out-Null
$env:TEMP = $env:TMP = $env:TMPDIR = $scratch
$env:MPLCONFIGDIR = Join-Path $scratch 'mpl'
$env:PYTHONUTF8 = '1'
function Invoke-RotorAnalysis {
    & $calc -B -X utf8 -u .\run_all.py @args
    if ($LASTEXITCODE -ne 0) { throw 'Calculation stopped. Check the reported comparison.' }
}
Invoke-RotorAnalysis --task evidence
Invoke-RotorAnalysis --task audit
Invoke-RotorAnalysis --task artwork --work (Join-Path $work 'artwork')
Invoke-RotorAnalysis --task gravity --work (Join-Path $work 'gravity')
```

For native calculations set `MATLAB_EXE` to the MATLAB executable and `OFFICE_PYTHON` to the interpreter with the [drawing dependencies](requirements-office.txt). The following commands use the same shell session. The environment comparison checks the selected applications without opening them. A mismatch identifies a difference in execution conditions. Check numerical agreement on the new system before interpreting a difference in a vector export.

```powershell
$native = @('--matlab', $env:MATLAB_EXE, '--office-python', $env:OFFICE_PYTHON, '--workers', '4')
Invoke-RotorAnalysis --task environment @native
Invoke-RotorAnalysis --task smoke --work (Join-Path $work 'test') @native
```

For the damping and curvature calculations see [the focused calculation](Reproduction.md#curvature-and-damping). Use `--task sensitivity` without a work path for a check on the supplied numerical data.

For the base calculation, follow [Reproduction.md](Reproduction.md). It gives the order of `solve`, `controls` and `compare`, the component commands, tolerances, restart conditions and the distinction between solver plots and the article layouts. Rebuilding the base calculation requires licensed MATLAB. The full drawing path also requires Microsoft PowerPoint for Windows. Specify a fresh work directory for each independent task. A repeated calculation must use a new path unless the selected component explicitly supports restart.

## Locate the results

[Input sources](Input_sources.md) gives the structural profiles and transformations. The [data dictionary](Data_dictionary.md) defines quantities, units, table relationships, repeated numerical cases and conditional entries. Inputs and calculated responses are separate. These deterministic calculations reuse configurations across comparisons. The paper reports numerical results for the specified models.

| Output relative to the work directory for the task | Contents |
|---|---|
| `article/Main/Artwork.csv` | File comparisons for Figs. 1 to 20 and Tables 1 to 7 |
| `article/Main/Figures` and `article/Main/Tables` | Main figures and table values. Tables 5 and 6 are checked row by row against the calculations. The other five tables are regenerated |
| `supplement/Comparison.csv` | Checks on Figs. S1 to S79 and Tables S1 to S23 |
| `supplement/Supplement` | Supplementary figures and tables |
| `small` and `all` | Reduced and full periodic gravity calculations |
| `run` | Solver products and component tests |
| `curvature` | Contact thresholds, integration, modal convergence and decomposition of response differences |
| `calibration` | Separate gain references on the two grids and bounds on joint tolerances |

The combined artwork task writes the figure captions and table notes to `Captions.csv` in the output directory. The file identifies the corresponding source under the supplied directory structure. The same task checks 474 quantitative links and fifteen parameter links for the editable drawings. It compares the rendered vectors and tests the 484 plotted tables against their scientific sources. Figure S45 uses one table with two inputs. To repeat only these checks, keep both output folders and use the parent directory as shown below.

```powershell
Invoke-RotorAnalysis --task plot-values --artwork (Join-Path $work 'artwork')
```

The main figure programs use [Article](Article/) and [Figure_1](Figure_1/README.md). The [supplementary evidence guide](Supplement.md) specifies the inputs, reconstruction commands and tolerance for each class of result. Figures 1 to 3, S8 and S38 retain the original PowerPoint slides. The article workflow compares supplied and restored files for those illustrations. The remaining plots are drawn from numerical data in SVG, PDF and EMF. A new solution must be compared to the same numerical cases before the article layouts can be used for it.

The [figure map](numerical/Figure_map.csv) gives the caption section and first citation separately for each article figure. Use the `task` and `program_or_slide` columns for the drawing programs. The `source_path` column is relative to the directory that contains Figures. Program and data paths are relative to this directory. In the supplement, `Drawing.json` supplies the individual file links. The program column identifies the slide itself for each native PowerPoint illustration. Figure 2 shows force directions, kinematics and the terminal. Its geometry is stored in the slide.

The adjacent References directory contains the combined bibliography in CSL JSON and a CSV mapping the local reference numbers in each manuscript to a shared identifier. The reference numbers are local to the main article and its supplement.

## Joint measurement and sizing

Use [the calculation guide](Reproduction.md) for the eight-grid decision, the positive-tension comparison and the device envelopes in Figs. S76 and S77. Check stored results with python -B run_all.py --task joint-check.

## Transfer under pretension and blade differences

Use [the transfer calculation](cross_loaded/README.md) for both geometries on the receiving mesh. The [blade calculations](blade_errors/README.md) test unequal setting errors at fixed states. Run python -B run_all.py --task cross-check for the stored results and see [the calculation guide](Reproduction.md) for regeneration.
