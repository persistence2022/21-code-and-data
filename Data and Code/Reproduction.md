# Reproducing the rotor analysis

## Entry point and reference data

For the article layout, start with [the artwork workflow](README.md). The recalculation here first generates results from structural inputs. Its intermediate plots show the quantities used to reproduce the paper. The separate article workflow controls the final panel order and exported vector files. The Word captions and the [caption index](Captions.csv) refer to the article figures. Five PowerPoint files preserve the editable diagrams for the article and supplement. The graphical abstract has a separate PowerPoint source.

All commands start in the folder that contains this guide. The public dispatcher is [run_all.py](run_all.py). Keep assertions enabled. The solver interpreter needs [the numerical packages](requirements.txt). Native drawing and re-export need the [drawing packages](requirements-office.txt) in the interpreter supplied to `--office-python`, a licensed desktop Microsoft PowerPoint installation, Windows GDI and Times New Roman. The beam and tower calculations require MATLAB with a working licence. The main path calculations use the ten numerical files in [input](numerical/input/). The separate tower check also reads [the report values](checks/tower_stiffness.csv).

The solver, the derived controls and the device study have separate data folders. Inside `numerical/`, relative paths such as `results/` and `postanalysis/` identify solver products. In `observations/` the entries are derived computational checks. Each is conditional on the numerical evidence and does not constitute a second experimental sample. In the external reconstruction, `run/` carries the basic results and the work root carries the later analyses. The [layout](checks/layout.csv) maps both sets into `control_tree/`. All result rows in that projection must come from the new work directory. For the projected data the validation code permits only listed programs, input tables and fixed settings from the source tree. The focused sensitivity calculations below use the specified controls from the supplied tables. The principal headers, units and conditional fields are described in the [data dictionary](Data_dictionary.md).

## Run the analysis

Run `audit` on the intact archive before starting. Both the decision-margin and the stationary-integration branches recalculate their outputs in the new work directory. They then read three reference CSV files in [decision_checks](numerical/decision_checks/) and five in [static_check](numerical/static_check/) to check agreement. A source-only copy misses these eight comparisons. The comparison tables never supply loads, measured responses or fitted parameters.

In PowerShell, set NUMERICAL_PYTHON, OFFICE_PYTHON and MATLAB_EXE to absolute executable paths. Use a writable path outside this package. The child processes have their own temporary directories. Choose an empty work directory for a new calculation. The driver allows up to seven workers with one numerical thread per process. Formal jobs within the three-tension calculations have a further concurrency limit of three.

```powershell
$calc = $env:NUMERICAL_PYTHON
$office = $env:OFFICE_PYTHON
$native = @('--matlab', $env:MATLAB_EXE, '--office-python', $office, '--workers', '7')
$parent = Split-Path -Parent (Split-Path -Parent (Get-Location).Path)
$root = Join-Path $parent ('RotorStudy_' + [guid]::NewGuid().ToString('N').Substring(0,8))
$job = Join-Path $root 'new-solve'
$cache = Join-Path $root 'scratch'
New-Item -ItemType Directory -Force -Path $cache | Out-Null
$env:TEMP = $env:TMP = $env:TMPDIR = $cache
$env:MPLCONFIGDIR = Join-Path $cache 'mpl'
$env:PYTHONUTF8 = '1'
function Invoke-CableStudy {
    & $calc -B -u .\run_all.py @args
    if ($LASTEXITCODE -ne 0) { throw 'Inspect the reported check and its log before continuing' }
}
Invoke-CableStudy --task environment @native
Invoke-CableStudy --task audit
Invoke-CableStudy --task rebuild --work $job @native
```

The following three calls can replace the final command. Use the same job path for all three calls and preserve the logs. The first call requires an empty directory or a path that does not yet exist. An isolated component test can instead use `modules` or `smoke` with its own work path.

```powershell
Invoke-CableStudy --task solve --work $job @native
Invoke-CableStudy --task controls --work $job @native
Invoke-CableStudy --task compare --work $job @native
```

The solver writes a set of result directories and assembles 81 solver plots. The controls call runs the paired tower calculation, builds the validation projection, independently scans the selected corners, compares fixed carriers, computes the command regions, repeats the guide placement checks, checks force and travel, completes the calculations for Figures S7 and S56 and adds Figures 19 and S64 through S69 and Tables 7, S16 and S17. The last call checks regenerated results against the supplied data. A successful run terminates normally after each task. A failure returns a nonzero status. Inspect the last log entry, its input records and the first violated inequality.

For a read-only archive check use `audit`. It reads [the file inventory](Files.csv), verifies the numerical archive and reconstructs the validation decisions. The smaller `arithmetic` task covers the validation calculations alone. Neither request repeats the native rotor solves. The independent checks include full data links, conditional fields, distinct receivers, interval partitions, the 77 entries in [the numerical claim ledger](observations/claim_values.csv), calibrated responses, paired rescan summaries and a rational calculation of tower coefficients.

## Curvature and damping

The `controls` task includes both calculations. To isolate them, start after defining `Invoke-CableStudy` and the environment above. Choose a new output path. The first two commands create separate subdirectories in that path. The final command reads both. A second calculation requires a fresh output path.

```powershell
$focus = Join-Path $root 'blade-and-damping'
Invoke-CableStudy --task curvature --work $focus
Invoke-CableStudy --task calibration --work $focus
Invoke-CableStudy --task sensitivity --work $focus
```

The [curvature calculation](checks/curvature_study.py) starts from the 5 MW blade profile and assembles a basis with two curvature terms per element. It uses five Gauss points for the mass and flexibility operators. Inverse iteration gives the first frequency. The same program compares the six-point and eight-point integrations in the displacement coordinates. It also compares a separate eight-point assembly with the original six-point assembly. The threshold calculations keep the geometry, observation protocol and calibration branch fixed. The 32 contrast cases and two peak cases use the supplied carrier frequencies and commands at 24, 48 and 96 bending modes. One evaluation keeps mass damping fixed and the other uses the new frequency. These paired calculations isolate changes at fixed carriers.

The [calibration calculation](checks/calibration_study.py) uses the supplied guide geometries, starting points and joint commands. On each grid it computes a fresh enclosure for the optimum on P and verifies an attainable peak on Q below that enclosure. It recomputes peak bounds, verifies the entire error square for the retained commands, checks the reduced periodic systems and tests all commands at the next integer radius. The lower bound over the entire design rectangle establishes exclusion of all commands. The integer test uses the geometry and load cases in Section S16.10.

[Sensitivity checks](checks/sensitivity.py) compare the full set of CSV paths and bytes, verify the damping relation, reconstruct the contrast differences and check the response bounds against the appropriate grid references. They also check frequency coverage, adverse signs, multiplier bounds and the exclusion certificates. Differences at stored precision stop the file comparison even if the scientific decisions coincide. The test on the supplied data alone uses `--task sensitivity` without `--work`.

## Rebuild the device study separately

From the same shell, specify a fresh sibling directory. The call below starts with the stored physical settings and structural inputs. It solves the frequency responses again. The full rebuild instead projects the necessary files from the new solver run.

```powershell
$device = Join-Path $root 'device'
Invoke-CableStudy --task demand --work $device --workers 2
```

The Python calculation produces `demand`, `demand_cache` and `decision_table` in the selected work directory. Each deterministic result file must agree with the matching archive file. The paired timing file is checked for the same case, frequency, repetition and call order. Runtime varies with machine load. The final comparison also checks both exported files of Table 7. Use `--task tables` and `--task figures` on separate empty trees for the solver tables and intermediate plots. For Figure S39e and f, the solver drawing step imports the 90 independent solutions from [the harmonic decomposition](gravity/curves.csv) and matches each to the unmodulated and modulated gains in the 108 solver records. Regenerate these solutions with `--task gravity` and check the comparison before interpreting the decomposition. Use `--task artwork` for the final figures and tables in the paper.

| Calculation | Methods and stopping criteria |
|---|---|
| Channel definition | [Selection](checks/demand_scan.py) reads archived settings by mesh, harmonic half width, tension, command owner and receiver. Each distinct setting and path contributes nine pure input channels. |
| First frequency enclosure | [Bound](checks/demand_bound.py) uses six low bending modes and the port directions. A polynomial of degree seven on a bisected frequency interval and 2048 angles bound each response. All seven relative gaps must be at most four parts per million. |
| Refined frequency enclosure | [Refinement](checks/demand_refine.py) rebuilds the basis with ten modes plus port directions, a general inverse, degree nine and 4096 angles. Relative tolerances are 0.02 ppm for the tip and 0.5 ppm for the other outputs. |
| All possible tip maxima | [Local search](checks/demand_local.py) revisits all surviving cells with 18 modes plus port directions, degree eight and 8192 angles. It retains ancestor and terminal bounds. A relative guard of 10⁻¹¹ and a terminal width of 2⁻¹⁷ rad/s are specified. Computations use double precision. |
| Independent numerical checks | [Single input](checks/demand_direct.py) evaluates the complete finite model. [Spectrum exchange](checks/demand_exchange.py) compares against a beam coordinate solution. [Signed orders](checks/demand_orders.py) compares subsets of the solved spectrum. [Integrity checks](checks/demand_audit.py) verify intervals, harmonics, endpoints, residuals and design keys. |
| Derived evidence | [Reductions](checks/demand_summary.py) construct ratios from unrounded endpoints. [Table](checks/demand_table.py) preserves the two source digests. [Drawing](checks/demand_figure.py) uses the bounded gains and full resolution contrasts. |

The driver [demand_run.py](checks/demand_run.py) uses at most three simultaneous mesh jobs in the primary and refined searches. Each of the six mesh and tension pairs has its own checkpoint for each search. The signature includes the solver implementation, settings, physical records, numerical tables, interpreter, packages, thread settings, design and search controls. Recorded file names and content digests are checked on reuse. A changed signature stops the job. Create a new work tree to change inputs. An interrupted study with matching checkpoints and no completed `demand` folder can resume with the same command. No cache is required in the supplied package.

For timing, pair rows by `id` and `omega` in [paired_cost.csv](demand/paired_cost.csv). Reverse the evaluation order on the second repetition. Sum the seconds for each solver over the same pairs and divide the port total by the single input total. This comparison covers the response kernel only. It excludes model preparation, the frequency search and plotting.

## Separate peak selection for reconstructed travel

Run the following command in the same shell to repeat the frequency and order study from the supplied rotor tables and device records. The default reconstruction already includes this work. Use an empty location for a fresh run.

```powershell
$orders = Join-Path $root 'orders'
Invoke-CableStudy --task spectral --work $orders --workers 2
```

The [frequency search](checks/spectral_search.py) uses the geometry, prestress, hardware and loading of the device calculations. It retains ten bending modes and the port directions in the projection and applies a degree nine expansion about each cell centre. A signed order selection changes only how the solved coefficients enter travel. It leaves the forcing, operator and coupling unchanged. Carrier frequencies range from 5 to 9 rad/s. Each row represents a fixed cyclic input at a given rotor speed. The search includes the maximum over rotor phase at each carrier.

1. Read the two complete travel witnesses for a path pair from [fine_peaks.csv](demand/refined/fine_peaks.csv). At their arithmetic mean carrier frequency evaluate the 154 output selections. Independently allow each path and selection to maximize travel over the whole band. The grid consists of 576 elements with eight orders on either side of the carrier. Repeat for two initial tensions and for the joint and retained commands. A difference in the sign of the path contrast is a change of order between these two frequency rules.
2. For the upper travelling input at 1.00 rad/s, the [split calculation](checks/spectral_split.py) repeats the search on each side of 7 rad/s. This diagnostic followed inspection of the whole band. Check the maximum upper limit on all cells intersecting the strip from 6.9 to 7.1 rad/s. Compute each path gain as the positive part of the log ratio of the upper sector peak to the lower sector peak. Add the difference of the two gains to the lower sector log ratio. Use unrounded endpoints. The two sectors share a boundary and do not provide independent observations.
3. The [resolution check](checks/spectral_order.py) changes the mesh and the harmonic cutoff at fixed physical commands. It compares 92 signed selections in each of C2, L3 and U2. The complete output includes all retained orders. Deleting a common order leaves the outer orders intact. The carrier and addition reconstructions retain only the specified terms. Use the midpoint calculated in the receiving discretization. The twelve base settings and 1104 comparisons shared with the first calculation count once when pooling cases.
4. Recompute each table from the unrounded data. Compare the signed ratio intervals before inspecting their display precision. The [travel table](checks/spectral_table.py) and [resolution table](checks/spectral_table_control.py) write the numerical rows and input identities separately. The [peak comparison](checks/spectral_figure.py) draws Figure S67. The 882 sampled response records across the two paths in the trace serve only to display the local shape.

### Checks on the two maximizations

For the squared modulus, a second derivative bound rejects arcs that cannot improve on the best sample. The [phase calculation](checks/spectral_angles.py) maximizes a cubic interpolant on each surviving arc and uses a fourth derivative remainder. It uses the triangle equality for one or two nonzero orders. Each cell has 256 phase intervals below depth nine, 512 at depths nine to twelve and 1024 at finer depths. The code uses relative arithmetic margins of 2e-11 on phase amplitudes and 1e-11 on the carrier bounds. These margins are separate from the truncation bounds. The [stationary check](checks/spectral_stationary.py) evaluates phases from roots of the derivative of the squared modulus. The polynomial approach is an independent numerical check.

The upper limit for an entire band is the largest cap among terminal cells. The greatest lower witness can come from any depth. The relative gap must be at most 0.25 parts per million subject to floating point comparison slack. For each path and input, repeated maximizing witness frequencies across masks share a direct finite system solve. The [independent partition check](checks/partition_check.py) tiles the band in integer coordinates. It checks the decision to split at each depth, compares the lower witnesses and upper caps in both directions between each available parent and its descendants, and recomputes the final gap. It counts the calculations that would fail the gap test if the centres of subdivided intervals were discarded.

The program produces two tension checkpoints under `spectral_cache` and six mesh and tension checkpoints under `common_cache`. If interrupted before the final `common_orders` folder appears, preserve the caches and any completed `spectral` directory and issue the following command. The [restart check](checks/resume_orders.py) verifies the earlier search against its dependencies, checkpoints and the supplied results before continuing. A fresh reconstruction and a restart have different timing interpretations.

```powershell
Invoke-CableStudy --task spectral --work $orders --workers 2 --resume
```

The complete solve reads the numerical projection and device tables from that run. A separate spectral job without a rotor solve reads the supplied device tables. Running this task on a work tree with a completed rotor calculation requires matching device outputs in that tree.

## Continuous control for the choice of a common carrier

Use the next command in its own directory to repeat the targeted calculations and redraw Figure S68. A carrier job without a new rotor solve reads the archived `demand`, `spectral` and `common_orders` evidence. In a complete reconstruction it reads all three from the same new work tree. The carrier job checks compatible upstream outputs before accepting a comparison. The degree, phase grid, arithmetic allowances and stopping depth are part of the program and checkpoint fingerprint.

```powershell
$compare = Join-Path $root 'carrier'
Invoke-CableStudy --task carrier --work $compare --workers 2
```

The [case selection](checks/frequency_conditions.py) joins input pairs on their physical identities, signed order changes and frequency convention. It preserves the 1104 overlaps as shared keys. Cases with the same frequency or the same outcome remain separate when their physical conditions or retained harmonics differ.

The [weighted ratio](checks/frequency_span.py) compares two positive envelopes over a common excitation interval. At the centre it finds a feasible rotor phase and complex projection direction separately for each path. Project every control vector onto that direction to form lower controls. Upper controls use the phase maximum of each vector with the fourth derivative remainder. Include the model reduction and truncation bounds as a uniform additive allowance on both sides. Use a 512 point angular grid, a relative margin of 4e-11 times the maximum coefficient sum and the phase margin defined by the cubic bound. Form ratios of lower and upper controls in corresponding positions. A nonpositive lower control triggers subdivision. An inconclusive comparison at depth 14 retains its open status. The check against separate extrema uses exactly the same terminal cells, without a separate tuning or computation budget.

The [direct evaluation](checks/frequency_verify.py) checks the complete finite equations at all distinct carriers among the two witnesses, their average and both endpoints of each prescribed interval. It reconstructs the masked travel from the stored complex coefficients by stationary roots. The tolerance for a ratio outside its bounds is 7e-5 parts per million. A change of sign on the outer interval alone does not establish a change between actual peaks.

The [L3 refinement](checks/frequency_refine.py) examines both complete travel peaks under every mesh, cutoff, command and tension for this channel. It uses 18 bending modes plus the port directions, a degree nine frequency expansion, 4096 angular intervals and a maximum active cell width of 2 to the power of minus 17 rad/s. All surviving cells bound the true maximizer locations. The width of an individual cell is distinct from the diameter of the surviving set. The [reduction](checks/frequency_finish.py) intersects the earlier sign cells with the outer envelope of the refined peak sets and checks the guaranteed gap between disjoint sets. Opposite signs only outside this outer envelope have no bearing on the ordering between true peaks.

The [display records](checks/frequency_display.py) also include a direct profile of the carrier plus order minus two. Its maximum modulus over phase is the sum of the two moduli. The 135 plotted stations are independent numerical checks of the interval calculation. Their spacing does not determine the sign test. The [drawing](checks/frequency_figure.py) uses these records and the group summaries.

To continue a stopped carrier job before its display records have been written, keep the existing output, `carrier_cache` and `position_cache` and append `--resume` to the preceding command. At each completed intermediate step the [restart guard](checks/resume_carrier.py) checks six block signatures, output digests, copies and archived values. An incomplete step reuses only matching completed blocks. Start a new job to change the settings.

## What the numerical checks cover

Script paths in this table are relative to `numerical/`.

| Script | Coverage |
|---|---|
| verify_archive.py | Package digests, ten input digests, base jobs, summary tables and MATLAB tests |
| matching/inspect_results.py | Matched continuous offsets and the minimax design bounds |
| matching/readout.py | Recalculation of measurement intervals and two-path decisions |
| guides/verify.py | Load equilibrium, first variations, inversions and guided pairs |
| acquisition/verify.py | Protocol constraints, thresholds, witness designs and high precision checks |
| distinction/verify.py | Matched triples, calibration, device effects, sensor placement and response decomposition |
| run_all.py | Periodic checks on the first 51 transfer tables and reconciliation of five summary tables |
| decision_margin.py | Recalculate conditional decision margins and test the finite examples |
| static_integral.py | Audit integral sources, stationary errors and matching tolerances |
| fixed_anchors/verify.py | Equal lengths, end actions, measurement requirements, five additional transfer tables and their periodic checks |
| review_checks.py | Geometric closure, port terms, multipliers, sector order and transfer between tower models |
| family_checks.py | Reflected families, interval coverage, integer replay and decision refinement |
| decision_window.py | Rational tests for strict and inclusive decisions |
| threshold_checks.py | Fixed and rematched coordinates at two neighboring amplitudes |
| coordinate_check.py and coordinate_moment.py | Point responses, paired bases, static response and the first moment |
| independent_geometry.py | Rational reachability, directed root bounds, sign changes and minimum offset |
| continuum_check.py and moment_order.py | Spectral separation, interval inclusion, overlapping enclosures, analytic derivatives and secant tests |
| balance_checks.py and tangent_audit.py | Tangent observations, matched offsets, initial force, exposures and signed reactions |
| peak_audit.py and scale_audit.py | Both nominal peak criteria, the transition in references and both gain factor boundaries |
| setpoint_check.py and setting_limits.py | Checks on re-entered settings, perturbed responses and shared command partitions |
| reference_refine.py and implementation_channels.py | Refined single-route reference bounds and the change of governing channel |
| reference_checks.py | Spatial shooting, limits on block errors and the shape of each table |
| error_box.py, radius_check.py and mesh_check.py | Continuous response and stability over setting error boxes, corner dominance and resolution sensitivity |
| reserve_check.py and border_check.py | Inward trials and tighter checks at the last integer step |
| coupling_check.py | Two fixed-carrier witnesses, independent assembly and a four-rule comparison of joint lower bounds |
| plots/paper_tables.py | Regenerate 21 structured tables in memory and check all source hashes |

## Solver order and comparisons

1. The driver sets one thread per numerical kernel. It runs `run_project.py` in tests, smoke and all modes. The MATLAB tests, time integration, coarse rotor solve and small inverse problems precede the production calculations. The numerical output folder is `run`. Logs under `workflow_logs` include the UTC time and exit status of each outer step.
2. The basic study uses `config/study.json` and `extension/design.json`. Later inputs include `matching/conditions.json`, `guides/protocol.json`, `acquisition/acquisition.json` and `equal/equality.json`. Randomized implementation checks use the recorded seeds. The primary search is deterministic. The study does not fit a predictive model.
3. A failed complete reconstruction retains its work directory. Check the component logs. Selective checks may resume only where the component recognises a matching receipt. Start another full reconstruction in an empty directory.
4. The [figure map](numerical/Figure_map.csv) identifies the 20 main and 79 supplementary figures. For the five native diagrams use the PowerPoint source indicated in the map. The [solver display specifications](checks/placements.json) organize the intermediate figures from the calculations. The [article workflow](README.md) uses the separate main and supplementary drawing programs to make the 94 quantitative figures in the paper.
5. `verification/dynamic_checks.py` reads the formal transfer tables. It checks device parameters and an independent low-order model, exercises a small subset and solves the full set. One process handles each assigned batch. A failed batch can be rerun. Checkpoints include the code, numerical inputs and environment. `decision_summary.py` then reconstructs the five compact tables. Run `Invoke-CableStudy --task run-step --step post --work $job` to repeat these steps on an existing complete `run` directory.
6. `fixed_anchors/settings.json` specifies the reflection construction, matching tolerance, refinement levels and error grid. A later step of `rebuild` runs the end condition and station controls. To repeat this step alone, use `Invoke-CableStudy --task run-step --step anchors --work $job`. An empty job reads the archived numerical baseline. An existing job with `run/displacement/formal/designs.csv` must contain the complete corresponding baseline. The driver records dependency hashes in `run/logs/fixed_anchors`. It writes the 137 tables under `run/anchor_results` and renders plot IDs 22 and S31 corresponding to Figures 7 and S15 under `run/figures`. Check the three logs whose names start with anchor. Standalone execution does not build the earlier stages.
7. `--task run-step --step margins` reads the completed target and end condition tables or the archived baseline. It writes three tables to `decision_checks` in the job directory. `--task run-step --step static` checks six-guide calibration with a separate flexibility operator and writes five tables to `static_check`. The latter uses NumPy and SciPy. Both steps also follow the end condition checks in `rebuild`. Each step uses tests, a small run, the full run and a comparison. Each uses `--work $job`.
8. `--task compare` compares stored scientific fields against the reconstruction. The core auditor separates specified timing fields and run metadata from scientific results. The baseline comparison requires exact agreement in the two periodic result files, five report tables, the end condition tables and the eight sensitivity and stationary check files. Run this comparison on a complete build. It does not inspect graphic layout. Different software builds can change rounding and optimizer trajectories. Examine the individual tolerances, active constraints and ordinal decisions before interpreting a difference.

## Targeted execution

For a matching tree, use `Invoke-CableStudy --task run-step --step NAME --work $job @native`. Replace NAME by one entry below. A component can read a packaged baseline when the required upstream files are absent and the component explicitly supports that choice. Record this as a replay. It does not establish an input-only reconstruction. Leave the existing work tree intact when changing the study inputs or the numerical environment.

| Task | Input and calculation | Output relative to the job directory |
|---|---|---|
| evidence | With completed base and periodic checks or the packaged baseline, run module tests, a pilot and the full set. Solve sign closure, same load reference bounds, frequency checks, port differences, model changes, extra speeds and preload. | resolution_results and resolution_log |
| transition | Retain the common setting and load paths. Sweep eight rotor speeds, two receivers, three sectors and four resolution choices. | transition/pilot and transition/full |
| family | Solve the scaled equations and eight design problems. Run interval inclusion for each metric and the separate integer calculation. Refine two meshes at selected amplitudes. | family_results and family_log |
| windows | Complete both margins and family in the same job directory. Use the resulting common designs and individual bounds to determine whether the decision holds under a uniform relative error bound. | decision_windows |
| threshold | Use both stored geometries at 0.76 and 0.77 m. Rebuild the denominators and check the original and newly selected settings in each receiver. | threshold_results and threshold_log |
| coordinates | Use the completed threshold and family branches. Evaluate full and projected gains at the same carrier and operating conditions. | coordinate_results |
| moments | Use the preceding cases and projected bases. Test the static and first moment identities separately. | moment_results |
| tables | Read the base run and all extended outputs. Export the 21 quantitative tables, their row data, notes and 75 provenance links. | paper_tables |
| geometry | Test interval projection, run one calibration and repeat all three calibrations. The full build uses the regenerated anchor and length tables. A standalone run without both inputs draws on the reference data. | closure_pilot and closure_checks |
| continuum | After family, integrate the stationary beam and compute derivative bounds in four representations. | continuum_results and order_results |
| shooting | Use the specified MATLAB executable after the continuum task and compute the reference boundary problems. | shooting_results |
| balance | Solve the stationary observation match at known tension, then cross offsets and loading. | balance_results, tangent_results |
| peak | Use the matched inputs, family and boundary cases. Compare peak allowances, locate the first feasible share and repeat the decisive covers. | peak_results, peak_replay |
| scale | Use the peak jobs and their receipts. Reconstruct the two multiplier boundaries. | scale_results, scale_replay |
| implementation | Run nine setting, error and resolution tasks in sequence after peak. All nine can run separately. | setpoint_results through border_results, listed below |
| cross-grid | Recompute the three policy comparisons for each tension and audit the fixed-weight lower bounds. Run after implementation. | cross_results |
| coupling | Compare four rules on a common command and the same carrier pair after implementation. | coupling_results |
| review-figures | Use the complete set of base and additional results to draw the additional quantitative figures. | run/figures |
| method | Build the solver diagnostic diagram from the complete reference pair. Use the article task for manuscript Figure 1. | run/figures/Figure_1 |
| arrange | Read all source drawings, caption specifications and data. Validate each recorded source and data digest before assembling the final figures. | figures and figure_manifest.csv |

## Integrity, runtime and interpretation

The file inventory covers paths, byte counts and SHA-256 digests. The source and execution checks are distinct. In a build the project guard checks base solver sources, input tables, parameter files, executable fingerprints, runtime identities and thread settings. The operator store uses the arrays, frequencies, model scalars, method implementation and numerical environment. Before returning a cached complex matrix it checks the digest, shape, type, finiteness and original residuals. Corrupt entries are recomputed. A working cache is never part of the reference data.

If a branch fails, keep its log and preserve the last completed outputs. The family and refinement steps refuse to accept an incomplete folder as a checkpoint. For a fresh start use a new job directory. To continue after a failure, preserve the failed branch outside the job tree and reuse only completed branches with matching dependencies. If the source or parameters change, start a new job. No test data or machine learning split is used.

The comparison command checks the additional scientific tables, coordinate results, projection identities and tabulation against their respective sources. Execution times, solver logs and file creation dates are specific to a run. Table S6 is rebuilt against the timing rows in its own workspace. Figure assembly separately verifies the copied bytes and data hashes. A match across directories on one host is an internal reproduction. The benchmark in Table S6 times four carrier calculations with two preconditioner sizes for each carrier. It does not time an entire optimization.

## Interpreting the checks

The archived run preserves three initial refinement flags. A higher spatial reference replaces a truncated cable response. Twelve cases needed additional modal resolution. The bare root moment required a smaller frequency increment. The updated checks and the original flags remain visible.

The eighteen model comparisons reuse two numerical structures. Measurements, mesh studies and transfer pairs from a common beam are dependent. The later guided-cable tests use the 5 MW reference beam at three discrete speeds with an inertance ratio of 1.07. The data represent model calculations under idealized load and measurement assumptions. The repeated executions test computational reproducibility on the same workstation. Field performance requires separate observations.

The first 51 transfer tables contribute 2,574 speed checks. The two five-guide and three six-guide calculations add 270 speed checks. Each row represents a setting applied to one receiver at one speed. Repeated settings and refinements do not increase the number of independent structures. See the five subdirectories with transfer tables under `anchor_results`, excluding all pilot directories. The 948 rows reduce to 834 different settings under the input and receiver key in `resolution/audit_fields.py`. The 844 different witness records also account for the frequency and sector. Use `resolution_results/verification/witness_check.csv` for direct point errors. The earlier periodic tables retain their original comparison to the conservative lower value.

The complete decision and measurement table definitions are in [Data_dictionary.md](Data_dictionary.md).

## Recreate presentations of the same numerical data

Use a new work directory for each of the first two commands. The figure call passes the stored outputs to the drawing scripts, invokes the native PowerPoint drawings, arranges the figures, renders the additional paired comparisons and tests the attached data. The command below checks the plot tables in the solver output. For the layouts used in the manuscript, supply the combined output directory created by the artwork task. The Figures directory contains the vector exports and editable sources.

```powershell
Invoke-CableStudy --task tables --work (Join-Path $root 'tables-only') @native
Invoke-CableStudy --task figures --work (Join-Path $root 'figures-only') @native
Invoke-CableStudy --task plot-values --artwork (Join-Path $root 'figures-only/figures')
```

The tables task in a fresh directory reproduces the 21 displays with the supplied timing records. When a full numerical run is already present it reads that run. The 75 source links cover 72 distinct files. Text rounding applies only after calculation. Filenames, creation stamps and Office rendering are separate checks from the numeric tests.

## Independent length check

Use `& $calc -B numerical/independent_geometry.py audit` for a read-only calculation with the standard library. Input rows come from the bound pair in `anchor_results` and the tabulated blade and chord. Equations 55 to 59 use the five internal spans from guide 1 to guide 6. Heights use the same root coordinate as the blade. The solver encloses the first additional closure and the first extra sign pattern within the prescribed envelope. It reads the floating point estimates from `resolution_results/geometry` only for the separate comparison of the full set of thresholds. No result from the floating point search sets the two root values. The check was designed after inspection of the original solutions. The 33 samples of the minimum offset curve provide coordinates for the plot. The feasibility argument covers the interval by monotonicity and an explicit construction.

In the complete workflow `--task run-step --step geometry` precedes `--task run-step --step review-figures`. The latter calls `plots/lengths.py` and writes plot S38 under the working run directory. That working plot becomes paper figure S52. The ordering table is authoritative.

## Stationary continuum and derivative checks

Use a fresh job directory for this sequence. If the family task has already completed in that directory, start at the continuum command. The family task runs first. It supplies station positions, matching targets, preconditioners and comparison points. The beam calculation reads the original 5 MW line mass and flexural rigidity. It does not substitute the archived finite element eigenvector for the first mode. Values supplied in binary form are read at those exact machine values. The spatial integrations use outward integer bounds. The unit and pilot tasks precede each full solve. A full rebuild performs these steps automatically.

```powershell
Invoke-CableStudy --task run-step --step family --work $job @native
Invoke-CableStudy --task run-step --step continuum --work $job @native
Invoke-CableStudy --task run-step --step shooting --work $job @native
```

For a read-only numerical replay from the distributed inputs and the already calculated family, omit the workspace arguments and run `& $calc -B numerical/continuum_check.py replay` and `& $calc -B numerical/moment_order.py replay`. These commands recompute and compare the 18 integral and 8 derivative tables. The shooting task needs MATLAB. It uses the same tabulated blade and guide coordinates with an independent spatial integration of the boundary equations. Only after propagation are the independent results compared to the interval midpoints. The explicit coefficient, boundary and reciprocity tolerances are in `reference_checks.py`. That script verifies five shooting tables. No experimental record is included in this comparison.

The full calculation covers 128 closed subintervals of reflection amplitude and eight fixed amplitudes. The derivative calculation subdivides the 128 intervals into 1024 for the finer integral bounds. The four coefficient descriptions are dependent calculations of one beam. The comparison checks for reversal of the sign under changes to integration and representation. The stationary argument concerns the first inertial cross moment. The eight rotating design problems remain separate finite calculations. Numerical plot keys S39 and S40 correspond to Figures S53 and S54.

## Matching under an initial tensile force and changing the peak criterion

These tasks use the same reference data, sector loads and control rectangle. Run them in the order below with a common work path. A full `rebuild` performs all three. For the partial commands the base computations must be in the work tree or available from the release. The peak comparison also reads the eight amplitude folders and ten resolution and refit cases. Complete both the family and threshold steps in the same workspace before the peak comparison. A partial balance calculation uses the supplied unloaded transfer table when the job has no anchor results. If the job contains anchor results, the refined optimum and transfer tables must both be present. Job receipts stay under the work path. Moving only the result tables into another workspace does not supply those receipts.

```powershell
# Run each prerequisite once in this workspace. Skip a completed prerequisite.
Invoke-CableStudy --task run-step --step family --work $job @native
Invoke-CableStudy --task run-step --step threshold --work $job @native
Invoke-CableStudy --task run-step --step balance --work $job @native
Invoke-CableStudy --task run-step --step peak --work $job @native
Invoke-CableStudy --task run-step --step scale --work $job @native
```

1. The balance task calls the incremental solver and then crosses the original and adjusted offsets with the initial force. Each force continuation starts at a matched discrete pair. The left end of the separate peak task uses the original integral calibration at zero initial tension. Distinguish these two zero load controls by folder and geometry.
2. The peak task takes the two matched pairs at positive tension from the first task. The share of the larger ideal peak in each reference runs from zero to one. The objective at unity minimizes the maximum dimensional peak, expressed relative to the larger ideal. Feasible candidate settings require two full frequency covers. The unsuccessful exclusion of a box supplies no upper bound by itself.
3. The scale task changes the constant ratio of the Q to P gain factors. Reuse the low crossing from the share analysis. At the high crossing, restrict the Q peak and minimize the P peak under that restriction. Each final exclusion uses direct frequency columns to reconstruct the support functions and a repeated cover of the design rectangle. These are numerical checks of a truncated model. The anchored calculation assumes the specified balanced geometry.
4. In all three tasks a new job follows unit tests and an end to end pilot. The Python scripts bound thread counts, use isolated folders and reuse a job only after hashes agree. Changed, incomplete or mismatched tables require a separate job tree. A successful run may repeat the checks and the summary generation even when numerical jobs resume. Commands `audit` and `compare` verify the archived or regenerated tables, including the independently reconstructed frequencies.
5. The four scripts reporting scientific checks are `balance_checks.py`, `tangent_audit.py`, `peak_audit.py` and `scale_audit.py`. The plotting drivers `plots/positive.py` and `plots/objectives.py` export the six graphics for these comparisons. Their manuscript positions are Figures 15 and 16 and Figures S55 to S58. All data files linked to a figure are copied at full precision.

## Setting resolution and the effect of implementation errors

Use the numerical environment of the peak calculations. A full rebuild runs this sequence after the scale analysis. A selective rebuild reads the upstream outputs of the same numerical model in the same work tree. The required paths are `run/results/rotors.csv`, `run/anchor_results`, `balance_results` and `peak_results`. The parameter study does not use the scale results as an input.

Each of these tasks uses the same input structure. Run `implementation` first on a matching work tree. It executes the nine tasks listed below. The `coupling` task rereads the two adverse carrier cases for each comparison. The `cross-grid` task uses the frozen geometry and separate nominal references. A complete rebuild runs all three commands.

```powershell
foreach ($task in @('implementation','coupling','cross-grid')) {
    Invoke-CableStudy --task run-step --step $task --work $job @native
}
```

Check the nine task logs and the coupling and cross-grid logs under `workflow_logs`. Plot IDs S47 to S53 supply the numerical comparisons in Figs. 17, S59, 18, S60, S61, S62 and S63, in that order. The article drawing for Fig. S63 also includes the damping calculation in panels (e) and (f). Run `--task tables` only with all numerical prerequisites in place. Use `--task run-step --step arrange` after all other images are available. Use `--task compare` for a complete work tree.

| Task | Scope of the calculation | Test |
|---|---|---|
| setpoints | Re-enter three optimum designs, vary the displayed precision and apply eight nonzero error pairs to the rounded cap setting | The unrounded commands recover the original response intervals. Rounding to the same binary64 pair requires only one scan on each receiving path. |
| commands | Retain one command per path and test the entire shared command rectangle with two active carriers | Check point responses with a direct solve. Cover the command domain in two ways. Measure gains on the same scale for both policies. |
| refine | Tighten both single-route reference bounds separately at each tension | Keep the response, interpolation share and candidate settings fixed. Save the incomplete partitions as well as the two final covers for each route. |
| channels | Find the maximum in each of nine bands for each error state and receiving path | Separate the leading lower bound from all other upper bounds. Recompute four-point differences with and without a channel change. |
| error | Bound the response between corners at the retained single-path commands. | Compare interpolation residuals, check the Fourier coefficients of the dissipation matrix and integrate at an interior point. |
| radius | Test corner dominance, nominal commands and retuning at 576 elements. | Compare fixed carriers, repeated peak searches and the stationary equations. Check both full band feasibility and full domain exclusion. |
| mesh | Transfer the same printed commands and guide positions to 768 elements. | Recompute the reference, retain the original damping and compare two coordinate systems at the same six carriers. |
| reserve | Step the half-width inward without changing the printed command. | Save failed and unresolved trials and require complete feasibility for a passing radius. |
| border | Refine reference and response bounds at the unresolved boundary and at a control point. | Check intersections, the other path and the next excluded integer radius. |

One pilot and three full configurations follow the unit checks in each module. The runner uses at most three concurrent full configurations. The job receipt includes all numerical Python files except the dispatcher and plotting code. It also includes configuration, inputs, rotor and anchor tables, the balanced and peak results, runtime identities and thread settings. Each task downstream of setpoints adds the re-entry results. The error and radius calculations read the adverse corners. The radius task also requires the error and channel results. The mesh, reserve and border calculations read the radius results. The last two use the mesh results and the border check also uses the reserve results. The job key combines the input signature with the case label. Output files and log hashes must match. A new physical model or an edited numerical script needs a fresh work tree.

The separate `coupling` task recomputes its calculations without recycling subdivision trees. It checks unit problems and then builds 12 pilot trees and 36 full trees. Inputs and their hashes are recorded before and checked after the run. `coupling_check.py audit` verifies archived partitions and comparisons. The compare task checks all corresponding scientific outputs byte for byte except elapsed seconds. The study uses a rotating order of weight rules. Node counts include root and internal rectangles, while trial timings apply only to the traversals. The four methods use identical witnesses in each case.

## Tuning on both discretizations

The cross-grid task runs unit checks and a pilot with 192 and 288 elements before the three formal tensions. Choose a work tree with no cross_results folder. The solver never resumes a partial cross-grid case. The maximum concurrency is three formal cases. Logs include separate elapsed seconds for matched direct and primed peak searches. The latter starts with a verified gain at one carrier and only prunes frequency intervals whose upper bounds satisfy the usual stopping rule.

For a focused audit run `& $calc -B numerical/cross_decision.py audit` from this folder. The input receipt includes the selected geometry in its 155 dependencies on earlier calculations, together with source and input fingerprints, runtime identities and hashes of the 311 result tables. The comparison action additionally reads the work tree. To repeat the analyses beyond the initial single-grid tests run the commands above. Full rebuilding includes all graphics.

For the joint decision, P on the finer mesh and Q on the coarser mesh yield the lower witnesses. Test both paths on each of the two meshes for feasibility. The two sets of grids differ in sideband truncation as well as spatial resolution. Retain a separate reference optimum for each. Each accepted integer half-width has an excluded successor. [Table 6](numerical/paper_tables/Table_6.csv) gives settings in kN/m and kN s/m.

## Counting repeated settings

The balance, tangent, peak, scale, setpoint and nine-state implementation records contain 302 evaluations, 26 receivers and 273 distinct receiver and setting combinations. The 54 channel cases revisit the settings in the adverse error study. Radius, mesh, reserve and border add 24, 24, 27 and 24 evaluations respectively. There are 401 evaluations on 28 numerical receivers with 362 distinct combinations and 1203 accepted speed records. A separate proximity check using absolute differences up to one millionth in each displayed setting unit gives 360 groups. This grouping has no effect on the decision intervals. Carrier, speed and resolution checks do not increase the number of physical structures.

The cross-grid extension adds 96 distinct formal combinations on the same receivers. The combined record contains 497 evaluations, 458 distinct combinations and 1491 accepted speed records. Near duplicates reduce the count to 456 for the proximity diagnostic only.

The comparison of the two lower polynomials verifies necessary conditions for a shared setting. It reuses the existing carrier points. A feasibility claim additionally needs band maxima, the response error estimate and the stability checks described in the corresponding model. All numerical results in this package are for specified deterministic models.

## Interpreting a setting

At a known tension, the fixed policy retains the specified settings. Separate optimization lets each discretization select a command shared by P and Q. Joint optimization requires one command across both paths and both discretizations. Allowable errors act on each issued stiffness and damping, with both signs and the boundaries included. A larger discretization changes spatial and harmonic resolution together. Switching between them is a transfer test. The sign and magnitude of the discrepancy cannot be attributed to either resolution change alone.

Two numerical ledgers use unrounded result fields. [Primary checks](observations/claim_values.csv) contain 77 values or intervals. For the two Q intervals under the common reference, divide the lower numerator by the upper optimum of Q and the upper numerator by the lower optimum. The attained loss uses the Q peak at the stated setting. The permissible loss uses 1.001 times the optimum of P. Both ratios use a baseline of one before conversion to percent. [Additional contrasts](observations/contrast_values.csv) contain 48 more for tuning transitions, travelling waves, mistuning, shared sensor errors, model uncertainty and device selection. The physical case, carrier, reference and comparison rule in the source row govern each interpretation.

## Checks on the guide perturbation

[Guide derivatives](checks/guide_derivative.py) integrate a polynomial moment residual exactly against an affine arm and a unit ramp. The slope and the cosine are rational. Both terms that remain after expanding the ramp contain the cubic cosine factor. The negative control retains this factor only on the ramp integral. Its value differs in 16 of 25 cases. A complex step of 1 × 10⁻²² differentiates real analytic length expressions without a complex conjugation. Frequencies and fixed control settings are irrelevant to these checks.

[Guide location](checks/guide_placement.py) reads piecewise linear blade mass and rigidity. Exactly scaled integer intervals enclose the normalized modal moment and its weighted affine projection. The mass norm of the mode error, the beam span and the square root of the total mass bound the uncertainty of the reverse moment integral. Each cell retains the error of the inverse rigidity expansion. An initial calculation with 8 power iterations and degree 22 is followed by 14 iterations and degree 40. Each tests the derivative on both sides of a bracket chosen after a low-cost scan. Station distances retain the exact stored floating point values. The two bracket endpoints are exact decimal numbers.

For a second solution, propagate two free-tip basis solutions toward the clamp. A scalar determinant of the two traces at the clamp gives the eigenfrequency. The integration stops at material knots. The independent derivative uses the propagated slope and two integral moments of inverse rigidity. Compare two integration tolerances and quadrature orders. Floating point differences from an interval are distances to its nearest endpoint when outside and zero inside. The interval calculation supplies the mathematical sign test.

[Figure S7](checks/station_figure.py) uses the original four data files for the search and draws the two lower panels from the geometry checks. [Figure S64](checks/exchange_figure.py) reads fixed-carrier contrasts and full-band decisions. The [solver display map](checks/placements.json) determines the captions and labels of the intermediate plots. The component solver supplies the first four panels of Figures S7 and S56. Run the controls or the stand-alone figure command to include the two further panels of Figure S7 and the four further panels of Figure S56. The device figures are read from the matching demand tree.

## Independent control path

1. The tower control checks eleven matching coordinates and masses, integrates the piecewise linear tower properties against the modal polynomial using rational arithmetic and compares the result with two Gaussian quadratures. MATLAB repeats each of 768 settings at both input precisions. The control has its own `--task tower` entry with a work path and the native tools. Only the single-mode projection changes. A stand-alone call checks the integrated properties and paired peaks. The full reconstruction also checks the worksheet response against the original variant.
2. A reduced pilot of 32 scans precedes 96 full corner scans. The validation branch starts each frequency search without the priming value. It verifies intersections of 864 channel enclosures, the direction of the controlling error and the decision at each of the 96 cases. The stopping check for the full peaks uses an upper to lower ratio of at most one plus 1.0002 times ten to the power of minus eight. The local calls and the residual checks are accounted separately. The pilot is excluded from the scientific counts.
3. The denominator exchange holds one carrier, one rotor speed and one sector fixed for each route. For every matched case, a zero error, an adverse error and its reversal are compared on the two resolutions. The 54 comparisons are paired. Only a strict lower bound above the threshold excludes a command at one point. Complete band bounds are needed for feasibility. Inspect the policy interval at the original integer radius before interpreting any counterfactual.
4. A successful `compare` repeats the input and output checks, tests the linked figure data, and checks every control CSV except for the elapsed-time fields in cost tables. Every recorded run also has its own timing and input receipts. Matching a computed result here is evidence of internal reproducibility for those models and inputs.



## Force and device travel at the tip peak

[Device equilibrium](checks/device_order.py) reads five matched cases from the balance calculations. The device table records the actual inertance including its ratio. Multiply the supplied stiffness and viscous damping coefficients by 1000 to enter SI units. Join all harmonics on method, setting owner, receiving path, stiffness, damping, carrier, speed and sector. A shortened decimal summary must return the same binary floating point command as the optimum table. Use the longer tabulated coefficients in the equilibrium check.

Reconstruct the complex elastic force from the numerical amplitude and phase of device displacement at each order. This check computes the force independently of the blade motion. Accumulate the squared complex errors over the complete series and divide by the squared norm of the elastic force series. Record an upper estimate of its square root. The required relative agreement is 1e-10. Use integer square roots with rational inputs for the bounds on the magnitude of each archived complex coefficient. The square root brackets have width 1e-48 in the input units. Form phase bounds before rounding or converting to display units.

For the envelope check, evaluate the full trigonometric sum directly at 16 384 phases. Bound the peak missed between samples using the second derivative estimate. Require overlap with the 4096 phase calculation within 2e-12 of the larger peak to accommodate floating point evaluation. The 40 complex series and the 20 pairs are dependent evaluations on the same host model.

[Figure S56](checks/device_figure.py) reads three tables from the rotor analysis and four files from the force and travel checks. The response witnesses and equilibrium checks are archived in the [device folder](observations/device). Keep the carrier ratio distinct from the ratio of the maximum phase envelopes. The latter can occur at different phases on the two paths.

### Page scale and editable sources

The quantitative drawing program reads the physical size and pixel counts of an in-memory reference metafile before setting the viewport. The independent [page check](checks/page_mapping.py) compares both axes against the expected device extent from the frame and header. Rounding to the nearest pixel allows a discrepancy of at most half a pixel. The `plot-values` check includes this test. Run the following command to test the page scale alone.

```powershell
& $calc -B checks/page_mapping.py (Join-Path $job 'figures')
```

For the five native drawings, Microsoft PowerPoint opens a private copy in the background. Editing and read-back use separate connections. A file already open for editing or reading, a mismatched path or access mode and a change in the copy during connection each stop the operation. These slides require separate checks of their text, shapes, links, corresponding PDF and EMF files and display in the assembled document.

Each native diagram uses a fresh work copy. A PowerPoint interface interruption can restart the affected diagram in a new temporary folder. The limit is four drawing attempts per diagram. A failed geometry, connection, file identity or vector check stops the run. Preserve the record of a failed run and start again in an empty work folder. Evaluate a drawing set only after a successful return and the checks on all sources, exports and plotted values.

## Distinguishing harmonic content from peak location

Run `controls` in the same work tree as the rotor solution. The [component check](checks/sideband_test.py) reads the two responses at each of 20 fixed pairs of tip peak witnesses. It retains eight sets of terms in the observed complex series without changing the solved motion. The magnitude is normalized by the square root of three. Removing a coefficient here does not remove a coupling term from the equations of motion.

The [carrier calculation](checks/sideband_controls.py) independently assembles both equilibrated paths for the retained unloaded command at the higher tension. It repeats the two stored frequencies and checks each force and travel vector against the original harmonics to a relative tolerance of 1e-9. It then uses three common frequencies and searches for each local tip maximum within 0.002 rad/s of its witness. A bounded scalar search on the frequency increment is followed by symmetric quadratic interpolation at steps of 0.0001 and 0.000025 rad/s. The original harmonic system is solved at every proposed vertex. Differences between the fitted frequencies and the bounded search must be below 0.000002 rad/s. Local peak estimates do not replace the certified gain bounds.

Each probe fixes both physical command components. A change to either component, a port residual or reciprocity defect of at least 1e-10, or a device reaction error of at least 1e-9 stops the calculation. The independent variable is the forcing frequency in rad/s. These are repeat evaluations of a deterministic model. No further tuning or sampling of blades is involved.

To reproduce the local solves alone, run the following command in the package directory. Use an empty output directory outside the package. The full `controls` task uses its projected result tree as the input instead of the supplied numerical tree.

```powershell
$detail = Join-Path $root 'carrier-detail'
New-Item -ItemType Directory -Path $detail -ErrorAction Stop | Out-Null
& $calc -B checks/sideband_controls.py numerical $detail
```

The `audit` task checks the stored probes, recomputes the retained spectra at the original witnesses and reconstructs the comparison intervals from the archived complex amplitudes. The `compare` task performs these checks on the isolated run. Both apply the [carrier checks](checks/carrier_check.py). A new `controls` run solves the shifted systems again. Each comparison file uses the exact decimal strings of its own harmonic coefficients. Small floating point changes in another environment can change the last digits of a fitted frequency and fail strict file comparison. Compare the measured quantities and their signs separately in that event.

For each series the algorithm uses a transform of length 65536 to suggest a lower witness. It checks that witness with a rational half angle coordinate. Two signed semicircles cover all phases. Clearing the positive denominator of the squared modulus gives an integer polynomial for a proposed upper bound. Nonnegative Bernstein coefficients on each terminal subinterval prove the bound. Midpoint subdivision uses integer arithmetic. Unresolved bounds raise an error. Lower and upper limits round outwards. Bounds hold for the retained decimal spectra at the listed frequencies. They exclude uncertainties in the model and the location of the true peak.

## Cross checks using separate calculations

The [independent readout](checks/review_readings.py) runs in memory during audit, arithmetic and comparison. It rebuilds integer decisions from the corner and band tables, verifies quadtree coverage by collapsing complete groups of siblings and checks the fixed frequency exchanges. It also estimates extrema from the derivative of each autocorrelation polynomial and checks the result against an 8192 point phase grid and the integer interval proof. This calculation uses floating point roots. The stopping tolerance is 0.0000001 ppm for the signed ratios. The integer procedure supplies the bounds. The numerical observations share inputs and carry no replication weights.

Run this command in a new location to export the six diagnostic tables from the supplied results.

```powershell
& $calc -B checks/review_readings.py --work (Join-Path $root 'independent-readings')
```

The exports cover nine feasibility boundaries, 24 groups of corners, 54 conditional comparisons, two rows of classification counts, 656 comparisons of phase maxima and six local frequency checks. The upper and lower endpoints in these tables retain the numerical precision used in the tests.

## Plot assignment check

The [solver plot ledger](checks/plot_links.csv) fixes the panel, plotted file, scientific input, row count and field order. The [value check](checks/figure_values.py) requires every association exactly once. Figure S45 needs both the threshold records and the nominal inertance. Projected tables use a multiset comparison so that a repeated row cannot use the same source occurrence twice. The relative serialization tolerance is 2e-13 with zero absolute tolerance. Plot files, scientific inputs and source metadata also carry content digests. The separate figure manifest checks the registered placement, native format, caption, PDF and EMF. For the manuscript layout, the [artwork workflow](README.md) reads the adjacent Figures directory. The article_data entries in [Drawing.json](Drawing.json) map 500 links to their panels, input paths and data fields. The check uses the tables emitted by each drawing program, including all six panels of Fig. S63. It compares numerical values under the same tolerance as the solver plots. The 94 quantitative metafiles are also checked for physical size and device coordinates.

## Cross checks at common and separately selected carriers

```powershell
Invoke-CableStudy --task endpoints --work (Join-Path $root 'endpoint')
```

The [calculation](checks/endpoint_check.py) uses the archived inputs in a new work directory. During a full reconstruction it reads the new geometry, controls, frequency cells and peak witnesses. The pilot action of that script takes one mesh and one tension. The unit action tests exact single and double harmonic maxima, indexing, equality and denser Fourier sums. This targeted check runs serially to reuse the two response solutions for all selections at each carrier.

The diagnostic follows the signed comparisons. It covers every minimum signed margin below one part per million on the midpoint or final span, all combinations with a crossing outside the refined span and all changes of rank after separate maximization. Duplicate evaluations have identical gain brackets. The stored point values test the continuous calculation at selected frequencies. They do not provide an interval proof across the gaps between them.

## Three separate blade equations

The `blades` task tests the cyclic reduction in the same finite physical model. Use an empty directory for a targeted repeat using the supplied peak frequencies and solution spectra.

```powershell
$blades = Join-Path $root 'three_blades'
Invoke-CableStudy --task blades --work $blades --workers 3
```

After a new rotor solve the same command reads the reconstituted beam and output tables from that calculation. Run the demand, spectral, carrier and endpoints tasks first if running the components separately against a new solve. A full rebuild invokes the physical calculation after the endpoint checks. The program writes to `physical_blades` in the specified work directory and never resumes from a previous set of physical solutions. Use a fresh destination for a targeted repeat. The [physical and dense kernels](checks/blade_solver.py) and the [comparison program](checks/blade_review.py) can also be tested through `python -B checks/blade_review.py unit` and `python -B checks/blade_review.py pilot --work <isolated_directory>`. The pilot uses 384 elements, six sidebands on each side and 100 microstrain. The single worker and multiworker paths call the same solver.

The physical equations keep the three complex load phases, three displacement arrays and all signed tower orders. They use the same stiffness-normalised beam inputs, initial tension, commands and structural damping as the cyclic calculation. No projection onto one cyclic sector enters the physical solve. For each order the terminal equation supplies the end displacement as a multiple of the cable coordinate. Elimination gives the dynamic stiffness of a condensed terminal. The inverse of each unmodulated beam block then follows from a rank-one update to the diagonal receptance. This inverse is used with the complete tower Schur complement. Gravity enters the forcing correction through three physical azimuths. A Krylov iteration is available when that correction converges slowly.

A separate check uses zero-padded Fourier transforms to apply each cosine in physical angle. In the tower equation the harmonic acceleration acts after multiplying by the cosine. In the blade equation the tower acceleration is multiplied by the cosine. The residuals test both equations and the original terminal balance. The small dense systems use angular quadrature and retain the terminal coordinates. They include cases without either coupling, with each coupling alone and with both present. The negative controls deliberately interchange the tower derivative and angular modulation, reverse a travelling input, or omit the unit load factor.

At each stored channel peak the three complex spectra are compared with the cyclic solution after restoring the azimuth phase and the physical amplitude. The three-blade tip gain is a joint Euclidean norm. For each elastic force and travel spectrum the physical blade maximum is bounded by angular sampling with a projection remainder equal to half the squared angular half-step times the sum of coefficient moduli weighted by squared order. The nine shared peak and crossing locations are solved once and checked against both tables. At the additional sites a new cyclic solve supplies the reference complex spectra. The phase reconstruction of selected orders then compares the signs directly for all three blades. Each spectrum difference and residual must be below one part in a billion. For scalar bounds the program first records any raw gap and requires that it lie within the arithmetic allowance. The stored sign must be obtained without borrowing that allowance. All checks refer to the same sensitivity inputs and finite orders. No experimental record enters this calculation.

The audit checks coverage, nonnegative residuals and differences, site and output identities, and sign agreement. Replay and comparison also verify the three new CSV files against their numerical archive. Differences after changing the numerical libraries require inspection of the output arrays and residuals before replacing the reference records.

## Which path and channel control device sizing

```powershell
Invoke-CableStudy --task channels --work (Join-Path $root 'selections')
```

An empty work directory selects the archived demand calculations. The [selection program](checks/channel_release.py) repeats the arithmetic and checks three files against the archive before rendering Figure S69. A stand-alone demand replay requires four matching input digests. When a rotor run is present the full demand comparison must also pass. To use a fresh demand calculation, specify its work directory before the switch_review and Figure_S69 folders are created. Both the complete run and the controls task include the calculation and the figure. Comparisons reuse the underlying rotor solve only when the prescribed parameters and settings agree.

The calculation reads decimal endpoints as rational numbers. It verifies the dominant tip channel against all alternatives and retains all eligible cells of that channel. It maximizes elastic force and travel separately. Peak values common to both searches cancel exactly in the ratio of gains. The tests include both the retention of a maximum and equal fractional losses of force and travel. An unresolved maximum stops the classification. Output enclosures round outwards. The two ends of an open interval of guaranteed disagreement round inwards. These rational operations apply to the reported numerical bounds and do not remove model uncertainty.

## Recovering admissible input from retained peaks

With the PowerShell variables above, choose a new work path.

```powershell
Invoke-CableStudy --task allowance --work (Join-Path $root 'input-limits')
```

The command checks the archive, reconstructs the selection tables in memory from the device study and evaluates [input limits](checks/input_limits.py). It writes four CSV files under allowance. The numerical interpreter is sufficient. An existing switch_review directory can supply the channel results if the allowance directory does not yet exist. A rotor or device study in that work area requires corresponding upstream checks. A partial or changed channel selection fails verification. A new calculation must use a fresh output location. The channels, controls and rebuild tasks include sizing. Both audit and compare reconstruct the four tables and check their contents. To exercise only tie cases, monotonicity, sign checks and decimal rounding, run the following command in the calculation package.

```powershell
& $calc -B checks/input_limits.py units
```

Use case and command together to join tables. First count the settings that preserve both global peaks in [recovery](allowance/recovery.csv). Then restrict [limits](allowance/limits.csv) to freq. At 3.60 MN/m the corresponding counts are 35 with both peaks, 40 with the correct limiting constraint and 37 with the correct admissible input. In the freq rows, count same_limit equal to 1 for constraint agreement and verdict equal to same for input recovery. A missed peak can change the input limit even if the same constraint governs both searches. Read both rows of [common_interval](allowance/common_interval.csv) for the inner and outer endpoints. The simultaneous interval follows from intersecting closed half lines across settings. The six ratios in [probes](allowance/probes.csv) test the decision at specified points. They do not define the interval. Its guaranteed interior includes 3.9323 through 3.9473 MN/m. The adjacent exterior ratios 3.9322 and 3.9474 MN/m each fail at one setting.

The code works on decimal enclosures using rational arithmetic. Matching input bounds are assigned only when a governing band peak is retained. The full and restricted evaluations then share the same physical maximum. In other cases the program requires strict separation or returns an unresolved decision. The reference results contain no unresolved probe. For all tables the comparison holds the tuning command, mesh, tension and harmonic order fixed. See the [data dictionary](Data_dictionary.md) for the units and the meaning of each search.

## Loads, measurement accuracy, tuning and sizing

Use the [operating workflow](Operating.md) to solve the cases in Sections S18 to S21 and compare the resulting tables. It can start directly from the archived numerical inputs. The base solver commands above regenerate the structural and reference calculations. The artwork task supplies the layouts used in the paper.

## Simultaneous decisions in Sections S21.7 to S21.9

Run these commands from Data and Code using the numerical environment specified above. Choose an empty work directory outside the distribution. Keep the supplied paths intact.

    python -B run_all.py --task joint-check
    python -B run_all.py --task joint-study --work ../study_output --workers 8

The first command tests the archived decisions and their bounds. The second recomputes the 39 tables and compares them with the supplied tables. One numerical thread per process is used for this calculation. The comparison allows a relative difference of 1e-10 or an absolute difference of 2e-12 for numerical entries and requires the same row order. The number of worker processes can be reduced on machines with less memory. The calculation uses deterministic meshes and interval subdivisions. Follow the module notes for the eigensolver and numerical tolerances.

At 131.9469 kN the measured path and the inertance reading determine the commanded stiffness and damping. The operating calculation uses the rematched paths, three speeds and a single carrier at a time. The nominal comparison uses the transfer gains for the retained and P settings in numerical/balance_results/n576_H8_T500 and the reference in loaded_tuning/references.csv. The four loading families use operating/results with external set to zero. The sector calculation checks the norm on the full tip output. The demand calculation reads the same commands and bounds elastic force and travel separately. See [tuning](loaded_tuning/README.md), [sectors](sector_check/README.md) and [device demand](loaded_demand/README.md).

At zero pretension the [grid calculation](fine_grid/README.md) includes the four design grids and four finer ones. Each grid has two damping calibrations. The bounds compare one policy across all models against the larger nominal optimum within each model. The upper and lower bounds test different sides of the same decision. The reading error and a separate hypothetical error in predicted gains are expressed in parts per million.

The artwork task reads the supplied tables. To draw the two figures alone, run the following command with a separate output directory.

    python -B design/joint_panels.py ../joint_figures



## Joint transfer at positive pretension

Run from Data and Code with the stated numerical environment and a distinct external destination for each computation.

```text
python -B run_all.py --task cross-check
python -B run_all.py --task cross-study --work ../transfer --workers 4
python -B run_all.py --task cross-figures --work ../plots
```

The study reads the 576 element solution and endpoint commands in the accompanying data. Run joint-study separately to reproduce those inputs. Both 768 element models are evaluated without changing the commands. The output trees cross_loaded/results and blade_errors/results follow the layout of the distributed tables. Compare files using the case and row labels. Run the graphics task on the distributed data to construct Figs. S78 and S79. See [transfer](cross_loaded/README.md) for individual calculations and [blade errors](blade_errors/README.md) for constraints held fixed at each probe.
