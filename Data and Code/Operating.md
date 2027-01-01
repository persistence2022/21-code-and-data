# From force definition to device limits

The calculations in [operating](operating/) and [design](design/) use the same two guided paths as the article. Sections 2, 5, 6 and 7 define the physical model and objectives. Sections S18 to S21 give the projection, perturbation analysis, maximization over individual devices and tuning decisions based on measurements. All results in the two folders are derived from a structural model. The settings, fabrication errors, measurement intervals and allowable force and travel are deterministic inputs. The uncertainty sets describe prescribed tolerances.

## Recalculate

Use the numerical Python environment and the PowerShell function and work directory in [README.md](README.md). The tasks below require NumPy and SciPy and the structural and numerical inputs in this deposit. The numerical experiments below run without the Office applications or MATLAB. The base solver and article artwork have their own requirements.

~~~powershell
$exp = Join-Path $work 'experiments'
$op = Join-Path $exp 'operating'
$cap = Join-Path $exp 'concentration'
Invoke-RotorAnalysis --task operating --work $op --workers 6
Invoke-RotorAnalysis --task frontier --inputs $op --work (Join-Path $exp 'frontier') --workers 4
Invoke-RotorAnalysis --task precision --inputs $op --work (Join-Path $exp 'precision') --workers 4
Invoke-RotorAnalysis --task concentration --inputs $op --work $cap --workers 6
Invoke-RotorAnalysis --task periodic-response --inputs $op --work (Join-Path $exp 'periodic-response') --workers 4
Invoke-RotorAnalysis --task mechanisms --inputs $op --caps $cap --work (Join-Path $exp 'mechanisms') --workers 4
$info = Join-Path $exp 'information'
$ctl = Join-Path $exp 'policy-controls'
$tr = Join-Path $exp 'policy-transfer'
$dist = Join-Path $exp 'distance'
$pool = Join-Path $exp 'comparison-inputs'
Invoke-RotorAnalysis --task information --work $info --workers 5
Invoke-RotorAnalysis --task policy-controls --inputs $info --work $ctl --workers 4
Invoke-RotorAnalysis --task policy-transfer --inputs $info --work $tr --workers 4
New-Item -ItemType Directory -Path $pool -ErrorAction Stop | Out-Null
foreach ($folder in @($info, $ctl, $tr)) {
    Get-ChildItem -LiteralPath $folder -File -Filter '*.csv' | Copy-Item -Destination $pool -ErrorAction Stop
}
Invoke-RotorAnalysis --task distance --inputs $pool --work $dist --workers 4
Get-ChildItem -LiteralPath $dist -File -Filter '*.csv' | Copy-Item -Destination $pool -ErrorAction Stop
Invoke-RotorAnalysis --task information-audit --work $pool
$speeds = Join-Path $exp 'speed-coverage'
Invoke-RotorAnalysis --task speed-coverage --inputs $info --work $speeds --workers 6
Get-ChildItem -LiteralPath $speeds -File -Filter '*.csv' | Copy-Item -Destination $pool -ErrorAction Stop
Invoke-RotorAnalysis --task speed-audit --work $pool
Invoke-RotorAnalysis --task information-figure --inputs $pool --work (Join-Path $work 'reading-figures')
Invoke-RotorAnalysis --task compare-design --work $exp
$cross = Join-Path $exp 'damping'
Invoke-RotorAnalysis --task damping-transfer --work $cross --workers 5
Invoke-RotorAnalysis --task damping-audit --work $cross
~~~

Run the measurement plots after the speed calculations. The first 30 tables are sufficient for the information checks. Copy all three speed tables to the same folder before plotting Figs. S73 to S75. To draw these figures from the supplied results, omit the inputs argument and choose a new output directory.

Keep the eleven numerical task directory names above for compare-design. The damping calculation uses its own twelve-file comparison. Each solve writes to an empty external folder. The operating task processes nine groups in sequence. To continue an interrupted calculation, repeat the first command with the same directory and add the flag `--resume`. A completed group is reusable when its file digests, input tables, program files, numerical environment and hash seed match. A changed group triggers the downstream calculations. Use a fresh directory after a change in inputs. The frontier, precision, concentration, periodic response and mechanisms tasks accept the supplied operating results when the inputs argument is omitted. The mechanisms task can also use the supplied concentration results when the caps argument is omitted. The first eleven calculations link fresh results. The damping study reads the supplied command and peak tables after the numerical comparison.

The final comparison reads 34 tables in [operating/results](operating/results/) and 77 in [design/results](design/results/). It checks file identity first. If serialization differs, it requires the same ordered rows, labels and columns, then applies a relative tolerance of 2e-12 and an absolute floor of 1e-14 to numerical fields. This test addresses repeatability of the supplied run. An optimizer or interval subdivision can take different steps in another numerical environment. Establish the enclosures and the decisions independently before interpreting such a discrepancy. The evidence task checks the inequalities directly on the supplied data.

## Forces, gains and commands

The angular coordinates Omega, omega and azimuth use rad/s, rad/s and radians. Speed and carrier are distinct. Phase increases clockwise from the vertical. A positive tangential force does positive work on relative blade displacement. External equal to zero pairs each applied force with its opposite at the translating hub. External equal to one omits those reactions. The latter adds the cosine projection of the three forces to the tower equation. Reported gains use only the Euclidean norm of the three tip force phasors. The cyclic columns C, L and U have phase increments of zero, positive 120 degrees and negative 120 degrees in blade order. The two travelling loads respectively select the lower and upper sidebands nearest the carrier.

The [force comparison](operating/reaction.py) reconstructs both paths from the matched beam, the retained command and the speed list in [the resolution study](numerical/resolution_results/speed/channels.csv). Impedance signs follow the positive complex exponential convention. The program compares a dense test system with elimination and checks the full multiblade response against projected candidates. The frequency brackets cover 5 to 9 rad/s at each rotor speed. The design points are 0.75, 1.00 and 1.27 rad/s. The speed sweep also includes 63 other points on 576 elements. A second calculation uses thirteen common speeds on 768 elements.

| Files in operating/results | Quantities |
|---|---|
| force_test | Azimuthal work discrepancy and scaled differences of the state blocks for 48 small systems |
| loads, governing | Peak by grid, route, speed, sector and reaction condition, then the winning sector with a lower bound on its lead. Gains are in micrometres per newton |
| targets, cuts | Individual minima in micrometres per newton and optimized ratios for both reference choices. The cuts give two fixed carriers per objective. The command rectangle has area 260000 in the tabulated coordinates |
| target_bands, candidates | Response brackets at fixed and optimized settings, and the searches with different starting points and resolutions |

The [objective calculations](operating/decisions.py) compute separate references for each force system. A relative objective divides each peak by the optimum on that same path. The common objective uses the larger optimum on both paths. Ratios include the leading one. To obtain a percentage excess, subtract one and multiply by 100. The candidate commands use kN/m for stiffness and kN s/m for damping. The force equations use N, m, kg and s. A k prefix on the unit scales the corresponding number by 1000 before assembly.

[interference.csv](design/results/interference.csv) holds paired and tip-only gains at the same carrier. Anchor 0 or 1 identifies which peak supplied the carrier. Direct is the norm of the response to the tower input alone. Interference and square divide the cross term and the squared norm of that response by the sum of the two gains. Their sum is the change at fixed carrier. Delta bounds the change between the two band maxima. Shift bounds what remains after subtracting the matched-carrier change. All these columns have units of micrometres per newton. Direct_error is a separate projected-solution error relative to the paired response norm.

## Inertance and tuning errors

Use [the nominal reference data](numerical/cross_results/n576_H8_load0/) on each grid, with force pairs, a reflection amplitude of 1.20 m and zero pretension. Grid C has 576 elements and eight harmonic orders per side. Grid F has 768 and ten. The shared device coefficients act on all three blades. The signs of stiffness, damping and inertance errors are independent. The error intervals are closed. Each path and grid must meet the ratio of 1.001 to its grid reference. Grid replication tests a common command across the two discretizations of the same rotor.

| Files | Meaning |
|---|---|
| operating/results/joint | Policy, path, grid, stiffness, damping and error box. Spring_radius bounds both stiffness and damping in ppm. Bias is the signed inertance shift in ppm. Mass_radius bounds the unknown part in ppm. Calibration bounds the signed reading in ppm |
| joint_vertices, joint_slabs, joint_channels | Direct corner gain brackets, carrier intervals with norm and tail bounds, and upper envelopes for each path, speed and sector |
| exclusions, support_pairs, tradeoffs | Global lower bounds from two fixed carriers over the command rectangle, the selected supports and the feasible and infeasible integer pairs |
| stability | Positivity, dissipation and multiplier limits on a reduced periodic model for inertance within 125 ppm |
| design/results/frontier, frontier_box, frontier_vertex, frontier_segment, frontier_channel | Resolved boundary of the admissible error boxes. Each row of frontier gives the feasible radii and the next tested radii. Branch distinguishes subintervals in inertance |
| frontier_exclusions, frontier_cuts | Full rectangle searches and their supporting carriers for the adjacent infeasible integer |
| frontier_display | Rounded commands in kN/m and kN s/m at each boundary. The columns four_low and four_high bound the worst excess with four decimal places. The columns low and high use the accepted precision in digits for both paths and grids |
| frontier_display_box, frontier_display_channel, frontier_display_vertex, frontier_display_segment | Full response bounds after rounding the baseline commands and before testing acceptance. The subset for each digit count includes both accepted and rejected trials |
| precision_settings, precision_segments, precision_channels, precision_corners | Delivery of the commands displayed in Table S19. These evaluations use the displayed precision before any error is applied |
| precision_reserve | Sufficient uniform relative gain errors in ppm under the assumptions in Section S19.3. The inclusive bound applies to the displayed settings. The strict bound applies to exclusion at the adjacent integer. Calibration has no adjacent exclusion test and leaves those fields blank |
| floquet, interior | Reduced stability up to 250 ppm and integration at two resolutions, and comparisons of direct interior responses with corner interpolants |

[The search](operating/retuning.py) proposes commands by matching peaks and their derivatives. [The response bound](operating/uncertainty.py) encloses the frequency band and the error box. The gain columns lo and hi are in micrometres per newton. Lower excess divides by the upper reference and upper excess divides by the lower reference. Both excesses are in ppm. A feasible setting needs an upper excess no greater than 1000. Exclusion needs a lower excess above 1000 over the entire rectangle. Vertex dominance requires a strictly positive lead exceeding four times the interpolation remainder. When this fails the bound adds the remainder to the largest vertex upper bound. The frontier task bisects the inertance interval as needed. It rounds the commands to the nearest decimal increment at four places, then tests five, six, eight and ten places in turn if the upper bound still exceeds the cap. At each point it stops at the first precision that passes on both grids. This procedure tests a rounded command. Other commands at the same precision can have different margins.

A measured correction uses a stiffness shift equal to nominal inertance times the square of 7 rad/s times the fractional reading. A positive reading raises the commanded stiffness. The residual error is the actual fractional error less the reading. The stiffness tolerance multiplies the corrected command. The extra product between the reading and the stiffness error is retained. Readings up to 100 ppm in magnitude and residuals up to 25 ppm span delivered inertance errors up to 125 ppm. The printed baselines and the optimizer output have separate upper bounds.

## Device sizing

Each configuration fixes a tension, command, mesh and harmonic order. T100 and T500 denote the two nonzero tensions of 26389.3783 and 131946.8915 N to the displayed precision. P and Q are the two paths. The command called retain uses unloaded tuning. The reference command transfers the joint setting from 576 elements and eight orders per side. On that grid it coincides with the joint command. Comparing configurations on a fixed command therefore uses the numerical values of tension, stiffness and damping instead of relying on the label alone.

[The carrier search](operating/coherent.py) combines sectors at one carrier and rotor speed. The two maxima are independent worst cases over the prescribed operating conditions. A single device on blade one represents each of the three devices by cyclic symmetry. Elastic is the incremental elastic force, in N/N, and stroke is terminal travel, in micrometres per newton. The ratio switch is in MN/m. Input is total permissible tip force norm per micrometre of allowed travel when the force allowance divided by travel is 3.60 MN/m. Multiply it by the travel in micrometres for an input in newtons. Use the smaller of the two limits for the specified device. This example uses 5000 micrometres and 18000 N.

| Prefix | Admissible set at a fixed carrier |
|---|---|
| sector | Any one cyclic column |
| equal | Equal blade amplitudes with independent phases |
| local | All load on any one blade |
| combined | Any complex vector of unit norm |
| cap600, cap700, cap800, cap900, cap975 | The largest physical blade amplitude cannot exceed 0.600, 0.700, 0.800, 0.900 or 0.975 of the total norm |

Each prefix in operating/results or design/results has four files. Bands gives accepted closed carrier intervals and lower and upper estimates for both demands. Peaks identifies the gain bracket and a near-maximizing input for each quantity, path, speed and case. The complex row is stored as response_C, response_L and response_U with real and imaginary parts. Sector and blade coefficients are optimal phasors before the common phase rotation. Realization contains the phasors after that rotation and the three-blade residual and achieved amplitude. Limits uses both paths and all three design speeds. Lower input uses both upper gains. For the upper input the denominators are both lower gains.

The tables allocation and sizing compare matched load families. The first pairs the four classes under each reaction convention. The second compares the unrestricted gain with the separately computed cyclic envelope under paired loading. Pure_limits also compares restrictions based on the channels governing tip motion. The percentages use the named denominator. A 40 percent reduction relative to the cyclic limit corresponds to about a 67 percent overestimate relative to the mixed limit. The squared physical and cyclic load fractions each sum to one. Concentration orders seven nested amplitude sets from equal to unrestricted. The local and cyclic sets help to separate the effects of phase and amplitude.

[The resolution comparisons](design/results/resolution.csv) use the same numerical command on each grid. The lower and upper differences in ppm divide by the opposite endpoints of the reference bracket. The last field of each group is the largest absolute bound. [The direct calculation](design/periodic_response.py) integrates the time-dependent mass, damping and stiffness equations using a three-stage Gauss method over one revolution. Constant compares with direct harmonic solution after suppressing gravity and tower coupling. Integrations compares the physical response row, transformed into the cyclic basis, with the Fourier solution at the four unrestricted maxima of Table S20. The change in row norm and relative error of the complex row are separate quantities.

[The drawing program](design/operating_figures.py) and [the table program](design/operating_tables.py) read the full precision responses for Fig. 20, Figs. S70 to S72 and Tables S18 to S20. Use the artwork task for the manuscript layout.

## Decisions based on two measurements

Use the same 5 MW geometry, paired forces and continuous carrier range as for the unpretensioned case above. The three delivery errors are common to all blades. Stiffness and damping differ from the respective commanded values by at most 1000 ppm. The actual inertance differs from nominal by at most 100 ppm. These bounds apply before the observations. An instrument returns the deviation with absolute reading error at most `b` ppm, so that the reading itself can reach 100 plus `b` ppm in magnitude. In Section S19.3 the reading range was specified directly. Its calibration case therefore covers a different set of true inertances.

The [policy solver](design/information.py) clips each reading to the interval with endpoints `b - 100` and `100 - b` ppm. The centre `c` indexes a worst-case interval of deviations. The actual deviation equals this centre plus `residual_ppm` in the enlarged box. Each entire interval in the box occurs for a reading equal to its centre. The unused information at readings outside the central range cannot improve a worst-case guarantee. The policy selects a command by interpolating the stored endpoint values using weight `0.5 + c / (2 * (100 - b))` on the positive endpoint. For `b = 100` use the single stored command. The nominal grid reference is held fixed while varying the delivered coefficients.

| Files under [design/results](design/results/) | Contents and units |
|---|---|
| information.csv | First bounds on the minimum worst excess with the uniform remainder. Shared denotes overlapping path readings. Identified allows the two paths to receive different commands. Lower bounds cover the command domain and upper bounds come from displayed commands. |
| policy_ends.csv | For each reading accuracy and endpoint, the unrounded proposals and nominal commands in kN/m and kN s/m. The two trial peak frequencies are in rad/s. The indicator is a dimensionless trial ratio. |
| policy_support.csv and policy_cuts.csv | Lower bound for a common reading, domain subdivision statistics and the competing responses at fixed carriers. The pair supplies a bound over all commands. |
| policy_boxes.csv | By grid and path, endpoint commands, absolute physical half-widths in kN/m, kN s/m and kg, reference and gain intervals in μm/N and excess in ppm. A lower bound for a chosen rule differs from the lower bound for arbitrary rules. |
| policy_channels.csv, policy_vertices.csv and policy_segments.csv | Speed and sector summaries, vertex peaks over the carrier band and intervals supporting uniform response bounds. Stiffness and damping errors are in ppm. Sector C is collective, L is lower and U is upper. |
| control_boxes.csv, control_channels.csv, control_vertices.csv and control_segments.csv | Identified paths and a 25 ppm reading error. Pivot uses the displayed baselines in Table S19 with clipped readings. Intercept replaces these baselines by the midpoint of each command line. Spring also uses the slope of the endpoint stiffness command. All three keep damping fixed for each path. |
| control_interior.csv | Three-blade solutions and vertex interpolation at four normalized interior points per selected channel. Peak, defect and bound are in μm/N. Fraction divides the error norm by the bound. Balance is the relative equilibrium residual. |
| control_derivatives.csv and control_slopes.csv | Local derivatives of normalized excess at the two active frequencies, command gradients per kN/m or per kN s/m, inertance sensitivities in ppm per ppm and the rebalanced slope of the local branch. Empty fields refer to centred differences at the ends of the reading range. |
| transfer_references.csv, transfer_nominal.csv and transfer_witness.csv | Two receiving grids with independent nominal references. Nominal P is bounded by a full command search at two frequencies and a full band calculation at one setting. An upper bound for Q below the lower bound for P establishes the larger reference. |
| transfer_boxes.csv, transfer_channels.csv, transfer_vertices.csv and transfer_segments.csv | The endpoint commands from policy_ends.csv evaluated without retuning. Each grid uses its own reference. The codes and units coincide with the design grids. |
| transfer_stability.csv | Reduced periodic tests on the receiving grids over delivered coefficient ranges. Modes excludes the three added static directions. The multiplier ceiling bounds the spectral radius. The two direct integration results use 128 and 256 steps per turn. |
| distance_pairs.csv and distance_channels.csv | Pairwise distances in the delivered coefficients, squared distance bounds, peak separations in μm/N and ratios to the uniform or distance-based remainders. The critical competitor minimizes the ratio. |
| distance_interior.csv | Direct responses and variance bounds at midpoints of the two critical parameter vectors for channels resolved by using distances. |
| distance_outcomes.csv | Bounds for the proposed endpoint rules and controls, including the number of resolved channels. The transfer rows concern the two receiving grids alone. |
| distance_decisions.csv | Bounds on the two-grid minimax excess and their widths in ppm. The uniform width and the distance-based width refer to the same lower bound. |
| distance_information.csv | Lower and upper bounds in ppm for both grid sets, signed margins to 1000 ppm and sufficient model accuracy for acceptance or exclusion. A value of zero in an accuracy column denotes no positive allowance from that test. |
| distance_benefit.csv | Comparisons of a stationary path measurement with an inertance reading, and bounds on the additional value of path identification. Differences subtract path-only excess from inertance-only excess. Positive values favour the path. The interval from window_from inclusive to window_to exclusive applies when certified equals one. Within that interval the combination suffices and neither measurement alone does. |

The [receiving calculation](design/receiving.py) preserves device parameters, geometry and command precision. The [local derivative](design/peak_derivative.py) uses the terminal receptance and compares with centred differences in the full blade coordinates. The [distance calculation](design/separation.py) retains both bounds. Its four-grid lower bound follows by inclusion of the design grids. The upper bound is the greater of the two upper bounds for the same policy. Neither bound treats grid count as a sample size.

The [policy checks](design/policy_check.py) reconstruct the parameter combinations, channel and frequency coverage, delivered coefficients and ratios. The [distance checks](design/distance_check.py) use the squared impedance difference as a convex quadratic in squared frequency. They test its maximum at the two ends of every corresponding range and reconstruct the decision inequalities. To check the included 30 files directly, use `Invoke-RotorAnalysis --task information-audit` without a work folder. To test the eight design files by themselves, use `Invoke-RotorAnalysis --task compare-information --work $info` after the first measurement solve. Use [policy_plot.py](design/policy_plot.py) through the artwork task for Figs. S73 to S75 and the same table program as above for Tables S21 and S22.

## Additional rotor speeds

[Speed coverage](design/speed_coverage.py) selects the other 63 speeds of the 66-speed sweep from [governing.csv](operating/results/governing.csv). The spacing of the regular grid is 0.008125 rad/s. The three design speeds include an additional point at 1.00 rad/s. The test adds operating cases while holding the two original reference values fixed. It uses the known-path commands for readings accurate to 25 or 53 ppm. Path labels, meshes and frequency bounds have the same meaning as for the original design.

For each path a rectangular set encloses the delivered stiffness, damping and inertance ranges of both rules. The outer vertex flags sk and sd are signed labels of magnitude 1000, identifying the low and high limits. Centre and residual columns are inactive in these rows. The mass deviation dm is in ppm. The threshold for stopping with the outer bound is 896 ppm, below the smaller of the two design excesses. A higher upper bound triggers evaluation of both reading laws in the channel. These rows retain the centre, residual and actual setting errors in ppm. The output includes the enclosing set even when that set contains unattainable values. An excessive response from an outer vertex alone does not establish failure of either policy.

The three tables speed_channels.csv, speed_vertices.csv and speed_segments.csv in [design/results](design/results/) hold the channel bounds, corner peaks and interval estimates of the interpolation remainder. Lower and upper gains are in μm/N. Stiffness, damping and mass use kN/m, kN s/m and kg. A relative excess is in ppm. The [speed checks](design/speed_check.py) reconstruct every tested speed, command range, subdivision and maximum. For a stand-alone check of these tables and policy_ends.csv, run `Invoke-RotorAnalysis --task speed-audit` without a work path.


## Response assembly and damping calibration

The [carrier calculation](design/reading_reassembly.py) reads the station properties and the two prescribed paths. It uses the settings, loads, carriers and gain bounds of the supplied design tables and the nominal references. In [peak_reassembly.csv](design/independent/reassembly/peak_reassembly.csv), the direct solution retains the full beam. The two matched responses use independent curvature coordinates, 48 or 96 modes and four static load directions at the same damping coefficient. The second coefficient comes from the first stationary frequency in curvature coordinates. The columns alpha and alpha_curvature are in inverse seconds. Omega and omega are rotor and carrier frequencies in rad/s. Gains are in μm/N. The two ratios use the larger of the two nominal carrier gains computed at a fixed setting with the corresponding damping. The difference scaled by a million is a check at fixed frequencies.

[Recalibration](design/damping_transfer.py) solves a separate nominal tuning problem on each grid at the second damping coefficient. The four decisions use the shared command at 17 ppm and the path-specific commands at 25, 53 and 100 ppm. Only the reference settings are optimized. The commands are read from [policy_ends.csv](design/results/policy_ends.csv). The [calibrated tables](design/independent/calibrated/) give reference intervals, supporting frequencies, nominal peaks, stability bounds, delivered settings and their gains, interpolation remainders and the resulting decision bounds. The field definitions for the policies, channel pairs and outcomes follow the measurement study above. Excesses here use the recalibrated optimum. Combine upper bounds over both calibrations by taking their maximum.

[Table S23](../Tables/Table_S23.csv) combines bounds from both calibrations. The [table program](design/operating_tables.py) uses separate reference gains for each grid. It keeps the initial reference only for the comparison labelled Fixed.

The [checks](design/damping_check.py) identify the carriers, test the direct and reduced gains, rebuild the error ranges and compare the reference, stability and gain bounds. Run `Invoke-RotorAnalysis --task damping-audit` without a work directory for the supplied tables. With the work directory both commands also compare all twelve tables with the supplied results. The [comparison](design/compare.py) requires the same column names, row order and text. Numeric entries may differ by the larger of an absolute tolerance of 1e-14 and a relative tolerance of 2e-12.

The check returns two kinds of gain tolerance in ppm. For a given accuracy, `tolerance` compares the upper ratio for both readings with 1.001 using opposite gain errors. The `ordering` values compare a reading alone at 17 ppm with the path alone, then the path alone with a reading alone at 18 ppm. The ratio distortion enters twice when comparing two options. These are sufficient thresholds for the specified models and supplied bounds.
