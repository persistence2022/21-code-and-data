# From force definition to device limits

The calculations in [operating](operating/) and [design](design/) use the same two guided paths as the article. Sections 2, 5, 6 and 7 define the physical model and objectives. Sections S18 to S20 give the projection, perturbation analysis and single-device maximization. All results in the two folders are derived from a structural model. The settings, errors, measured-error intervals and allowable force and travel are deterministic inputs. No hardware population is sampled.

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
Invoke-RotorAnalysis --task compare-design --work $exp
~~~

Keep all six directory names for the final comparison. Each solve writes to an empty external folder. The operating task processes nine groups in sequence. To continue an interrupted calculation, repeat the first command with the same directory and add the flag `--resume`. A completed group is reusable when its file digests, input tables, program files, numerical environment and hash seed match. A changed group triggers the downstream calculations. Use a fresh directory after a change in inputs. The other five tasks accept the shipped operating results when the inputs argument is omitted. The mechanisms task can also use the supplied concentration results when the caps argument is omitted. The full command sequence above links fresh results.

The final comparison reads 34 tables in [operating/results](operating/results/) and 44 in [design/results](design/results/). It checks file identity first. If serialization differs, it requires the same ordered rows, labels and columns, then applies a relative tolerance of 2e-12 and an absolute floor of 1e-14 to numerical fields. This test addresses repeatability of the supplied run. An optimizer or interval subdivision can take different steps in another numerical environment. Establish the enclosures and the decisions independently before interpreting such a discrepancy. The evidence task checks the inequalities directly on the supplied data.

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
