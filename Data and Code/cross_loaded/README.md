# Transfer of a measured control law under positive pretension

These calculations use the numerical environment of the parent data package. Run them from Data and Code with Python assertions enabled and an empty external destination. The output folders for fixed and refitted geometry are independent. Numerical workers use one BLAS thread each. The default worker count is four. Temporary storage uses the system temporary directory. A single model can also be run in four successive steps by substituting demand, interior, tip and verify for all.

```text
python -B cross_loaded/transfer.py pilot fixed ../trial
python -B cross_loaded/transfer.py all fixed ../joint --workers 4
python -B cross_loaded/transfer.py all refit ../joint --workers 4
python -B cross_loaded/summarize.py ../joint
```

Use a separate pilot destination. The pilot solves one vertex for one speed and path. The full commands recalculate both paths, all three speeds, three sectors, all 16 vertices per path, and continuous carrier and phase bounds. The summary also reads the supplied 576 element tables. The package entry point in the parent directory handles the other article analyses.

## Cases and inputs

The base calculation uses 576 elements with eight sidebands each side at 131.9468914507713 kN. Its source files are loaded_tuning and loaded_demand/results. The two additional cases have 768 elements and ten sidebands each side. Both use the same tangential tip forces and balancing hub reactions, 5 to 9 rad/s carriers and rotor speeds of 0.75, 1 and 1.27 rad/s. Geometry and observation values are computed before tuning.

- fixed transfers the loaded geometry from numerical/balance_results/n576_H8_T500/match.csv and checks every station and offset against geometry.csv. Preload enters the stiffness once. The independent stiffness transformation uses a separate copy of the port coordinates.
- refit solves the three stationary matching conditions again on 768 elements at the same pretension. Its shift is the largest absolute difference from the initial loaded offsets over paths and stations.
- loaded_tuning/commands.csv provides the same four endpoint commands in all three cases. No controller parameters are fitted to a receiving mesh. The 768 element optimum table at eight sidebands supplies starting points for recomputing nominal reference peaks and supporting lower bounds. Each case uses its own larger nominal optimum.
- Each blade shares the same path and errors. True inertance varies by at most 100 ppm and the reading error is at most 25 ppm, both relative to nominal. The centre is the reading clipped to the interval from −75 to +75 ppm. Stiffness and damping commands are interpolated at that centre. Each has its own multiplicative delivery error within 0.1%.

## Requirements and direct calculations

The geometry files give SI quantities. Cta and Caa are cross and self compliance in m/N. The guide observation is the transverse cable reaction at 55.35 m before adding its equilibrium balancing load. In summary.csv, overlap_ppm is the smallest bounded relative error allowing the three stationary readout intervals to overlap, computed as the maximum absolute difference divided by the sum of the two positive readings, in ppm. It differs from the absolute error threshold for sign discrimination.

The tip folder uses the same field definitions as loaded_tuning. The three single or absent information columns contain all-command lower bounds. The both_lower field is also a lower bound for any policy on the indicated model. The interval policy_low to policy_high encloses the worst excess attained by the specified endpoint policy. The stress50 column applies opposite signs of a hypothetical uniform 50 ppm gain error to the numerator and reference of that policy. The margin_ppm column gives the corresponding sufficient uniform error allowance. The gain-error test leaves the observations unchanged. Stability records give storage bounds for 24 and 48 retained modes with three static directions.

The demand folder applies the bounds and units in loaded_demand. It includes all frequency partitions, peak witnesses, direct three-blade checks, and interior interpolation checks. The residual allowance uses the square root of 21 harmonic orders for both refined cases. The limits.csv table first maximizes each vertex upper bound and each remainder independently over the whole band. The admitted_N field rounds down the resulting lower input bound to the nearest tenth of a newton. This bound is conservative.

For a sharper enclosure, local_envelope.py takes the union of all 16 vertex partitions and the three sector remainder partitions for each path, speed, and load family. Each resulting carrier interval is contained in one cell of each original partition. Add the largest applicable vertex upper bound to the sector maximum or Euclidean norm of the three local interpolation remainders. Then maximize the sum over the common subdivision. Each demand uses its own maximum. The attained lower values are unchanged. No response samples are interpolated in frequency.

- local_partition.csv contains the local contributions and their sums.
- local_bounds.csv compares the local upper bound with the separate maxima. The left and right endpoints identify the cell giving the largest upper bound.
- local_limits.csv gives input limits and response ceilings based on the local upper bounds. The base subfolder contains only these three derived tables. The force and travel budgets are 18000 N and 5000 micrometres.
- retained_loads.csv evaluates the original 24 load witnesses on the new systems. joint_response.csv evaluates the receiving systems' own 24 adverse loads. The test fields use the first input tenth above the coarse upper bound. The check fields refer to 624.5 N and 374.8 N.
- summary.csv reports separate and local input intervals as coarse_low, coarse_high and fine_low, fine_high in N. Both are evaluated on the same mesh. Force and travel gains use N/N and micrometres/N. The probe_N inputs of 624.4 N and 374.6 N correspond to the sector and combined families. The column force_N is the elastic increment ceiling, travel_mm gives the travel ceiling, and tension_floor_N is the pretension less the elastic ceiling. The switch columns give the force allowance divided by the travel allowance in MN/m at the boundary between active constraints. The force witness is evaluated at witness_N. Its largest squared blade amplitude fraction is witness_share.

Use the maximum normalized response and the minimum admissible input across cases to evaluate a single set of endpoint commands over the finite family. Numerical interval endpoints are floating point values. They do not define a continuous limit in mesh size, harmonic order or rotor speed.

## Independent coordinate comparison

At each of the 18 path, speed and sector combinations, responses.csv contains a governing vertex and one interior state. It compares the physical three-blade gain with multiblade responses assembled from nodal stiffness and mass matrices. The nodal_comparison.csv table retains the number of relative differences exceeding 0.00001 and the largest relative change when the modal count increases from 24 to 48. Increasing the modal count alone can leave the coordinate discrepancy essentially unchanged.

The projection.csv calculation uses the same finite-element model with a separate reduction and a multiblade frequency solver. Write the prestressed stiffness at the operating speed as K = LLᵀ in strain energy coordinates. Use the symmetric eigenproblem with L⁻¹ML⁻ᵀ, taking the largest 24 or 48 eigenvalues. Orthogonalize the three transformed static input directions against these modes. Project the mass, gravity, damping and port coordinates onto the enriched basis. The extra_layer field raises the multiblade sideband count from four to five on each side, at intervals of three times the rotor speed. The 48-mode comparison uses the same relative tolerance of 0.00001. The projected_stability.csv table gives the associated reduced stability calculations. These checks share the underlying structural inputs and do not constitute measured performance data.

For a trial in which coarse and fine input bounds differ in the first decimal place, joint_response.csv uses the input certified by the separate maxima. The local_limits.csv and retained_loads.csv tables also evaluate the fixed input probes independently. The measured-path load set has the same normalization in all tables.

