# Measurement accuracy on nested sets of rotor models

## Reproduction

Keep the complete Data and Code tree. The active inputs for this study are the 5 MW beam tables, the locked cable pair in numerical/anchor_results/locked/refined, the device constants and starting estimates used by operating/retuning.py, and the endpoint commands in design/results/policy_ends.csv. The analysis uses the Python dependencies of the surrounding archive. No new packages or random samples are needed.

From Data and Code, run the following commands with an empty destination outside the source archive. The first command checks the supplied tables without solving the model. The other two recalculate and check an independent output directory.

```text
python -B fine_grid/verify.py
python -B fine_grid/fine_compute.py ../rotor_output
python -B fine_grid/verify.py ../rotor_output
```

ROTOR_JOBS controls worker count and defaults to one. Each worker uses one BLAS thread. Eight workers are suitable on a computer with 64 GB of memory. Use fewer workers with less memory. Allow several gigabytes in the system temporary directory for the factored beams. A run constructs new beam factors in a private temporary directory, shares them across computations in that run and removes them on exit. No factors from previous runs are used.

## Model and commands

The eight meshes have 576, 768, 960, 1152, 1440, 1728, 2016 and 2304 elements per blade. The first three use 8, 10 and 12 sidebands on either side of the carrier. All others use 14. The locked geometry remains unchanged. The operating speeds are 0.75, 1.00 and 1.27 rad/s. Each of the three cyclic loads acts on the rotor at a single carrier in the continuous band from 5 to 9 rad/s. Tangential forces at the blade tips are balanced at the hub. The reference model admits signed increments at zero pretension.

Nodal and curvature refer to two evaluations of the mass proportional damping coefficient. Each mesh and calibration uses its own larger nominal optimum. The two methods evaluate a single damping prescription. The spread between them measures numerical sensitivity and does not describe a measured distribution of material properties.

The path is identified. Inertance deviation from nominal lies between −100 and +100 ppm. The reading error is bounded by b ppm. Clip the reading to the interval from b − 100 to 100 − b ppm. The sum of the clipped reading and a residual in [−b,b] covers all compatible true deviations. Interpolate stiffness and damping linearly between the corresponding endpoint commands. Relative delivery errors in stiffness and damping vary independently within ±1000 ppm. Each error applies to all blades. The clipped reading, residual and both delivery errors span a box. Terminal coefficients are multiaffine in those four coordinates.

The fixed rule uses the 53 ppm endpoints optimized on the two design meshes. The joint rule at 53 ppm increases only the stiffness at the positive reading endpoint on P from 570.1652 to 570.1658 kN/m. At 54 ppm it raises the analogous stiffness from 570.1614 to 570.1620 kN/m. The increment balances the opposing changes in collective and upper travelling peaks across meshes. These are feasible trial commands for bounding the minimum required allowance, with feasibility relative to the response target determined by the output. The 25 ppm rule retains its endpoints. No parameter is fitted separately on a receiving mesh.

## Enclosure and independent calculations

The nominal reference and the lower bounds use the sector equations and the complete stiffness and damping rectangle of Sections 2 and S21. Positive endpoint readings of +47 or +46 ppm are paired with two true deviations on path P. The collective constraint uses the curve of the 576 element beam under curvature calibration. The upper travelling constraint uses 2304 elements under nodal calibration. Each constraint has its own upper reference. Opposing delivery errors are admissible at the same reading, so every candidate command must satisfy both constraints.

For upper bounds the central terminal law is shared across the four choices of reading policy. Its scaled terminal perturbation is a diagonal polynomial of degree two in the local normalized frequency. Its norm is bounded by one. The port and tip maps use the series and modal residual bounds of the manuscript. The response of every point in the box is bounded by the central tip gain plus the product of the two coupling norms divided by one minus the terminal map norm. Where this estimate is insufficient, each of the 16 vertices of each policy is resolved. The reduced terminal equation is solved in powers through degree seven. Its full polynomial residual, the truncation terms and the modal corrections bound the error. The tip polynomial has degree at most fourteen. Bernstein control vectors bound its norm on each half of the frequency interval. The distance weighted interpolation remainder of Section S21.2 extends vertex envelopes to the entire box.

For a reference vertex c and vertex j, let U(j) be the vertex upper gain, r the interval remainder coefficient and d(c,j) the normalized terminal distance. At a fixed frequency the response norm is bounded by a convex combination of U(j) + r d(c,j)². The implementation takes the largest of these values over j, then the smallest bound over c. This argument applies even when no unique leading vertex is established. Broad frequency intervals use only the central and perturbation norms when they already imply a sufficiently small upper bound. Tight peak intervals use an absolute refinement threshold of 0.010 ppm of the lower reference. All bounds use floating point arithmetic and estimate truncation and approximation errors in the stated models.

For each governing vertex an independent search with the original frequency enclosure checks interval overlap. Reconstructing the solution of the three blade equations at the retained witness also checks force balance. The separate stability calculation uses 24 and 48 modes and the three residual directions. Its bounds apply to those reduced systems. It covers spring stiffness from 562 to 573 kN/m, damping from 114 to 116 kN s/m and inertance deviation within ±250 ppm.

## Output tables

| Table | Quantities |
|---|---|
| reference.csv | Nominal optimization bounds by grid and damping calibration. Stiffness in kN/m, damping in kN s/m, proportional damping coefficient in reciprocal seconds, gains in μm/N |
| nominal.csv and witness.csv | Nominal carrier enclosures and two supporting carriers per mesh and calibration |
| lower.csv and cuts.csv | Global lower bounds over the command rectangle and the two compatible peak constraints |
| blocks.csv | Accepted frequency intervals in rad/s, contraction and Schur tests, perturbation bound and four policy gain envelopes in μm/N. A vertex count of zero denotes the broad norm estimate |
| channels.csv | Gain bounds per path, cyclic load, speed and policy. Empty lower witness fields denote an upper screening test with no vertex search required |
| summary.csv | Bounds on the achieved excess of each specified rule in ppm relative to the matched reference. These lower endpoints apply to a given command law. The lower bounds for arbitrary laws are in lower.csv |
| direct.csv | Three blade reconstructed gains and balance residuals plus independent frequency bounds at the governing vertex |
| storage.csv | Energy metric bounds, one turn radii at two integration resolutions and static projection errors |

A feasible rule supplies an upper bound on the minimum required allowance. A two constraint exclusion applies to all rules on the joint set. Failure of one specified rule does not exclude another rule. For equal inputs and linear algebra libraries the recalculation is deterministic. Changes in eigensolver or linear algebra library can affect the nodal damping calibration. Check the actual coefficients and recompute the nominal optima together with the responses before comparing decisions.
