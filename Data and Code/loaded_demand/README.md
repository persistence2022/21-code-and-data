# Device demand under path specific tuning

## Calculation

Use the Python environment in the parent directory. Run the commands below from Data and Code. Choose a fresh destination outside that directory. The output folders use the installed Python temporary directory for the structural assembly. The four programs use either the supplied endpoint policy in loaded_tuning or the result of rebuilding that policy.

```text
python -B loaded_demand/demands.py --output ../demand_results --jobs 4
python -B loaded_demand/allocation.py --output ../demand_results --jobs 4
python -B loaded_demand/demand_check.py --source ../demand_results --interior ../demand_results
python -B loaded_demand/joint_check.py --source ../demand_results --output ../demand_results
```

The first three commands accept an alternative policy table with `--commands`. For the last command, supply the corresponding loaded tuning directory with `--tuning`. The supplied result tables reside in results. The short command `python loaded_demand/demand_check.py` reads the stored bounds. Keep Python assertions enabled. Up to six worker processes are supported. Each process uses a single BLAS thread.

## Physical model and inputs

The loaded 5 MW branches P and Q use 576 beam elements and eight orders on either side of the carrier. The preload is 131946.8914507713 N. Rebuild the matched paths using the original beam tables and check the physical parameters against numerical/balance_results/n576_H8_T500. Use the signed transverse reaction at guide 5 for identification as in loaded_tuning. The receiving blade and its two companions use the same path, controller and delivery errors. The hub balances the tangential forces. Each complex load vector at one carrier has Euclidean norm 1 N before scaling. Rotor speed takes the values 0.75, 1.00 and 1.27 rad/s. The carrier varies continuously from 5 to 9 rad/s.

The four controls of the uncertainty box are the clipped reading centre from −75 to 75 ppm, the residual from −25 to 25 ppm and two relative delivery errors from −1000 to 1000 ppm. Values in ppm use the nominal inertance or the individual commanded stiffness and damping. The true inertance deviation is the centre plus the residual. Linear interpolation in the centre followed by multiplicative errors on the two settings gives a multiaffine dynamic matrix for each fixed carrier.

## Envelope calculation

For each of the 16 vertices of this box the calculation reuses operating/coherent.py and checks/demand_bound.py. The force is the elastic increment. Travel is the terminal displacement relative to the root. The force gain has units N/N and the travel gain has units μm/N. Evaluate the two gains separately on one blade, maximizing over azimuth and frequency. For a vector of sector contributions the largest absolute entry gives the cyclic gain and the Euclidean norm gives the unrestricted gain. Degree seven local carrier expansions with a Schur bound on omitted modes yield Bernstein controls. The azimuth search augments the sampled maxima by the second derivative bound. The relative stopping tolerance is 5 × 10⁻⁷ for each vertex peak.

### Extension to the full error box

At a fixed frequency let A be the dynamic matrix at the central command and let M be its inverse. Write the perturbed matrix as A + B E Bᵀ. Each column of B selects a scaled terminal coordinate. For order n write v for an upper bound on the absolute harmonic frequency in the carrier interval. Let Δk, Δd and Δm bound each absolute change from the centre in SI units. The squared weight of the selected coordinate is

$$
B_n^2=\frac{\sqrt{(\Delta k+v^2\Delta m)^2+v^2\Delta d^2}}{k_c}.
$$

This scaling gives a diagonal E with operator norm at most one. For the central input column f and the harmonic output matrix C, set

$$
a=\|B^T M B\|_2,\qquad b=\|B^T M f\|_2,\qquad z=\|C^T M B\|_2.
$$

The same frequency expansion and Schur complement bound these three norms over the entire interval. For a pair of column blocks the correction for omitted modes is the product of their residual norms divided by the positive Schur margin. For a below one, expanding the inverse through its linear term in E leaves a harmonic vector remainder bounded by abz/(1 − a). The constant and linear terms interpolate exactly from vertices because E is multiaffine. Apply the remainder bound once to the interior and once to the convex combination of vertices. The azimuth vector has Euclidean norm √17, so the pointwise gap for one sector is at most 2√17 abz/(1 − a). Take the maximum gap over sectors for cyclic forcing and their Euclidean norm for arbitrary mixtures. Convexity bounds the interpolated response by the largest vertex peak. A vertex value supplies a lower bound.

## Result tables

- frequency.csv and interpolation.csv partition the carrier band for vertex responses and for the interior remainder. Sectors C, L and U denote collective, lower travelling and upper travelling loading.
- vertices.csv lists both demands at every vertex, rotor speed, path and load family. Corner indices begin at zero. The binary digits from most to least significant select the reading centre, residual, stiffness and damping in that order. A zero digit denotes the lower endpoint.
- bounds.csv reports the largest vertex lower and upper bounds, the additional interpolation allowance and the overall upper bound at a fixed path, speed, load class and demand.
- limits.csv takes the largest force and travel gains separately. The row both uses the larger gain over the two matched paths for each demand. The admissible input is the smaller of 18000 N divided by the force gain and 5000 μm divided by the travel gain. The lower input bound uses the upper gains. The reported admitted input rounds that lower bound down to a tenth of a newton. The tension floor subtracts the largest permitted elastic increment at that input from the static preload. The switch ratio is in MN/m.
- witnesses.csv reports feasible loads for the largest lower bounds at each speed and path. Omega denotes rotor speed and omega denotes carrier frequency. The complex amplitudes have unit Euclidean norm. A common phase change can make the elastic increment negative.
- interior.csv evaluates two interior control tuples at each speed, sector and path with the three physical blade equations. Each fraction divides √17 times the harmonic interpolation error norm by the local remainder allowance.
- joint_response.csv evaluates the same load on all three physical blades at each witness. It reports the squared tip norm identity, the force and travel envelopes for that load and a further input above the upper bound. The tip norm spans all blades and harmonics. The local force and travel use one device.
- nominal_channels.csv covers exact inertance and delivery. The three archived commands retain, P and Q come from operating/results at the same preload and resolution. For new two-letter settings the first letter gives the source of the zero reading stiffness and the second gives the damping source. Each source corresponds to the mean of the two endpoint commands for that path.
- nominal_comparison.csv takes upper and lower bounds of the difference P minus Q after maximizing over the three rotor speeds and continuous carrier band for each path. For stiffness_only_P the two paths use their respective centre stiffnesses and share the damping for P. The remaining partial substitutions follow the same convention.

