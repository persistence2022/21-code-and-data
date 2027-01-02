# Joint tuning under pretension

Run these commands in Data and Code with the numerical dependencies installed. Supply a new output directory. Both steps use the CPU only.

```text
python -B loaded_tuning/loaded.py ../output/loaded --workers 4
python -B loaded_tuning/replay.py ../output/loaded
```

The script paths are relative to the package. The first calculation rebuilds the 576 element rotor with eight orders on each side from the structural inputs and the matching equations. It reads the matching geometry and optimum table from numerical/balance_results/n576_H8_T500 as checks and starting values. Temporary files are created under the system temporary directory. The second calculation uses the new tables. It solves the three physical blade equations and also uses independently assembled nodal modes in multiblade coordinates. Use Python with assertions enabled. The programs set the main numerical libraries to one thread per worker.

## Conditions

The two paths have a reflection amplitude of 1.20 m and a nominal cable strain of 0.0005. The balancing forces and moments are represented by constant generalized loads throughout each vibration calculation. The equilibrium reaction at guide 5 is the signed transverse force exerted by the cable on that guide before adding the balancing load. Path P gives a negative force and path Q a positive force. The absolute reading error must be smaller than the smaller absolute force. A zero reading cannot discriminate the two paths at contact.

All gains use tangential tip forces balanced by hub reactions. The objective is the largest norm of the relative tip response over the three cyclic sectors and the three rotor speeds of 0.75, 1.00 and 1.27 rad/s. The carrier ranges from 5 to 9 rad/s. The reference is the larger of the separate nominal optima at the prescribed pretension. The target is 1.001 times that reference.

Stiffness and damping have independent multiplicative errors up to 1000 ppm each. The true inertance deviation is at most 100 ppm of nominal. Each deviation is common to the three blades. The inertance reading may differ from the true deviation by 25 ppm of nominal. Clip that reading to the interval from −75 to +75 ppm. Interpolate linearly between the two command rows for the identified path. The actual deviation is the clipped centre plus a residual between −25 and +25 ppm. Every full residual interval is attained for the corresponding central reading.

The endpoint commands balance the collective peak at 0.75 rad/s and the upper travelling peak at 1.27 rad/s. The command search spans 0 to 2000 kN/m and 80 to 210 kN s/m. Recorded stiffness and damping endpoints are rounded to four decimal places before use. A candidate optimum supplies supporting frequencies. Lower bounds use a cover of the whole command rectangle. Upper bounds use continuous carrier enclosures of the full delivered policy. The carrier calculation retains eight modes and three static directions with a Schur bound on omitted modes. The uncertainty test uses the distance dependent variance bound of Section S21. The storage test covers 561.9 to 566.6 kN/m, 114.6 to 115.3 kN s/m and the entire inertance range.

## Tables

- commands.csv gives the path, clipped centre in ppm, stiffness in kN/m and damping in kN s/m.
- observation.csv gives the guide location in m, transverse force per unit tension, pretension in N and signed force in kN.
- references.csv, nominal.csv and support.csv give the separate nominal optima, sector gains and supporting frequencies.
- exclusions.csv and cuts.csv give all-command lower bounds and the two supporting states per information set. The two cases without an inertance reading use the full interval with centre zero. The exact reading test uses +100 ppm. The joint test uses +75 ppm.
- loaded_boxes.csv, loaded_channels.csv, loaded_vertices.csv and loaded_segments.csv give policy ranges, sector enclosures, vertex gains and interval remainders. The fields dk, dd and dm denote relative deviations in ppm. Delivered parameters use kN/m, kN s/m and kg. The half widths dk_max, dd_max and dm_max use those same dimensional units.
- separations.csv and bounds.csv give each distance test and its resulting upper bound. In policy.csv the lower_at_policy field applies to the specified rule. The lower bound in exclusions.csv applies to every rule with the indicated information.
- stability.csv gives the storage and decay test on 24 and 48 modes with static enrichment and the central monodromy radii for two time resolutions.
- responses.csv contains two probes per channel using a leading vertex and an interior point at the same carrier. The gains are in μm/N. The relative errors compare nodal multiblade calculations with the physical blade equations.

- gain_error.csv applies the gain uncertainty factor of Section 6.2 to the common reference and delivered peaks, with opposite signs. The 50 ppm perturbation is a hypothetical uniform relative gain error on each path with unchanged observation sets. The critical error is inclusive for the feasible upper bound and strict for exclusions. It is a sufficient mathematical tolerance.

To use the published tables directly, specify both the directory containing the tables and a separate output directory. The script locates the solver modules and numerical inputs relative to its own file.

```text
python -B loaded_tuning/replay.py loaded_tuning ../output/probes
```

The second command form leaves the supplied tables unchanged. The parameter tests include all endpoint states, complete frequency coverage, separation at every channel and the consistency of the worst corner with the bound. The nominal optimum and the exclusion search use a cover of the continuous command domain. The command rule and the sizing calculation use the same four endpoint commands.