# Blade-specific delivery errors at positive pretension

From Data and Code use the same Python environment as for loaded_tuning. The first command requires a new output folder outside Data and Code. The second adds the fixed tower comparison to that output. The calculation is deterministic and uses one numerical thread.

```text
python -B blade_errors/independent.py ../independent_output
python -B blade_errors/tower.py ../independent_output
```

The calculations use numerical, checks, operating and cross_loaded. The four command pairs are read from loaded_tuning/commands.csv. The two tip probes use the controlling P rows of loaded_tuning/loaded_channels.csv. The four device probes use the cyclic and combined force and travel witnesses on P in loaded_demand/results/witnesses.csv. Those files specify the fixed carrier, rotor speed, clipped inertance reading, true inertance deviation and rotor angle before varying the setting errors. The carrier and rotor speed are in rad/s and the angle is in radians. Inertance is common to all three blades. The signed deviations k1 to k3 and d1 to d3 are parts per million of the commanded stiffness and damping of each device. The nominal pretension is 131.9469 kN.

## Solvers

The symmetric blades and tower are condensed in the cyclic basis with the terminal impedances removed. At order n the blade factor of sector l is exp(i(n+l)phi) divided by the square root of three. Transformation to blade coordinates precedes application of the individual terminal impedances. If X and Y map unit cable loads to shortening and tip displacement and Z is the diagonal impedance, the shortening is obtained by solving (I + XZ)a = a0. The tip response is y0 − YZa. The three right hand sides give the three cyclic columns. Taking the largest singular value of the stacked tip map allows any coherent force vector of unit norm. The largest column norm gives the maximum over pure cyclic forces. Device rows at the specified angle use the Euclidean row norm for free allocation and the largest coefficient magnitude for a pure cyclic load.

The condensed calculations use 48 modes and three static directions, with a comparison at 24 modes. Selected responses are computed again in the full finite element modal basis using separate impedances for all three blades. This second solver eliminates the tower once per carrier and iterates the periodic stiffness term. It checks blade, tower and terminal equilibrium by reconstructing the harmonic force balances. The common error results also use checks/blade_solver.py for comparison. The order study and tower comparison use the full basis.

## Tables

- results/corners.csv contains six probes, each with all 64 sign assignments. The four common cases have the same stiffness and damping errors on all blades. The remaining 60 have blade-specific settings. The origin column gives the value at the original common witness for the named response. The azimuth for tip probes is set to zero for companion device outputs. Tip and stroke gains are in μm/N, elastic force gains in N/N. The gap in ppm is the ratio of the largest singular value to the largest column norm minus one, multiplied by one million. The final column gives the largest relative difference between the six gains at 24 and 48 retained modes.
- results/directions.csv reports direct full basis checks at the common and split maxima of the named response and the largest relative tip gap for each probe. Ties between cyclic permutations can select different blades with the same gain. Relative differences compare all six gains.
- results/orders.csv records the largest common and split first device force cases at the cyclic force probe with 8, 10 and 12 orders per side. The input_N field gives the input producing 18 kN at that single force witness.
- results/cyclic.csv fixes the upper travelling force, phase, blade indexing and force vector norm of 624.4 N. Baseline uses 576 elements with eight orders per side. Fixed and refit use 768 elements with ten orders per side, retaining the reference geometry or matching it again. The six signs vary in lexicographic order, negative before positive, from index 0 to 63. Indices 64 to 66 retain the component means of the largest split assignment and impose uniform delivery, stiffness contrast alone or damping contrast alone. All forces are elastic increments in N and all travels are in mm. Full basis residuals and differences from condensation are filled for common settings, the selected split witness and the three mean comparisons.
- results/tower.csv compares the upper travelling load at indices 0, 2, 3 and 19 with the tower moving or fixed. The fixed support sets the tower coupling column to zero and retains the periodic blade stiffness. Blade 1 has the same command and actual errors throughout this comparison. The input norm is 624.4 N.

These tables describe fixed carrier tests of transfer under blade-specific errors. The counts refer to deterministic sign assignments. The band enclosures in loaded_demand and cross_loaded use common errors.
