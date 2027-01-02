# Cable path identifiability and the transfer of inerter tuning in rotating wind turbine blades

This repository contains the inputs, numerical results, analysis programs and artwork for the study. The calculations test whether one inerter setting controls the edgewise response for two cable paths that give the same stationary readings. They also resolve the effects of hub reactions, joint errors in the terminal parameters and coherent blade loads on the design. For a fixed range of true inertance errors, the calculations compare the value of identifying the cable path, measuring inertance and using both measurements.

## Start here

Download this repository as a ZIP archive and extract it to a short, writable location. For Git, preserve the stored line endings during checkout.

```text
git clone --config core.autocrlf=false --depth 1 https://github.com/persistence2022/21-code-and-data.git
```

Keep the four directories together. Open a terminal in `Data and Code` and follow the [environment guide](Data%20and%20Code/Environment.md). Use the numerical Python environment for the following checks. Detailed instructions are in the [task guide](Data%20and%20Code/README.md).

```text
python -B run_all.py --task evidence
python -B run_all.py --task audit
```

The first command checks the supplementary evidence and the geometry of Fig. 1. The second checks the file inventory and the saved numerical results. To solve the rotor equations again, follow the [reconstruction procedure](Data%20and%20Code/Reproduction.md) and use a separate empty work directory. The [environment guide](Data%20and%20Code/Environment.md) identifies which calculations require MATLAB or desktop PowerPoint on Windows.

## Coupled design checks

For the joint assessment in Sections S21.7 to S21.9, run these commands from Data and Code. Use a fresh output path for the second command.

```text
python -B run_all.py --task joint-check
python -B run_all.py --task joint-study --work ../study_output --workers 8
```

The [mesh comparison](Data%20and%20Code/fine_grid/results/summary.csv) reports the performance of each policy. The [command bounds](Data%20and%20Code/fine_grid/results/lower.csv) quantify the best achievable performance across the eight grids and both calibrations at zero pretension. The [measurement rules](Data%20and%20Code/loaded_tuning/commands.csv), [tip operator](Data%20and%20Code/sector_check/transfer.csv) and [device limits](Data%20and%20Code/loaded_demand/results/limits.csv) refer to the matched paths at 131.9469 kN. The model uses a common carrier and shared deviations across all three blades.

## Pretension, discretization and blade interaction

The [transfer table](Data%20and%20Code/cross_loaded/results/summary.csv) applies the same commands to the original mesh and two finer models. The [blade forces](Data%20and%20Code/blade_errors/results/cyclic.csv) use fixed inputs with blade-specific stiffness and damping deviations. The [tower comparison](Data%20and%20Code/blade_errors/results/tower.csv) isolates feedback between blades. Use the following commands from Data and Code with a new output directory for each calculation.

```text
python -B run_all.py --task cross-check
python -B run_all.py --task cross-study --work ../joint_transfer --workers 4
python -B run_all.py --task cross-figures --work ../transfer_plots
```

## Locate the evidence

| Material | Contents |
| --- | --- |
| [Structural inputs](Data%20and%20Code/Input_sources.md) | Sources, dimensional conventions and benchmark properties |
| [Numerical results](Data%20and%20Code/Data_dictionary.md) | Computed responses, design variables, tolerances and field definitions |
| [Operating conditions](Data%20and%20Code/Operating.md) | Load projection, joint tolerances, command precision, calibration and device limits for single and combined loads |
| [Figures](Figures/) | Vector drawings, editable illustrations and [plotting sources](Figures/Sources/Index.csv) |
| [Tables](Tables/) | Numerical tables for the article and supplement |
| [Captions](Data%20and%20Code/Captions.csv) | Figure and table identifiers, descriptions and locations |
| [References](References/Bibliographic_details.csv) | Bibliographic records for the cited works |

The results are deterministic model evaluations. [Frontier settings](Data%20and%20Code/design/results/frontier_display.csv) distinguish numerical command precision from physical error tolerances. The [load cases](Data%20and%20Code/operating/results/allocation.csv) share a common norm of the tip force amplitudes. See [amplitude bounds](Data%20and%20Code/design/results/concentration.csv) for the intermediate cases.

The [measurement bounds](Data%20and%20Code/design/results/distance_information.csv) use a fixed range of true inertance deviations. The [commands](Data%20and%20Code/design/results/policy_ends.csv) give the endpoints of each interpolation rule. The [recalibrated bounds](Data%20and%20Code/design/independent/calibrated/distance_outcomes.csv) use the optimum under the same damping calibration as the evaluated response. See [Operating conditions](Data%20and%20Code/Operating.md) for the definitions of the bounds and the comparisons at additional speeds.

The [input limits](Data%20and%20Code/allowance/limits.csv) distinguish agreement on the binding constraint from agreement on the admissible excitation. For the rows labelled `freq`, use `same_limit` for the former and `verdict` for the latter.

The [file inventory](Data%20and%20Code/Files.csv) records paths, byte counts and SHA-256 digests for the four directories, excluding the inventory itself. Third-party software requirements and notices are in the environment guide.
