# Cable path identifiability and the transfer of inerter tuning in rotating wind turbine blades

This repository contains the inputs, numerical results, analysis programs and artwork for the study. The calculations test whether one inerter setting controls the edgewise response of a rotating blade for two cable paths that give the same stationary readings.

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

## Locate the evidence

| Material | Contents |
| --- | --- |
| [Structural inputs](Data%20and%20Code/Input_sources.md) | Sources, dimensional conventions and benchmark properties |
| [Numerical results](Data%20and%20Code/Data_dictionary.md) | Computed responses, design variables, tolerances and field definitions |
| [Figures](Figures/) | Vector drawings, editable illustrations and [plotting sources](Figures/Sources/Index.csv) |
| [Tables](Tables/) | Numerical tables for the article and supplement |
| [Captions](Data%20and%20Code/Captions.csv) | Figure and table identifiers, descriptions and locations |
| [References](References/Bibliographic_details.csv) | Bibliographic records for the cited works |

The results are deterministic model evaluations. The [input limits](Data%20and%20Code/allowance/limits.csv) distinguish agreement on the binding constraint from agreement on the admissible excitation. For the rows labelled `freq`, use `same_limit` for the former and `verdict` for the latter.

The [file inventory](Data%20and%20Code/Files.csv) records paths, byte counts and SHA-256 digests for the four directories, excluding the inventory itself. Third-party software requirements and notices are in the environment guide.

