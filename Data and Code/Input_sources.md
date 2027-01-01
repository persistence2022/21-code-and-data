# Structural input sources

The files in [numerical/input](numerical/input/) hold the ten primary numerical inputs with digests in [config/inputs.csv](numerical/config/inputs.csv). They supply beam parameters and selected controls. The output records are deterministic model evaluations. They contain no new experimental turbine measurements.

## The 5 MW structure

J. Jonkman, S. Butterfield, W. Musial and G. Scott. [Definition of a 5-MW Reference Wind Turbine for Offshore System Development](https://doi.org/10.2172/947422). NREL/TP-500-38060, 2009. The blade and tower tables and polynomial coefficients were checked against the report appendices and the distributed spreadsheets. The physical root radius is 1.5 m, the tip radius is 63 m and the structural span is 61.5 m. The 49 blade stations and 17 chord stations have distinct purposes. The mass factor is 1.04536 for the principal calculation. Use the unadjusted density only for the specified comparisons.

## A paired check on the tower input

The supplementary [tower distribution](checks/tower_stiffness.csv) uses the eleven entries for height fraction, linear mass and lateral flexural rigidity in the NREL report. Convert height fractions to metres over 87.6 m. Compare the other two columns directly with [the worksheet input](numerical/input/tower5.csv). The largest absolute difference in lateral rigidity occurs at 78.84 m. The worksheet gives 141.780 GN m² and the report gives 141.776 GN m², a difference of 4,000,000 N m². The check substitutes the distribution only in the single-mode projection. The lumped model used in the path comparisons retains the constants in the mechanical reference table. In the [paired results](observations/tower/tower_effect.csv) all 64 settings retained their ranks at each of four inertance ratios and three speeds. Each governing sector stayed unchanged.

## The 10 MW structure

C. Bak, F. Zahle, R. Bitsche, T. Kim, A. Yde, L. C. Henriksen, A. Natarajan and M. H. Hansen. Description of the DTU 10 MW Reference Wind Turbine. DTU Wind Energy Report-I-0092, July 2013. [Reference turbine and report listing](https://www.hawc2.dk/Models/DTU-10-MW).

M. Borg, M. Mirzaei and H. Bredmose. Wind turbine models for the design. DTU Wind Energy E-101, LIFES50+ Deliverable D1.2, 2015. [Public project output](https://cordis.europa.eu/project/id/640741/results) and [document entry](https://ec.europa.eu/research/participants/documents/downloadPublic?appId=PPGMS&documentIds=080166e5a42d82db). Section 5 identifies the ReferenceModal package and its two source reports.

The distributed inputs come from the DTU 10 MW FAST ReferenceModal files. A fractional blade coordinate is multiplied by 86.4 m and added to 2.8 m. The last radius is 89.2 m. The tower coordinate uses the difference between the top and base elevations in the source model. Masses, damping parameters and modal coefficients appear in `assembly10.csv` and `shapes.csv`. Only the numerical component data are used. No controller, aerodynamic cases, external time series or FAST binaries are run.

## Additional records

The comparison settings in `candidates.csv` and the archived time channels in `archived_channels.csv` have different origins and uses. See [Data_dictionary.md](Data_dictionary.md) for the indices, scales and exclusions. The time channels check the effect of the response summary. The main calculation uses unit harmonic inputs and the cable path constructed for each paired problem.


## Loading and device settings

The blade and tower inputs are unchanged between paired and tip-only forcing. The projected forces, independent coefficient errors, allowable amplitude fractions, calibration intervals and example force and travel limits are defined calculation conditions. The corresponding responses are simulated. See [Operating.md](Operating.md) for the sources, command values and normalizations. No probability distribution is assigned to commands or tolerances.
