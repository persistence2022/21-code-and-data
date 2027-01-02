# Tip gain for a common carrier

From Data and Code run the following command with the numerical dependencies.

```text
python -B sector_check/sector_norm.py ../output/sectors
```

The program resolves its inputs from the script location. To use regenerated tuning tables pass their directory with the --source option after completing both loaded_tuning calculations. The source directory must include responses.csv. The three files supplying operating points are commands.csv, loaded_boxes.csv and responses.csv. The structural model is rebuilt independently of those three tables.

## Output

transfer.csv contains 36 parameter and frequency combinations. Each leading corner and interior comparison belongs to the channel in the support field. The operator field is the largest singular value of the 51 by 3 matrix assembled from the relative tip responses to three single blade inputs. The matrix includes 17 retained orders on each of the three blades. The C, L and U fields are norms of responses from separate physical calculations with the cyclic loads. Gains use μm/N. Rotor speed and carrier use rad/s. Delivered stiffness, damping and inertance use kN/m, kN s/m and kg. The nominal inertance is common to the three blades, as are the installed path and the three delivered coefficient errors.

mixtures.csv contains five unit inputs per operating point. The three single blade tests reuse the physical matrix columns. Two additional forcings have phases (0, 1.23, −0.49) rad at equal amplitudes and (0.23, −1.17, 0.98) rad at amplitudes proportional to (0.33, 0.72, 1). The C, L and U entries in this file are fractions of the squared input norm. The quadrature field combines the squared cyclic gains with those fractions before taking the square root.

The shift error compares each harmonic with its cyclic phase pattern. The Gram error divides the Frobenius norm of the departure from the diagonal matrix of squared gains by the norm of the full Gram matrix. The single_blade_gram field uses only the relative tip response of blade one. The latter diagnostic illustrates why summing over all blades matters. The operator comparison and the squared gain identity apply to the complex tip coefficient norm across all three blades and all retained orders. The force and travel envelopes of one device require the separate load allocation calculation.
