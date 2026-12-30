# Figures for the stationary tests

The [article workflow](../../../README.md) creates an isolated copy before running this calculation. Use a writable copy of this entire section directory for the commands below. The reference directory and its file inventory must remain intact.

## Regenerating the artwork

Keep this folder alongside Figures. Run the following command from this folder with Python, NumPy, pandas, Matplotlib and Times New Roman available. The Windows graphics interface supplies the EMF renderer.

```console
python -B Rebuild.py
```

The script reads the distributed CSV files and creates a separate Rendered folder. Each plot has a PDF, an editable SVG, a panel manifest and a data folder. Windows also produces an EMF unless P21_EMF is set to 0. Figure_5.py and Figure_6.py can be run individually. The programs use the stored observations and numerical bounds directly. No model fitting or sampling is performed.

Each input folder holds the corresponding numerical tables. The inputs are in SI units unless the column heading gives a different unit. Empty cells refer to quantities outside the stated model. Use unrounded values for calculations. Keep the SVG link when inserting the plots in Word. Each SVG contains editable text and vector paths. The standalone PDF provides the print reference. The EMF is supplied for Windows applications that support this format. Word may rasterize an EMF during PDF export. The SVGs retain their vector content in the supplied chapter.

## Figure 5

The three guide layouts are apex, stations and turn. The protocols are reported, common and separate. Reported uses bounded errors in the compliances. Common uses two displacement indications with a shared force indication. Separate uses independent force indications. The bound also applies to the modal coupling.

In each contact file the prefixes guided and alt identify the guided and straight paths. The suffixes beta, aa and ta denote modal coupling, self compliance and cross compliance. The two compliances are in m/N. Divide the natural log of each straight to guided compliance ratio by log_radius to obtain the coordinates in panel (a). The field critical_pct gives the smallest compatible relative error in percent. Geometric coordinates with suffix m are in metres.

In every optimum table owner 0 identifies the guided path and owner 1 the straight path. Owner 2 gives the shared design. Its lower and upper values bound the minimax ratio. Subtract one and multiply by 100 to recover the percentage loss. The primary mesh contains 384 elements and the refined mesh contains 576. Tight design bounds are used where available. Panel (d) also retains the initial bounds.

## Figure 6

The suffixes 15, 30, 45 and 60 represent straight projected tip offsets of 0.15, 0.30, 0.45 and 0.60 m. In each static table the two profiles are the guided and straight configurations in that order. Caa and Cta are in m/N. Multiply them by one billion to obtain nm/N. In displacement.csv the field change_nmN is the guided value less the straight value in nm/N at x_m metres from the root.

Only method 0 in the transfer tables contributes to panel (c). The owner supplies the coefficients and the receiver determines the reference optimum. Owner 0 with receiver 1 gives the transfer to the straight path. Owner 1 with receiver 0 gives the transfer to the guided path. The joint bounds follow the same convention as in Figure 5. In panel (d), integral denotes span-based coefficients with directly matched compliances. Length uses the actual length at fixed area. Area restores axial stiffness by adjusting the section. For the 0.60 m pair the fixed-area interval uses the tighter bounds.

The field k_kNm gives the spring stiffness in kN/m and d_kNsm gives the damping coefficient in kN s/m. Losses in the plots use a separate optimum for each receiving path. Their bars show numerical intervals. The marker positions are interval midpoints. The threshold is 0.1%.
