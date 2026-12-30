# Graphical abstract

Run the command below in Data and Code on Windows with desktop Microsoft PowerPoint. Keep Figures, Data and Code, Tables and References together. Use an empty working directory outside the four supplied directories.

    python -B run_all.py --task graphical-abstract --work ../../../work-abstract

Use the Office interpreter specified in requirements-office.txt. When the interpreters differ, set OFFICE_PYTHON or pass --office-python. The Graphical Abstract subdirectory in the working directory contains graphical_abstract_final.pptx and the corresponding graphical_abstract_final.pdf.

The script reads the supplied loading cases, blade profile and tuned responses. It reuses the PowerPoint master of the numbered methodological figure, clears the slide and draws the rotor, cable paths and decision graphics. The terminal.xml fragment supplies the same three parallel elements at the graphical abstract scale. The two chart workbooks contain the deflection, cable and decision data. The slide text, phase-independent geometry, connectors, charts and mathematical annotations remain editable.
