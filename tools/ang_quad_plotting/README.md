# Plotting Angular Quadrature Discretization

## SLDFE Plotter

When printing a sLDFE quadrature, three files will be generated:
- `<basename>`_verts.csv
- `<basename>`_cells.csv
- `<basename>`_points.csv

Pass the common path and basename to [plot_sldfe_quadrature.py](plot_sldfe_quadrature.py).
The 2D XY rule covers the upper hemisphere and the 3D XYZ rule covers the full sphere.
Each plotted cell contains four quadrature points.

An example of an SLDFE uniform discretization
![sldfe_uniform](sldfe_uniform_plot.png)

An example of an SLDFE with local refinement
![sldfe_refined](sldfe_local_refinement_plot.png)

[Return to tools](../README.md)
