# Verification scope

The distribution has three separate kinds of evidence:

1. Analytical triangle/sphere tests for the optional, nonlifting potential-flow implementation. These do not validate viscosity, turbulence, aircraft geometry or RANS.
2. A real OpenFOAM pressure-driven laminar Poiseuille-channel calculation against its closed-form velocity profile. The full numerical report records refinement, velocity error, absolute transverse speed, continuity and raw normalized solver residuals. Its analytically zero transverse component is evaluated with an absolute criterion rather than an undefined/ill-conditioned relative-zero normalization. This validates viscous-solver execution and a specific laminar solution, not the aircraft SST model.
3. Actual finite-volume RANS execution for the three reconstructed aircraft. The configured mesh check and SIMPLE algebraic criteria passed for the three bundled coarse runs. This is execution/integration evidence, not experimental aerodynamic validation.

The coarse runs retained no prism layers. The extended `checkMesh -allGeometry -allTopology` report also flags concave polyhedral cells. The normal topology/quality gate used `-allTopology -meshQuality` with explicitly archived thresholds, not a hidden acceptance of negative cell volumes. Both reports are retained. No grid/domain independence study or aircraft comparison to wind-tunnel/flight measurements has been completed. Near-wall fidelity is inadequate for trustworthy force estimates in those coarse previews.

Fields are read from the actual solved OpenFOAM time directory. Wall pressure is mapped by nearest wall-face centre; distance errors are reported. Streamlines use VTK RK45 in interpolated finite-volume velocity; the displayed volume-grid slice is generated from actual cells. There is no synthetic vortex field, velocity rescaling of another Reynolds-number solution, fallback to potential flow after a failed CFD job, or invented y+/force value.

The test browser disabled WebGL; browser checks used the Canvas CPU renderer. Physics is identical for both display paths. Native WebGL rendering and the Docker image build could not be exercised in this environment. The backend, mesh tools, solver and VTK exporter were executed natively with the exact Debian OpenFOAM version pinned by the Dockerfile.

A separate TB3 standard-grid experiment used 543,088 cells and retained 3.21 layers on average (6 requested). It did not meet SIMPLE residual criteria within 700 iterations. Extended checks reported concave cells, small determinants and low interpolation weights. Its actual field is available for inspection with the unconverged flag preserved; it is not grid convergence evidence. VTK also warned that some polyhedra could not be contoured, so the display cut can omit those cells.
