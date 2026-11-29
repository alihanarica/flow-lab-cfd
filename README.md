# Flow Lab CFD

[![Verify](https://github.com/alihanarica/flow-lab-cfd/actions/workflows/verify.yml/badge.svg)](https://github.com/alihanarica/flow-lab-cfd/actions/workflows/verify.yml)

**In plain words:** load a 3D model, for example an aircraft, and see how air flows around it: speed, pressure and streamlines. CFD (computational fluid dynamics) means the computer solves the equations of airflow instead of a wind tunnel; here that work is done by OpenFOAM, the open-source solver used in industry and research, and the browser shows the result in 3D.

Browser-based 3D inspection of STL geometry and airflow, with a real OpenFOAM finite-volume viscous CFD backend. The web page is the interface; OpenFOAM runs on your computer or server. A static preview can display the included, actually computed example fields.

![Flow Lab CFD: TB3 geometry, computed airflow streamlines, STL controls and solver diagnostics](docs/screenshots/tb3-airflow.jpg)

*TB3: recorded OpenFOAM RANS velocity field at 50 m/s and 4° angle of attack; 104,215 volume cells. Colours indicate speed relative to the freestream. This is an actual application screenshot.*

**The aircraft are unofficial, photo-informed reconstructions, not manufacturer CAD. The included coarse runs are solver demonstrations, not validated aircraft performance predictions.**

<details>
<summary>More screenshots: pressure, volume mesh and Kızılelma</summary>

![Akıncı: computed wall-pressure coefficient and a cut through the finite-volume mesh](docs/screenshots/akinci-pressure-mesh.jpg)

*Akıncı: solved wall-pressure coefficient Cp and a cross-section through the actual volume mesh; 104,288 cells.*

![Kızılelma: reconstructed airframe and computed airflow streamlines](docs/screenshots/kizilelma-airflow.jpg)

*Kızılelma: recorded RANS streamlines around the reconstructed airframe; 120,079 cells.*

All three screenshots show the bundled coarse demonstrations. Their prism layers did not survive meshing; near-wall resolution and aircraft performance remain unvalidated. See the measured-status and verification sections below.

</details>


## Run the full application

Install Docker, then:

```sh
git clone https://github.com/alihanarica/flow-lab-cfd.git
cd flow-lab-cfd
docker compose up --build
```

Open **http://localhost:8080**. Upload a closed STL or choose an example, set physical units and flow conditions, then calculate. The same page serves the local API and the 3D view. OpenFOAM jobs are queued, can be cancelled, and expose the actual case and logs for download. No API key or paid service is needed.

The compose file binds to loopback and caps the service at 2 CPUs / 3 GB. Coarse runs here used about 100,000–120,000 cells. Standard/fine meshes can take substantially longer and need more memory; raise limits for those runs. GPU acceleration is optional for display and is not required by the CFD solver. Docker builds for the host architecture; the Debian package is available for amd64 and arm64. The amd64 Docker image build and real viscous channel test also passed in [GitHub Actions](https://github.com/alihanarica/flow-lab-cfd/actions/runs/46223450205). ARM64 has not been executed here.

For a static view of the included results, without a CFD service:

```sh
python3 -m http.server 8080 --directory dist --bind 127.0.0.1
```

Static examples are **50 m/s, α = 4°, β = 0°, ISA sea level, preview mesh**; TB3 also has a recorded standard-grid experiment. Changing those conditions requires a new OpenFOAM job in the full application. The UI labels recorded results; it never silently rescales them or substitutes potential flow for a failed CFD run.

## What changed in v2

The previous one-piece radial loft distorted the aircraft. It has been replaced with separate fuselage lofts, generic symmetric airfoil wings, tails, nacelles, spinners and booms, joined into a watertight solid with Manifold Boolean operations.

| Example | Reconstructed distinguishing geometry | Published nominal length / span |
|---|---|---|
| TB3 | Twin tail booms, inverted-V tail, aft spinner, long tapered wings | 8.35 m / 14 m |
| Akıncı | Two nacelles/spinners, broad fuselage, raised outer wings, conventional tail | 12.2 m / 20 m |
| Kızılelma | Canards, swept main wings, blended/chined fuselage, two canted vertical tails | 14.5 m / 10 m |

These are original approximations derived from public photographs and dimensions. Actual section coordinates, twist, sweep details, internal ducts, manufacturing geometry and validation data are unavailable. Propeller blades, rotating propulsion, engine mass flow and landing gear are omitted. The resulting geometry is not certified as aerodynamically equivalent to a real aircraft. See [geometry notes](docs/geometry.md).

## Viscous physics and meshing

The backend uses Debian's **OpenFOAM v1912 (1912.200626-3+b1)**:

1. Validate the closed triangle surface, including `surfaceCheck -checkSelfIntersection`.
2. Generate a far-field hexahedral grid with `blockMesh`.
3. Extract surface features, then run `snappyHexMesh` with local refinement, snapping and requested prism layers.
4. Require `checkMesh -allTopology -meshQuality` to pass configured criteria. Also retain the extended geometry check and its warnings separately.
5. Solve steady incompressible RANS with `simpleFoam`, k–ω SST, and no-slip walls with wall functions.
6. Read actual volume and wall fields through VTK. Trace streamlines with RK45 in interpolated finite-volume velocity. Show an actual cut through the volume mesh.

Mach must be below 0.30. ISA density and Sutherland viscosity are used. Speed, altitude and geometry units enter the viscous calculation; Reynolds effects are not cosmetic.

Pressure colouring comes from solved wall kinematic pressure, `Cp = 2(p/ρ)/U∞²`, transferred to display triangles by nearest wall-face centre. Transfer distance is reported. Surface velocity is zero under no-slip; it is not taken from an inviscid Bernoulli formula. Streamline colours show the computed speed relative to the selected freestream.

The older analytical source-panel method remains an explicitly selectable, browser-local **inviscid comparison mode**. It has no circulation/Kutta condition and cannot calculate wing lift. Its sphere and kernel tests do not validate the RANS implementation.

## Measured example status

All three included preview fields were actually generated with the backend and packaged solver:

| Example | Volume cells | SIMPLE iterations | Maximum last velocity-component initial residual | SIMPLE convergence |
|---|---:|---:|---:|---|
| TB3 | 104,215 | 263 | 9.82 × 10⁻⁶ | Passed |
| Akıncı | 104,288 | 407 | 9.78 × 10⁻⁶ | Passed |
| Kızılelma | 120,079 | 274 | 9.99 × 10⁻⁶ | Passed |
| TB3 standard experiment | 543,088 | 700 | 3.01 × 10⁻⁴ | **Not converged** |

The separate TB3 standard experiment retained an average **3.21 prism layers** (6 requested), but did not converge in 700 iterations. Extended geometry checks also flagged small-determinant and low-interpolation-weight cells. It is included as an explicitly unconverged experiment, not a successful grid-independence result.

**Important limitations of those previews:** no requested prism layers survived meshing; near-wall gradients are under-resolved. Extended geometry checks flag concave polyhedral cells even though the configured topology/quality checks pass. These facts are present in each result's diagnostics and shown by the UI. A converged algebraic solution is not a mesh-independent or experimentally validated solution. Do not infer lift, drag, stall margin or actual aircraft performance from these previews.

The distribution does not claim LES/DNS, transient stall, compressibility/shocks, active propellers/jets or aeroelasticity. No CL/CD is presented. It needs valid, higher-fidelity geometry, adequate wall resolution/y+, volume-grid and domain studies, and reference measurements before quantitative engineering use.

Debian v1912's function-object dictionary hashing fails with its current C++ runtime (`IOstream sha1`). The tested backend therefore runs `simpleFoam -noFunctionObjects`; the fluid solution itself runs normally. Actual fields are read directly with VTK. Forces and y+ are left unavailable rather than fabricated. The input dictionaries retain standard force/y+ function definitions for use with a compatible maintained OpenFOAM build, but enabling them has not been verified here.

## Verification

```sh
npm test
python -m pip install -r requirements-dev.txt
python -m unittest tests.test_backend -v
python -m tests.poiseuille --output docs/poiseuille-validation.json
```

The last test requires OpenFOAM binaries on PATH and `WM_PROJECT_DIR=/usr/share/openfoam` for the Debian installation. If using a locally extracted Debian package during development, set `FLOWLAB_FOAM_ROOT` to the extraction directory containing `usr/`.

The real viscous solver was compared with the analytic pressure-driven planar Poiseuille channel. Refining 16 to 32 cells across the height reduced the relative centre-section velocity L2 error from **0.535% to 0.133%**. Absolute cross-stream speed and mass continuity are also checked. Raw SIMPLE residual-control status is preserved: its normalized residual for the analytically zero transverse component remains unsuitable near roundoff. The benchmark therefore uses an explicitly documented absolute transverse-speed criterion; it does not label the raw solver flag as passed. See [the full report](docs/poiseuille-validation.json).

Other checks cover physical units and oblique inflow, open-geometry/Mach rejection, API contracts, the analytical triangle kernel, sphere velocity, coordinate invariance, and all generated surface meshes. [Verification details](docs/verification.md) describe what these tests do and do not establish.

## Repository structure

- `dist/`: static browser interface, bundled Three.js / Meshoptimizer, corrected geometries and computed example fields.
- `backend/case.py`: validated, unitful OpenFOAM case construction.
- `backend/runner.py`: real solver processes, mesh gate, cancellation and diagnostics.
- `backend/export.py`: actual finite-volume field and mesh transfer to the browser.
- `backend/server.py`: local API, bounded queue and static server.
- `assets/geometry/`: reconstructed closed STL surfaces in metres.
- `scripts/generate_geometry.py`: reproducible construction of those original solids. `python scripts/generate_geometry.py` regenerates them.
- `docs/cases/`: original input dictionaries and sanitized logs used for bundled computations; these take precedence over later default-setting changes when reproducing a stored example.
- `tests/`: numerical, backend and real viscous-solver checks.

Job directories are excluded from Git. Uploaded files are sent only to the local service used by the full application. The static preview sends no geometry uploads to a remote solver.

## License and sources

Project code and original reconstruction meshes: [MIT](LICENSE). Bundled Three.js and Meshoptimizer retain their included licenses. OpenFOAM is a separately installed GPL-licensed tool, not relicensed as MIT; its distribution and source are provided by [Debian](https://packages.debian.org/trixie/openfoam) and [OpenCFD](https://www.openfoam.com/). VTK and other dependencies retain their own licenses.

The project is not affiliated with or endorsed by Baykar. No manufacturer photographs, logos, CAD or third-party marketplace models are redistributed. Public references checked 29 November 2026:

- [TB3](https://baykartech.com/en/uav/bayraktar-tb3/)
- [Akıncı](https://baykartech.com/en/uav/bayraktar-akinci/)
- [Kızılelma](https://baykartech.com/en/uav/bayraktar-kizilelma/)
- [OpenFOAM documentation](https://www.openfoam.com/documentation/)
- [NASA TP-2995](https://ntrs.nasa.gov/citations/19910009745), background for the optional potential-flow mode.

The CFD example JSON files are gzip-compressed in `dist/cfd/`; the browser decompresses them without modifying the data. The JSON export contains the full uncompressed report.
