# TODO

## Step 0: Project setup ✅ done

- [x] Julia package with the workspace sub-projects `test`, `examples` and `cfd`;
  `bin/install`, `bin/run_julia`, `bin/update_default_manifests`, `bin/make_pdf`.
- [x] Airfoil tools in `src/`: NACA 4-digit generator, `.dat` reader and writer, `.svg`
  drawing, checks (signed area, self-intersections).

## Step 1: Validation on the NACA0012 ✅ done (drag open)

Solver: [XCALibre.jl](https://github.com/mberto79/XCALibre.jl) (Julia, finite volume,
steady SIMPLE, k-ω SST, CPU multithreaded), in the workspace sub-project `cfd/` (own
`Project.toml`, so that the package itself does not depend on XCALibre). Meshes with
Gmsh.jl, see `docs/meshing.md`.

Flow conditions: 15 m/s, chord 4.89 m, ν = 1.46e-5 m²/s → Re = 5.0e6 (the mesh has a
chord of 1 m; the inflow is scaled to the Reynolds number). Fully turbulent boundary
layer (raised inflow turbulence). Reference: Ladson, NASA TM-4074, tripped, Re = 6e6.

1. [x] Meshing with Gmsh.jl: rectangular far field (20 chords upstream, up and down,
   30 downstream), quad boundary layer on the foil, triangles elsewhere; export as
   ASCII UNV with the patches `inlet`, `outlet`, `top`, `bottom`, `foil`.
2. [x] Cl, Cd, Cm from the face-extrapolated pressure and `viscous_force` on the `foil`
   patch (per unit span), Cm about the quarter chord.
3. [x] NACA0012 at α = 0 … 20° against Ladson; summary in `docs/validation.md`.
4. [ ] Open: the pressure drag is 2× (α = 0°) to 3× (α = 10°) too high, and the finer
   mesh does not converge.

### Run log

Re = 3.94e6 (wall functions) and 5.0e6 (resolved wall), face-extrapolated pressure
(XCALibre's `pressure_force` uses cell-centre pressures, which overestimates the drag
by up to 0.008 at α = 10°).

| case | cells | Cl | Cd | Cd friction | Cd pressure | Cm |
| --- | --- | --- | --- | --- | --- | --- |
| α = 0°, wall functions, 1 mm, Tu 0.5 % | 24708 | 0.001 | 0.0045 | 0.0037 | 0.0007 | 0.000 |
| α = 0°, wall functions, 1 mm, Tu 2 % | 24708 | 0.001 | 0.0046 | 0.0038 | 0.0007 | 0.000 |
| α = 0°, resolved wall (y+ ≈ 1), Tu 2 % | 51338 | 0.001 | 0.0093 | 0.0065 | 0.0028 | 0.000 |
| α = 10°, wall functions, 1 mm, Tu 0.5 % | 24708 | 1.034 | 0.0144 | 0.0039 | 0.0105 | 0.007 |
| α = 10°, wall functions, 1 mm, Tu 2 % | 24708 | 1.028 | 0.0155 | 0.0042 | 0.0113 | 0.009 |
| α = 10°, resolved wall (y+ ≈ 1), Tu 2 % | 51338 | 1.029 | 0.0219 | 0.0056 | 0.0163 | 0.007 |
| experiment (Ladson, tripped) | | 0 / ≈ 1.05–1.07 | ≈ 0.008 / ≈ 0.012 | | | ≈ 0 |

Findings:

- Wall functions give too little friction (y+ of the first cell 10–20, in the buffer
  layer, where XCALibre switches to laminar shear). The resolved wall (first cell 5 µm,
  k-ω SST, ν_t = 0 on the wall) gets the friction right (0.0065 vs 0.0067 for a
  turbulent flat plate) and is the choice for the polars.
- Lift is 2–4 % low, acceptable.
- Open: the pressure drag is 2× (α = 0°) to 3× (α = 10°) too high. Most likely cause:
  the boundary layer outside the 5 mm quad layer lies in 8 mm triangles.
- Near-wall refinement: `MeshSettings(h_near = 0.0025, d_near = 0.03)` with 8 mm
  surface cells (70k cells) did not converge (residuals stalled at 3e-4 … 1e-3, Cl 0.65,
  Cd 0.50, unphysical), probably because of the size jump from the 8 mm long
  boundary-layer quads to the 2.5 mm triangles. With matched sizes,
  `MeshSettings(first_layer = 5e-6, bl_ratio = 1.2, h_foil = 0.004, h_te = 0.001,
  h_near = 0.003, d_near = 0.03)` (106k cells), there was also no steady solution: the
  flow separates at the leading edge and wraps around the trailing edge, and Cl swings
  between 0.5 and 0.85 (pressure only) up to iteration 1800; Cd_p ≈ 0.5.
- The same mesh with lower relaxation: U/p/turb = 0.5/0.2/0.4 diverged within 100
  iterations (p relaxation must stay ≈ 1 − U relaxation for SIMPLE); 0.7/0.3/0.4 swings
  like 0.7/0.3/0.6 (Cl 1.55 → 1.91 → 0.46 at iterations 100/300/500).
- Conclusion: with this XCALibre setup only the coarser near-wall mesh (8 mm triangles)
  converges.
- Higher angles from uniform flow converge to a wrong solution (flow wraps around the
  trailing edge): α = 15° gave Cl = −0.64, α = 18° Cl = −0.87. Fix: one mesh at α = 0
  (`wake_ymax = 1.0`, 59618 cells), the angle set by rotating the inflow
  (`solve_airfoil(...; alpha, init)`), each angle started from the previous solution.
  Results in `docs/validation.md`: stall is captured, but early and low (Cl max ≈ 1.38
  at about 15°, experiment ≈ 1.6 at about 17°), typical for k-ω SST. At 20° the steady
  solver no longer converges. 9 min per angle (2000 iterations, 16 threads).
- After suspend/resume the laptop throttles to about 11 W / 1.2–1.4 GHz; only a reboot
  clears it. Disable automatic suspend for long runs.

## Step 2: Validation on an LEI kite profile ⬜ not started

A separated-flow case closer to a kite: a leading-edge-inflatable (LEI) kite airfoil of
TU Delft (tube plus single-skin canopy), for which wind-tunnel measurements are
available as reference data.

- [ ] Choose the profile and the reference data (Re, α range, Cl, Cd, Cm); store them in
  `data/` with their source.
- [ ] Profile as a Selig `.dat` file in `data/`; the canopy needs a finite thickness
  (e.g. 2 mm), see the meshing limits in `docs/meshing.md`.
- [ ] Mesh: check the corner at the junction of tube and canopy, and the quad boundary
  layer on both sides of the thin canopy.
- [ ] Polar with `examples/cfd_polars.jl <name>`; compare with the measurements in
  `docs/validation.md`.

## Output format of the polars

One CSV file per profile, in the long table format that VortexStepMethod reads with
`load_polar_data`:

```
alpha,cl,cd,cm
-5.0,<cl>,<cd>,<cm>
-2.5,<cl>,<cd>,<cm>
...
```

- Files: `output/<name>_polar.csv` (`output/` is not tracked by git; copy the final
  files to `data/` when they are accepted).
- Columns: `alpha` in degrees, `cl`, `cd`, `cm` (dimensionless, Cm about the quarter
  chord, positive nose up).
- One row per angle, sorted by α; the α steps may be uneven (e.g. finer near stall).
- Numbers written with full precision (`%.16g`), no header comments.
- Converged runs only; the residuals and run times of each angle are kept in a separate
  log, `output/<name>_polar_log.csv`.
