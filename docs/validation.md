# Validation of the 2D CFD setup (NACA0012)

The CFD setup in [`cfd/`](../cfd) is checked on the NACA0012, the first validation
case. Measured data for that airfoil at high Reynolds numbers are widely available. This
page summarizes the setup, the results and what they mean for computing polars. The run
log, including the setups that did not work, is in [`Plan.md`](../Plan.md), step 1.

## Reference data

Ladson, C. L.: *Effects of independent variation of Mach and Reynolds numbers on the
low-speed aerodynamic characteristics of the NACA 0012 airfoil section*, NASA TM-4074,
1988. The comparison uses the tripped (fully turbulent) cases at Re = 6e6 and M = 0.15,
with transition tripped by 80, 120 and 180 grit. The tabulated Cl and Cd are taken from
the NASA Turbulence Modeling Resource
([NACA0012 validation case](https://tmbwg.github.io/turbmodels/naca0012_val.html)) and
stored in [`data/NACA0012_Ladson.dat`](../data/NACA0012_Ladson.dat). The data contain
no pitching moment. The measured angles are not exactly those of the CFD runs, so the
experimental values in the table are linearly interpolated between neighbouring measured
angles; the range covers the three grit sizes.

## Setup

| Item | Value |
| --- | --- |
| Solver | [XCALibre.jl](https://github.com/mberto79/XCALibre.jl) 0.7, steady SIMPLE, incompressible |
| Turbulence model | k-ω SST, fully turbulent |
| Reynolds number | 5.0e6 (15 m/s, chord 4.89 m, ν = 1.46e-5 m²/s; the mesh has a chord of 1 m) |
| Inflow turbulence | Tu = 2 %, eddy-viscosity ratio 100 |
| Wall treatment | resolved wall: first cell 5 µm (y+ ≈ 1), ν_t = 0 on the wall |
| Mesh | Gmsh, quad boundary layer of 5 mm (ratio 1.2), triangles of 8 mm near the foil, domain 20 chords upstream, above and below and 30 chords downstream; see [meshing.md](meshing.md) |
| Angle of attack | one mesh at α = 0, the inflow rotated; each angle starts from the converged solution of the previous angle |
| Iterations | 2000 per angle, about 9 min on 16 threads (AMD Ryzen 7 7840U) |
| Forces | pressure extrapolated from the cell centres to the faces, plus the viscous force; Cm about the quarter chord, positive nose up |

## Results

| α | Cl CFD | Cl exp. | Cd CFD | Cd friction | Cd pressure | Cd exp. | Cm CFD | final residual (p) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0° | 0.001 | −0.01–0.00 | 0.0093 | 0.0065 | 0.0028 | 0.0080–0.0081 | 0.000 | converged |
| 10° | 1.038 | 1.06–1.07 | 0.0226 | 0.0057 | 0.0169 | 0.0117–0.0119 | 0.006 | 2e-7 |
| 12.5° | 1.254 | 1.29–1.30 | 0.0314 | 0.0051 | 0.0262 | 0.013–0.014 | 0.010 | 4e-8 |
| 15° | 1.377 | 1.49–1.51 | 0.0450 | 0.0046 | 0.0404 | 0.017–0.018 | 0.019 | 3e-8 |
| 17.5° | 1.256 | 1.61–1.63 ¹ | 0.0828 | 0.0037 | 0.0791 | 0.025–0.026 ¹ | 0.008 | 7e-7 |
| 20° | 0.920 | stalled ² | 0.190 | 0.0028 | 0.187 | stalled ² | −0.052 | 2e-4 (not converged) |

¹ Cl max, measured at 17.1–17.2°; the experiment stalls between 17.2° and 18°.
² The highest measured angle is 19.1–19.3°: Cl = 1.07–1.19, Cd = 0.27–0.43.

**Drag components.** The CFD drag is the sum of two parts:

- **Cd pressure** is the pressure (form) drag: the drag component of the surface
  pressure integrated over the foil.
- **Cd friction** is the skin-friction drag: the drag component of the viscous wall
  shear stress (`viscous_force` in XCALibre).

The experiment measures only the total drag (from the momentum loss in the wake), so
the measured Cd must be compared with the total CFD drag, **Cd CFD**. The experiment
cannot be split into friction and pressure drag. A rough split uses the friction drag
of a turbulent flat plate (both sides), about 0.0067 at this Reynolds number, close to
the CFD friction drag. With that, the measured pressure drag is about 0.0081 − 0.0067 ≈
0.0014 at α = 0° and about 0.012 − 0.006 ≈ 0.006 at α = 10°.

The CFD Reynolds number (5.0e6) is slightly lower than in the experiment (6e6). This
raises the friction drag by only about 3 %.

The 0° case was run on a mesh rotated for each angle (51,338 cells), not in the chain.
The converged solutions of the chain are kept in `output/naca0012_chain/`, which git
ignores. The CFD results of the table are stored in
[`data/NACA0012_cfd.csv`](../data/NACA0012_cfd.csv).

The figure compares Cl, Cd and Cm over the angle of attack. It is made with
[`examples/plot_validation.jl`](../examples/plot_validation.jl) (`bin/run_julia
examples/plot_validation.jl save`). There are no CFD results between 0° and 10°, so the
CFD lines are straight there. As the experiment gives no Cm, the Cm panel shows the
expected value of a symmetric airfoil, zero, instead.

![NACA0012 polars, CFD and experiment](images/naca0012_polars.png)

## Flow fields

The figures show three converged solutions of the chain: attached flow, the start of
separation near Cl max, and stall. Each figure has two panels. The upper panel shows the
velocity magnitude |U|/U∞ with streamlines, and the lower panel shows the pressure
coefficient Cp. The coordinates are rotated so that the flow comes from the left. The
figures are made with
[`examples/plot_flow.jl`](../examples/plot_flow.jl) (`bin/run_julia
examples/plot_flow.jl <α>`).

**α = 10°, attached flow (Cl = 1.04).** The flow follows both surfaces up to the trailing
edge. The suction peak at the leading edge reaches Cp ≈ −3 and below. The stagnation
point lies just below the nose, and the wake is thin.

![NACA0012 at α = 10°](images/naca0012_flow_a10.png)

**α = 15°, near Cl max (Cl = 1.38).** The suction peak is stronger and the flow over the
leading edge reaches about 1.8 U∞. On the rear part of the upper surface the boundary
layer becomes thick and slow: trailing-edge separation starts, which limits the lift.

![NACA0012 at α = 15°](images/naca0012_flow_a15.png)

**α = 20°, stalled (Cl = 0.92).** The flow separates from the upper surface close to the
leading edge. Behind the foil a large separated region with two counter-rotating
vortices forms, and the suction peak has collapsed. Such a flow is unsteady in reality,
which is why the steady solver no longer converges here (residuals 2e-4).

![NACA0012 at α = 20°](images/naca0012_flow_a20.png)

The streamlines are computed from the velocity of the nearest cell on a regular grid, so
they are only approximate close to the wall.

## Assessment

- **Lift, attached flow (α ≤ 12.5°): good.** Cl is 2–4 % below the experiment, and the
  lift slope is about right.
- **Stall: captured, but too early and too low.** Cl max ≈ 1.38 at about 15°, against
  1.61–1.63 at about 17° in the experiment. k-ω SST is known to predict too much
  separation near Cl max.
- **Post-stall (α ≥ 20°): only indicative.** The steady solver no longer converges.
  The real flow is probably unsteady.
- **Drag: too high.** The total drag is 15 % too high at α = 0° (0.0093 against 0.0081)
  and about 1.9× too high at α = 10° (0.0226 against 0.0118). The friction drag is right:
  0.0065 at α = 0°, against 0.0067 for a turbulent flat plate. So the error is in the
  pressure drag, which is about 2× (α = 0°) to 3× (α = 10°) too high (see the rough split
  above), probably because the boundary layer outside the 5 mm quad layer lies in coarse
  triangles.
- **Pitching moment: close to zero** below stall, as expected for a symmetric airfoil.

## What did not work

- **Wall functions** (first cell 1 mm, y+ ≈ 10–20) give too little friction drag
  (0.0037 instead of about 0.0065 at α = 0°). The resolved wall is used instead.
- **XCALibre's `pressure_force`** uses the cell-centre pressure. This overestimates the
  drag by up to 0.008 at α = 10°. The forces are computed with face-extrapolated
  pressure instead (`pressure_force_faces` in
  [`cfd/postprocess.jl`](../cfd/postprocess.jl)).
- **A finer near-wall mesh** (3 mm triangles up to 3 cm, 4 mm cells along the foil,
  106k cells) did not converge at α = 10°. The flow separated at the leading edge, and
  Cl kept changing between 0.5 and 0.85. Lower under-relaxation did not help: with
  U/p = 0.5/0.2 the run diverged, and with k-ω relaxation 0.4 the solution still kept
  changing.
- **Starting high angles from uniform flow** converges to a wrong solution, with the
  flow wrapping around the trailing edge and negative lift (Cl = −0.64 at 15°, −0.87 at
  18°). Each angle must start from the solution of a lower angle.

## Consequences for computing polars

- Compute each profile as one chain: start at a moderate angle from uniform flow, then
  step upwards and downwards in α, each angle starting from the previous solution
  ([`examples/cfd_polars.jl`](../examples/cfd_polars.jl) does this).
- Expect reliable lift up to stall, a Cl max that is about 10–15 % low, and stall about
  2° early.
- Treat the drag as an upper bound. Most of the error is in the pressure drag.
- Mark angles whose residuals do not drop below about 1e-5 as not converged.
- Next: a separated-flow case closer to a kite profile, a TU Delft LEI kite airfoil, for
  which wind-tunnel measurements are available as reference data (see
  [`Plan.md`](../Plan.md), step 2).
