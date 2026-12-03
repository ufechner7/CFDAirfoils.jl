# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

# Steady 2D RANS (k-ω SST with wall functions) of an airfoil mesh from mesh.jl with
# XCALibre.jl. The chord is 1 m. The angle of attack is set either by rotating the foil in
# the mesh (`airfoil_mesh(...; alpha)`, inflow along +x) or by rotating the inflow
# (`solve_airfoil(...; alpha)`, foil mesh at α = 0), which allows one mesh for all angles
# and starting each angle from the solution of the previous one.

using XCALibre

include("postprocess.jl")

"""
    FlowSettings

- `v_app`: apparent wind speed in m/s (default 15)
- `chord`: real chord in m (default 4.89); together with `v_app` and `nu` it sets the
  Reynolds number (default 5.0e6, the NACA0012 validation, `docs/validation.md`). The mesh has a chord of 1 m, so the inflow of the simulation is
  `Re * nu`.
- `nu`: kinematic viscosity in m²/s (air at sea level, as in VortexStepMethod)
- `Tu`: turbulence intensity at the inlet
- `nut_ratio`: ratio of eddy to molecular viscosity at the inlet
- `iterations`: maximum number of SIMPLE iterations
- `convergence`: residual of U, p, k and ω below which the run stops before `iterations`
  (XCALibre needs all of them below the limit; the residual vectors are then zero after
  the last iteration)
- `threads`: use multithreading on the CPU
- `turb_divergence`: divergence scheme of k and ω (`Upwind` or `LUST`)
- `wall_functions`: `true` for wall functions (`NutWallFunction`, first cell at y+ ≈ 30 … 100),
  `false` for a resolved wall (ν_t = 0 on the wall, first cell at y+ ≈ 1); k and ω use
  `KWallFunction` and `OmegaWallFunction` in both cases, which switch to their viscous
  sublayer form at low y+
- `write_every`: with an `output_dir`, write the fields every `write_every` iterations
  (0: only at the end); the files also show the progress of a running solve
- `relax_U`, `relax_p`, `relax_turb`: under-relaxation factors of U, p and of k and ω
"""
Base.@kwdef struct FlowSettings
    v_app::Float64 = 15.0
    chord::Float64 = 4.89
    nu::Float64 = 1.46e-5
    Tu::Float64 = 0.005
    nut_ratio::Float64 = 10.0
    iterations::Int = 2000
    convergence::Float64 = 1e-8
    threads::Bool = true
    turb_divergence::Any = Upwind
    wall_functions::Bool = true
    write_every::Int = 0
    relax_U::Float64 = 0.7
    relax_p::Float64 = 0.3
    relax_turb::Float64 = 0.6
end

reynolds(set::FlowSettings) = set.v_app * set.chord / set.nu
velocity(set::FlowSettings) = reynolds(set) * set.nu   # inflow of the 1 m chord mesh

"""
    solve_airfoil(unv; set=FlowSettings(), output_dir=nothing, alpha=0.0, init=nothing)
        -> (cl, cd, cm, cd_pressure, residuals, model, config)

Run the steady RANS simulation on the mesh `unv` and return the force coefficients.
`alpha` (degrees) rotates the inflow direction; lift and drag are perpendicular and
parallel to the inflow. `init` is the `model` of a previous result on the same mesh, or
the path of a VTK file written by a previous run on the same mesh; its fields are the
initial condition (continuation in α) instead of uniform flow.
The pressure is extrapolated from the cell centres to the faces of the foil (see
[`pressure_force_faces`](@ref)); `XCALibre.pressure_force` uses the cell-centre values,
which overestimates the drag of NACA0012 at α = 10° by about 0.008. `cm` is the pitching
moment of the pressure forces about the quarter chord (0.25, 0), positive nose up. If `output_dir` is given, the solution is written there as VTK.
"""
function solve_airfoil(unv; set = FlowSettings(), output_dir = nothing, alpha = 0.0,
                       init = nothing)
    mesh = UNV2D_mesh(unv, scale = 1)
    backend = CPU()
    set.threads && activate_multithread(backend)
    hardware = Hardware(backend = backend, workgroup = 1024)
    mesh_dev = mesh

    U = velocity(set)
    sα, cα = sincosd(alpha)
    u_in = [U * cα, U * sα, 0.0]
    k_in = 1.5 * (set.Tu * U)^2
    ω_in = k_in / (set.nut_ratio * set.nu)

    model = Physics(
        time = Steady(),
        fluid = Fluid{Incompressible}(nu = set.nu),
        turbulence = RANS{KOmegaSST}(walls = (:foil,)),
        energy = Energy{Isothermal}(),
        domain = mesh_dev)

    far = (:inlet, :top, :bottom)
    BCs = assign(
        region = mesh_dev,
        (
            U = [Dirichlet.(far, Ref(u_in))..., Zerogradient(:outlet), Wall(:foil, [0.0, 0.0, 0.0])],
            p = [Zerogradient.(far)..., Dirichlet(:outlet, 0.0), Wall(:foil)],
            k = [Dirichlet.(far, k_in)..., Zerogradient(:outlet), KWallFunction(:foil)],
            omega = [Dirichlet.(far, ω_in)..., Zerogradient(:outlet), OmegaWallFunction(:foil)],
            nut = [Extrapolated.(far)..., Extrapolated(:outlet),
                   set.wall_functions ? NutWallFunction(:foil) : Dirichlet(:foil, 0.0)],
        ))

    schemes = (
        U = Schemes(divergence = LUST, gradient = Gauss),
        p = Schemes(gradient = Gauss),
        y = Schemes(),
        k = Schemes(divergence = set.turb_divergence),
        omega = Schemes(divergence = set.turb_divergence))

    solvers = (
        U = SolverSetup(solver = Bicgstab(), preconditioner = Jacobi(), convergence = set.convergence,
            relax = set.relax_U, rtol = 1e-2),
        p = SolverSetup(solver = Cg(), preconditioner = Jacobi(), convergence = set.convergence,
            relax = set.relax_p, rtol = 1e-3, itmax = 4000),
        y = SolverSetup(solver = Cg(), preconditioner = Jacobi(), convergence = 1e-8,
            relax = 0.7, rtol = 1e-2, itmax = 5000),
        k = SolverSetup(solver = Bicgstab(), preconditioner = Jacobi(), convergence = set.convergence,
            relax = set.relax_turb, rtol = 1e-2),
        omega = SolverSetup(solver = Bicgstab(), preconditioner = Jacobi(), convergence = set.convergence,
            relax = set.relax_turb, rtol = 1e-2))

    write_interval = isnothing(output_dir) ? -1 :
                     (set.write_every > 0 ? set.write_every : set.iterations)
    runtime = Runtime(iterations = set.iterations, write_interval = write_interval, time_step = 1)
    config = Configuration(solvers = solvers, schemes = schemes, runtime = runtime,
        hardware = hardware, boundaries = BCs)

    if isnothing(init)
        initialise!(model.momentum.U, u_in)
        initialise!(model.momentum.p, 0.0)
        initialise!(model.turbulence.k, k_in)
        initialise!(model.turbulence.omega, ω_in)
        initialise!(model.turbulence.nut, k_in / ω_in)
    else
        f = init isa AbstractString ? read_vtk_fields(init) : model_fields(init)
        length(f.p) == length(model.momentum.p.values) ||
            error("init must come from the same mesh")
        for (dst, src) in ((model.momentum.U.x, f.Ux), (model.momentum.U.y, f.Uy),
                           (model.momentum.U.z, f.Uz), (model.momentum.p, f.p),
                           (model.turbulence.k, f.k), (model.turbulence.omega, f.omega),
                           (model.turbulence.nut, f.nut))
            copyto!(dst.values, src)
        end
    end

    residuals = if isnothing(output_dir)
        run!(model, config; progress = false)
    else
        Base.cd(() -> run!(model, config; progress = false), mkpath(output_dir))
    end

    Fp = pressure_force_faces(model) .* model.fluid.rho[1]
    Fv = viscous_force(:foil, model, config)
    q = 0.5 * model.fluid.rho[1] * U^2          # chord 1 m, unit span
    F = (Fp[1] + Fv[1], Fp[2] + Fv[2])
    lift(f) = -f[1] * sα + f[2] * cα          # perpendicular to the inflow
    drag(f) = f[1] * cα + f[2] * sα           # along the inflow
    cl = lift(F) / q
    cd = drag(F) / q
    cm = -pressure_moment(:foil, model, (0.25, 0.0)) / q
    return (cl = cl, cd = cd, cm = cm, cd_pressure = drag(Fp) / q, residuals = residuals,
            model = model, config = config)
end

"""
    pressure_moment(patch, model, centre) -> Float64

z-component of the moment of the pressure forces on `patch` about `centre` (positive
counter-clockwise), with the pressure extrapolated to the face centres like
[`pressure_force_faces`](@ref).
"""
function pressure_moment(patch::Symbol, model, centre)
    mesh = model.domain
    p = model.momentum.p.values
    rho = model.fluid.rho[1]
    ID = XCALibre.boundary_index(model.boundary_info, patch)
    m = 0.0
    for fID in mesh.boundaries[ID].IDs_range
        face = mesh.faces[fID]
        c = mesh.boundary_cellsID[fID]
        gx, gy = cell_gradient(mesh, p, c)
        d = face.centre - mesh.cells[c].centre
        f = rho * (p[c] + gx * d[1] + gy * d[2]) * face.area * face.normal
        m += (face.centre[1] - centre[1]) * f[2] - (face.centre[2] - centre[2]) * f[1]
    end
    return m
end
