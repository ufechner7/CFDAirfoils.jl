# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

# Polar (Cl, Cd, Cm over α) of an airfoil from 2D RANS CFD: α = −5° … 20° in steps of
# 2.5°. The airfoil is read from data/<name>.dat (Selig order, chord 1); the default is
# the NACA0012, the first validation case (docs/validation.md).
#
# The profile is meshed once at α = 0 and computed as a chain: the first angle (α = 0)
# starts from uniform flow, then α is stepped upwards to 20° and, from the α = 0
# solution, downwards to −5°. Each angle starts from the solution of its neighbour
# (continuation in α), because high angles started from uniform flow converge to a wrong
# solution (see docs/validation.md).
#
# Output (output/, which is not tracked by git):
#   <name>_polar.csv       alpha,cl,cd,cm (converged runs only)
#   <name>_polar_log.csv   alpha,cl,cd,cm,cd_pressure,residual_p,iterations,converged,seconds,cells
#   <name>_vtk/<name>_a<α>.vtk  flow field (U, p, k, ω, ν_t) of each angle at the last iteration
# The CSV files are rewritten after every angle, so a partial result is available while
# the chain is running. The polar file has the format that VortexStepMethod.jl reads.
#
# Each angle runs at most 2000 iterations and stops earlier when U, p, k and ω are below
# FLOW.convergence (1e-8, rarely reached); the iterations used are logged. A looser limit
# (1e-6) also loosens the linear solvers and changed Cl at α = 0° by 5 %.
#
# Usage (about 10 min per angle with 16 threads, 11 angles per profile):
#   bin/run_julia --project=cfd examples/cfd_polars.jl              # NACA0012
#   bin/run_julia --project=cfd examples/cfd_polars.jl NACA0012     # any data/<name>.dat
#
# The first run in a new cfd/ environment needs Pkg.instantiate().

using Pkg
if dirname(Pkg.project().path) != joinpath(@__DIR__, "..", "cfd") |> normpath
    Pkg.activate(joinpath(@__DIR__, "..", "cfd"))
end

using CFDAirfoils
using Printf

include(joinpath(@__DIR__, "..", "cfd", "mesh.jl"))
include(joinpath(@__DIR__, "..", "cfd", "solve.jl"))

const DATA = normpath(joinpath(@__DIR__, "..", "data"))
const OUTPUT = mkpath(normpath(joinpath(@__DIR__, "..", "output")))
const ANGLES_UP = 0.0:2.5:20.0          # chain 1: from uniform flow upwards
const ANGLES_DOWN = -2.5:-2.5:-5.0      # chain 2: downwards from the α = 0 solution
const RESIDUAL_LIMIT = 1e-5             # final p residual of a converged angle

const MESH = MeshSettings(first_layer = 5e-6, bl_ratio = 1.2, h_foil = 0.008, h_te = 0.002,
                          wake_ymin = -0.5, wake_ymax = 1.0)
const FLOW = FlowSettings(iterations = 2000, Tu = 0.02, nut_ratio = 100.0,
                          wall_functions = false, write_every = 0)

"""
Number of iterations and final p residual of the XCALibre result. The residual vector is
preallocated with zeros, so after an early stop the iterations are the entries up to the
last non-zero one. Returns `(0, NaN)` if the residuals cannot be read.
"""
function last_residual(res)
    try
        r = res.p
        n = something(findlast(!iszero, r), 0)
        return n, Float64(r[n])
    catch
        return 0, NaN
    end
end

function write_polar(path, rows)
    open(path, "w") do io
        println(io, "alpha,cl,cd,cm")
        for r in sort(filter(r -> r.converged, rows); by = r -> r.alpha)
            @printf(io, "%.16g,%.16g,%.16g,%.16g\n", r.alpha, r.cl, r.cd, r.cm)
        end
    end
end

function write_log(path, rows)
    open(path, "w") do io
        println(io, "alpha,cl,cd,cm,cd_pressure,residual_p,iterations,converged,seconds,cells")
        for r in sort(rows; by = r -> r.alpha)
            @printf(io, "%.16g,%.16g,%.16g,%.16g,%.16g,%.6g,%d,%s,%.0f,%d\n", r.alpha, r.cl, r.cd,
                    r.cm, r.cd_pressure, r.residual, r.iterations, r.converged, r.seconds, r.cells)
        end
    end
end

function compute_polar(name)
    file = joinpath(DATA, "$(name).dat")
    isfile(file) || error("unknown profile '$name': $file not found")
    coords = read_dat(file)
    prefix = joinpath(OUTPUT, "$(name)_polar")
    unv, stats = airfoil_mesh(coords, joinpath(mktempdir(), "$(name)_a0.unv"); alpha = 0.0, set = MESH)
    cells = stats.quads + stats.triangles
    @info "$name: mesh with $cells cells"

    vtk_dir = mkpath(joinpath(OUTPUT, "$(name)_vtk"))
    rows = NamedTuple[]
    function run_angle(alpha, init)
        run_dir = mktempdir()
        t = @elapsed res = solve_airfoil(unv; set = FLOW, alpha = alpha, init = init, output_dir = run_dir)
        iters, resid = last_residual(res.residuals)
        # XCALibre writes iteration_<n>.vtk at the last iteration; keep it under a fixed name
        vtks = filter(f -> endswith(f, ".vtk"), readdir(run_dir))
        if isempty(vtks)
            @warn "$name α = $(alpha)°: no VTK file written"
        else
            last_vtk = argmax(f -> parse(Int, match(r"(\d+)\.vtk$", f)[1]), vtks)
            mv(joinpath(run_dir, last_vtk), joinpath(vtk_dir, "$(name)_a$(round(alpha; digits = 1)).vtk"); force = true)
        end
        rm(run_dir; recursive = true, force = true)
        row = (alpha = alpha, cl = res.cl, cd = res.cd, cm = res.cm, cd_pressure = res.cd_pressure,
               residual = resid, iterations = iters, converged = resid < RESIDUAL_LIMIT, seconds = t, cells = cells)
        push!(rows, row)
        write_polar(prefix * ".csv", rows)
        write_log(prefix * "_log.csv", rows)
        @info "$name α = $(alpha)°: Cl = $(round(row.cl, digits = 4)), Cd = $(round(row.cd, digits = 4)), " *
              "Cm = $(round(row.cm, digits = 4)), residual p = $(round(resid, sigdigits = 2)) after $iters iterations, " *
              "$(round(t / 60, digits = 1)) min" * (row.converged ? "" : "  NOT CONVERGED")
        return res.model
    end

    model = nothing
    model_a0 = nothing
    for alpha in ANGLES_UP
        model = run_angle(alpha, model)
        alpha == 0.0 && (model_a0 = model)
    end
    model = model_a0
    for alpha in ANGLES_DOWN
        model = run_angle(alpha, model)
    end
    return prefix * ".csv"
end

names = isempty(ARGS) ? ["NACA0012"] : ARGS
for name in names
    @info "Written: " * compute_polar(name)
end
