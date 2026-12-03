# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

# Show airfoil profiles with GLMakie, with the true aspect ratio. The dots are the points
# of the .dat files. Without arguments the NACA0012 (data/NACA0012.dat) is shown, the
# first validation case of the CFD setup (docs/validation.md).
#
# Usage:
#   bin/run_julia examples/plot_profiles.jl                       # NACA0012
#   bin/run_julia examples/plot_profiles.jl NACA0012              # any data/<name>.dat
#   bin/run_julia examples/plot_profiles.jl path/to/airfoil.dat   # any Selig .dat file

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using CFDAirfoils
using GLMakie

function profile_files(args)
    names = isempty(args) ? ["NACA0012"] : args
    map(names) do name
        endswith(name, ".dat") ? name : joinpath(CFDAirfoils.DATA_DIR, "$name.dat")
    end
end

function plot_profiles(profiles; title = "Airfoil profiles")
    fig = Figure(size = (1400, 450))
    ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "x/c", ylabel = "y/c", title)
    for (label, points) in profiles
        lines!(ax, first.(points), last.(points); label)
        scatter!(ax, first.(points), last.(points); markersize = 4)
    end
    axislegend(ax; position = :rt)
    fig
end

files = profile_files(ARGS)
fig = plot_profiles([replace(basename(f), ".dat" => "") => read_dat(f) for f in files])
display(fig)
