# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

# Compare the CFD results of the NACA0012 validation (docs/validation.md) with the
# measurements of Ladson (NASA TM-4074, 1988, Re = 6e6, transition tripped with 80, 120
# and 180 grit): Cl, Cd and Cm over the angle of attack. Cd is shown as the total drag
# and split into pressure and friction drag. The experiment measures only the total drag
# (wake rake), and the data file contains no Cm.
#
# Data: data/NACA0012_cfd.csv and data/NACA0012_Ladson.dat.
#
# Usage:
#   bin/run_julia examples/plot_validation.jl          # show the figure
#   bin/run_julia examples/plot_validation.jl save     # also write docs/images/naca0012_polars.png

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using CFDAirfoils
using GLMakie

const DATA_DIR = joinpath(pkgdir(CFDAirfoils), "data")

"""
    read_cfd(path) -> NamedTuple of vectors

Read the CFD results (comma separated, lines starting with # are comments).
"""
function read_cfd(path)
    lines = filter(l -> !isempty(l) && !startswith(l, "#"), readlines(path))
    header = Symbol.(split(lines[1], ","))
    rows = [split(l, ",") for l in lines[2:end]]
    col(name) = [r[findfirst(==(name), header)] for r in rows]
    num(name) = parse.(Float64, col(name))
    (alpha = num(:alpha), cl = num(:cl), cd = num(:cd), cd_pressure = num(:cd_pressure),
     cd_friction = num(:cd_friction), cm = num(:cm), converged = col(:converged) .== "true")
end

"""
    read_ladson(path) -> Vector of (grit, alpha, cl, cd)

Read the Tecplot-style file with one zone per grit size.
"""
function read_ladson(path)
    zones = []
    for line in readlines(path)
        if startswith(line, "zone")
            push!(zones, (grit = match(r"\"(.*)\"", line)[1], alpha = Float64[],
                          cl = Float64[], cd = Float64[]))
        elseif !isempty(zones) && !isempty(strip(line))
            a, cl, cd = parse.(Float64, split(line))
            push!(zones[end].alpha, a); push!(zones[end].cl, cl); push!(zones[end].cd, cd)
        end
    end
    zones
end

function plot_validation()
    cfd = read_cfd(joinpath(DATA_DIR, "NACA0012_cfd.csv"))
    exp = read_ladson(joinpath(DATA_DIR, "NACA0012_Ladson.dat"))
    conv = cfd.converged
    fig = Figure(size = (1500, 500))
    title = "NACA0012: CFD (Re = 5.0e6, k-ω SST) vs. Ladson (Re = 6e6, tripped)"
    Label(fig[0, 1:3], title; fontsize = 18, font = :bold)
    axs = [Axis(fig[1, i]; xlabel = "α [°]", ylabel) for (i, ylabel) in
           enumerate(("Cl", "Cd", "Cm (quarter chord)"))]
    markers = (:circle, :rect, :utriangle)
    for (z, m) in zip(exp, markers)
        label = "experiment, $(z.grit)"
        scatter!(axs[1], z.alpha, z.cl; marker = m, color = (:black, 0.6), label)
        scatter!(axs[2], z.alpha, z.cd; marker = m, color = (:black, 0.6), label)
    end
    # CFD: lines through all points, filled markers converged, open markers not converged
    function cfd!(ax, y, color, label)
        lines!(ax, cfd.alpha, y; color, label)
        scatter!(ax, cfd.alpha[conv], y[conv]; color)
        scatter!(ax, cfd.alpha[.!conv], y[.!conv]; color = :white, strokecolor = color,
                 strokewidth = 1.5)
    end
    cfd!(axs[1], cfd.cl, :dodgerblue, "CFD")
    cfd!(axs[2], cfd.cd, :dodgerblue, "CFD, total")
    cfd!(axs[2], cfd.cd_pressure, :orange, "CFD, pressure")
    cfd!(axs[2], cfd.cd_friction, :green, "CFD, friction")
    cfd!(axs[3], cfd.cm, :dodgerblue, "CFD")
    hlines!(axs[3], 0.0; color = :gray, linestyle = :dash, label = "symmetric foil: 0")
    ylims!(axs[1], -0.1, 1.8)
    ylims!(axs[2], 0, 0.1)
    for ax in axs
        xlims!(ax, -1, 21)
    end
    axislegend(axs[1]; position = :lt)
    axislegend(axs[2]; position = :lt)
    axislegend(axs[3]; position = :lb)
    Label(fig[2, 1:3], "CFD at α = 0, 10, 12.5, 15, 17.5 and 20° only; open markers: not " *
          "converged (α = 20°). Cd at 20° (0.19) and the stalled experiment (0.19–0.43 " *
          "above 18°) are outside the Cd axis.";
          fontsize = 13)
    fig
end

fig = plot_validation()
if "save" in ARGS
    file = joinpath(pkgdir(CFDAirfoils), "docs", "images", "naca0012_polars.png")
    save(file, fig)
    println("Written: ", relpath(file))
end
display(fig)
