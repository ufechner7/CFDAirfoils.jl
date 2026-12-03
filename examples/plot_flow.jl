# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

# Show the flow around the NACA0012 from a converged CFD solution: the velocity magnitude
# with streamlines, and the pressure coefficient Cp. The solutions are the VTK files of
# the α chain used to validate the CFD setup (docs/validation.md), in
# output/naca0012_chain/naca0012_a<α>.vtk (written by the cfd/ code, not tracked by git).
#
# The mesh has the foil at α = 0 and the inflow rotated by α; for the plot the
# coordinates are rotated back, so that the flow comes from the left and the foil is
# inclined by α.
#
# Usage:
#   bin/run_julia examples/plot_flow.jl          # α = 15°
#   bin/run_julia examples/plot_flow.jl 20       # any α of the chain: 10, 12.5, 15, 17.5, 20

using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using CFDAirfoils
using GLMakie
using GLMakie.GeometryBasics: GLTriangleFace
using LinearAlgebra: norm

const OUTPUT_DIR = joinpath(pkgdir(CFDAirfoils), "output", "naca0012_chain")
const U_INF = 15.0 * 4.89      # inflow of the 1 m chord mesh: v_app * chord (Re = 5.0e6)
const WINDOW = (-0.4, 1.6, -0.6, 0.5)   # x_min, x_max, y_min, y_max of the plot, in chords

"""
    read_vtk(path) -> (points, cells, U, p)

Read the points, the cells (0-based point indices) and the cell values of U (x and y)
and p from an ASCII VTK file written by XCALibre.
"""
function read_vtk(path)
    lines = readlines(path)
    i = findfirst(startswith("POINTS"), lines)
    n = parse(Int, split(lines[i])[2])
    points = [Tuple(parse.(Float64, split(l)[1:2])) for l in lines[i .+ (1:n)]]
    i = findfirst(startswith("CELLS"), lines)
    m = parse(Int, split(lines[i])[2])
    cells = [parse.(Int, split(l))[2:end] for l in lines[i .+ (1:m)]]
    i = findfirst(startswith("VECTORS U"), lines)
    U = [Tuple(parse.(Float64, split(l)[1:2])) for l in lines[i .+ (1:m)]]
    i = findfirst(startswith("SCALARS p"), lines)
    p = [parse(Float64, l) for l in lines[i + 1 .+ (1:m)]]
    return points, cells, U, p
end

rotate((x, y), α) = (x * cosd(α) + y * sind(α), -x * sind(α) + y * cosd(α))

inside_window((x, y)) = WINDOW[1] <= x <= WINDOW[2] && WINDOW[3] <= y <= WINDOW[4]

# true if the bounding box of the points overlaps the plot window
function overlaps_window(pts)
    xs = first.(pts); ys = last.(pts)
    maximum(xs) >= WINDOW[1] && minimum(xs) <= WINDOW[2] &&
        maximum(ys) >= WINDOW[3] && minimum(ys) <= WINDOW[4]
end

"""
    cell_mesh(points, cells, values) -> (vertices, faces, colors)

Triangles of all cells in the plot window, with separate vertices per triangle, so that
every cell gets its own colour (cell values, no smoothing).
"""
function cell_mesh(points, cells, values)
    vertices = Point2f[]; colors = Float32[]; faces = GLTriangleFace[]
    for (c, cell) in enumerate(cells)
        pts = points[cell .+ 1]
        overlaps_window(pts) || continue
        for k in 2:length(cell) - 1          # fan triangulation of triangles and quads
            n = length(vertices)
            append!(vertices, Point2f.((pts[1], pts[k], pts[k + 1])))
            append!(colors, fill(Float32(values[c]), 3))
            push!(faces, GLTriangleFace(n + 1, n + 2, n + 3))
        end
    end
    return vertices, faces, colors
end

"""
    velocity_field(centres, U, foil) -> (x, y, ux, uy)

Velocity on a regular grid in the plot window, from the nearest cell centre; zero inside
the foil, so that the streamlines stop there.
"""
function velocity_field(centres, U, foil; nx = 200, ny = 110)
    xs = range(WINDOW[1], WINDOW[2]; length = nx)
    ys = range(WINDOW[3], WINDOW[4]; length = ny)
    near = [i for i in eachindex(centres) if inside_window(centres[i])]
    ux = zeros(nx, ny); uy = zeros(nx, ny)
    for (i, x) in enumerate(xs), (j, y) in enumerate(ys)
        point_in_polygon((x, y), foil) && continue
        k = near[argmin([(centres[c][1] - x)^2 + (centres[c][2] - y)^2 for c in near])]
        ux[i, j], uy[i, j] = U[k]
    end
    return xs, ys, ux, uy
end

function point_in_polygon((x, y), poly)
    inside = false
    for i in 1:length(poly) - 1
        (x1, y1), (x2, y2) = poly[i], poly[i + 1]
        if (y1 > y) != (y2 > y) && x < x1 + (y - y1) * (x2 - x1) / (y2 - y1)
            inside = !inside
        end
    end
    return inside
end

function plot_flow(α)
    file = joinpath(OUTPUT_DIR, "naca0012_a$(round(α; digits = 1)).vtk")
    isfile(file) || error("$file not found; the solutions of the CFD validation are " *
                          "only on the machine that ran it")
    points, cells, U, p = read_vtk(file)
    points = [rotate(pt, α) for pt in points]
    U = [rotate(u, α) for u in U]
    centres = [Tuple(sum(collect.(points[c .+ 1])) / length(c)) for c in cells]
    foil = [rotate(pt, α) for pt in naca4("0012")]
    speed = [norm(u) / U_INF for u in U]
    cp = p ./ (0.5 * U_INF^2)

    fig = Figure()
    for (row, values, label, cmap, range) in
            ((1, speed, "|U| / U∞", :viridis, (0, 1.8)),
             (2, cp, "Cp", :RdBu, (-3, 1)))
        # fixed size with the aspect ratio of the window, so that x and y have the same scale
        width = 1000
        height = round(Int, width * (WINDOW[4] - WINDOW[3]) / (WINDOW[2] - WINDOW[1]))
        ax = Axis(fig[row, 1]; width, height, limits = WINDOW,
                  title = "NACA0012, α = $(α)°, Re = 5.0e6: $label",
                  xlabel = "x/c", ylabel = "y/c")
        vertices, faces, colors = cell_mesh(points, cells, values)
        plt = mesh!(ax, vertices, faces; color = colors, colormap = cmap,
                    colorrange = range, shading = NoShading)
        Colorbar(fig[row, 2], plt; label)
        if row == 1
            xs, ys, ux, uy = velocity_field(centres, U, foil)
            itp(x, y) = begin
                i = clamp(searchsortedlast(xs, x), 1, length(xs))
                j = clamp(searchsortedlast(ys, y), 1, length(ys))
                Point2f(ux[i, j], uy[i, j])
            end
            streamplot!(ax, itp, xs[1] .. xs[end], ys[1] .. ys[end];
                        color = _ -> RGBAf(1, 1, 1, 0.6), linewidth = 0.8, arrow_size = 6,
                        gridsize = (40, 25), density = 1.5)
        end
        poly!(ax, Point2f.(foil); color = :gray80, strokecolor = :black, strokewidth = 1)
    end
    resize_to_layout!(fig)
    fig
end

α = isempty(ARGS) ? 15.0 : parse(Float64, ARGS[1])
fig = plot_flow(α)
display(fig)
