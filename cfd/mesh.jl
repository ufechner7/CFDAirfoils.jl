# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

# 2D meshes around an airfoil for XCALibre.jl, made with Gmsh and written as ASCII UNV.
#
# The airfoil (chord 1, from a .dat file or a coordinate vector) is rotated by -α about
# the quarter chord, so that the inflow is always along +x: lift and drag are then the
# y and x components of the force. The domain is a rectangle with the patches
# `inlet` (x = x_min), `outlet` (x = x_max), `top`, `bottom` and `foil`.

using Gmsh: gmsh
using CFDAirfoils: naca4
using Printf

"""
    MeshSettings

- `far`: distance of the inlet, top and bottom boundary from the quarter chord, in chords
- `wake`: distance of the outlet from the quarter chord, in chords
- `h_far`: cell size at the outer boundary
- `h_foil`: cell size along the foil surface
- `h_te`: cell size at the trailing edge and at sharp corners (e.g. where a thin canopy meets a tube)
- `first_layer`: height of the first boundary-layer cell
- `bl_ratio`: growth ratio of the boundary-layer cells
- `bl_thickness`: total thickness of the quad boundary layer
- `corner_angle`: direction change (rad) above which a point of the foil is a corner
- `h_near`: cell size of the triangles near the foil, up to the distance `d_near`
  (default `h_foil`, i.e. no extra refinement)
- `d_near`: distance from the foil within which `h_near` is used
- `wake_ymin`, `wake_ymax`: y range of the refined wake box (x from 0.9 to 3 chords);
  widen it upwards when the inflow is rotated (`solve_airfoil(...; alpha)`), the wake
  rises by about 2.1 tan α at x = 3
"""
Base.@kwdef struct MeshSettings
    far::Float64 = 20.0
    wake::Float64 = 30.0
    h_far::Float64 = 1.5
    h_foil::Float64 = 0.008
    h_te::Float64 = 0.002
    first_layer::Float64 = 1e-3       # y+ ≈ 30 … 100 at Re ≈ 4e6 … 5e6, chord 1 m (wall functions)
    bl_ratio::Float64 = 1.2
    bl_thickness::Float64 = 0.005     # thicker failed in Gmsh at a 2 mm thin skin ("Edge not recovered")
    corner_angle::Float64 = deg2rad(20)
    h_near::Float64 = 0.008
    d_near::Float64 = 0.03
    wake_ymin::Float64 = -0.3
    wake_ymax::Float64 = 0.3
end

"""
    corner_points(coords, min_angle) -> Vector{Int}

Indices (in `1:length(coords)-1`) of the points of the closed outline `coords` where
the direction changes by more than `min_angle`, always including the trailing edge.
"""
function corner_points(coords, min_angle)
    m = length(coords) - 1
    idx = [1]
    for i in 2:m
        a, b, c = coords[i - 1], coords[i], coords[i + 1]
        φ1 = atan(b[2] - a[2], b[1] - a[1])
        φ2 = atan(c[2] - b[2], c[1] - b[1])
        abs(mod(φ2 - φ1 + π, 2π) - π) > min_angle && push!(idx, i)
    end
    return idx
end

"""
    write_unv(path, xy, edges, groups, cells)

Write a 2D mesh as ASCII UNV in the layout of SALOME, which `XCALibre.UNV2D_mesh` reads:
dataset 2411 (nodes, numbered 1…N in the order of `xy`), 2412 (first the boundary edges,
then the cells, numbered consecutively) and 2467 (named groups of boundary edges).
`groups` is a vector of `name => edge indices` (indices into `edges`).
"""
function write_unv(path, xy::Matrix{Float64}, edges::Vector{NTuple{2, Int}},
        groups::Vector{Pair{String, Vector{Int}}}, cells::Vector{Vector{Int}})
    open(path, "w") do io
        println(io, "    -1\n  2411")
        for i in axes(xy, 1)
            @printf(io, "%10d%10d%10d%10d\n", i, 1, 1, 11)
            @printf(io, "%25.16E%25.16E%25.16E\n", xy[i, 1], xy[i, 2], 0.0)
        end
        println(io, "    -1\n    -1\n  2412")
        id = 0
        for (a, b) in edges
            id += 1
            @printf(io, "%10d%10d%10d%10d%10d%10d\n", id, 11, 2, 1, 7, 2)
            @printf(io, "%10d%10d%10d\n", 0, 0, 0)
            @printf(io, "%10d%10d\n", a, b)
        end
        for c in cells
            id += 1
            @printf(io, "%10d%10d%10d%10d%10d%10d\n", id, length(c) == 3 ? 91 : 94, 2, 1, 7, length(c))
            println(io, join((@sprintf("%10d", v) for v in c)))
        end
        println(io, "    -1\n    -1\n  2467")
        for (g, (name, members)) in enumerate(groups)
            @printf(io, "%10d%10d%10d%10d%10d%10d%10d%10d\n", g, 0, 0, 0, 0, 0, 0, length(members))
            println(io, name)
            for k in 1:2:length(members)
                if k < length(members)
                    @printf(io, "%10d%10d%10d%10d%10d%10d%10d%10d\n", 8, members[k], 0, 0, 8, members[k + 1], 0, 0)
                else
                    @printf(io, "%10d%10d%10d%10d\n", 8, members[k], 0, 0)
                end
            end
        end
        println(io, "    -1")
    end
    return path
end

"""
    airfoil_mesh(coords, path; alpha=0.0, set=MeshSettings(), gui=false) -> (path, stats)

Mesh the domain around the closed airfoil outline `coords` (chord 1, Selig order),
rotated by the angle of attack `alpha` (rad, positive nose up) about the quarter chord,
and write it to `path` as UNV. Returns the path and a named tuple with the numbers of
nodes, quads and triangles.
"""
function airfoil_mesh(coords, path; alpha = 0.0, set = MeshSettings(), gui = false)
    # rotate by -alpha about the quarter chord: positive alpha lifts the nose
    rot(p) = (x = p[1] - 0.25; y = p[2];
              (0.25 + x * cos(alpha) + y * sin(alpha), -x * sin(alpha) + y * cos(alpha)))
    pts = rot.(coords[1:(end - 1)])          # without the repeated first point
    corners = corner_points(coords, set.corner_angle)

    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("airfoil")
        geo = gmsh.model.geo
        tags = [geo.addPoint(p[1], p[2], 0.0, i in corners ? set.h_te : set.h_foil)
                for (i, p) in enumerate(pts)]
        # one spline between consecutive corners, so that the corners stay sharp
        bounds = vcat(corners, length(pts) + 1)
        foil = Int[]
        for k in 1:(length(bounds) - 1)
            seg = [tags[mod1(i, length(tags))] for i in bounds[k]:bounds[k + 1]]
            push!(foil, geo.addSpline(seg))
        end
        x0, x1, y0, y1 = 0.25 - set.far, 0.25 + set.wake, -set.far, set.far
        c = [geo.addPoint(x, y, 0.0, set.h_far) for (x, y) in ((x0, y0), (x1, y0), (x1, y1), (x0, y1))]
        bottom = geo.addLine(c[1], c[2])
        outlet = geo.addLine(c[2], c[3])
        top = geo.addLine(c[3], c[4])
        inlet = geo.addLine(c[4], c[1])
        outer = geo.addCurveLoop([bottom, outlet, top, inlet])
        inner = geo.addCurveLoop(foil)
        surf = geo.addPlaneSurface([outer, inner])
        geo.synchronize()

        for (name, curves) in (("inlet", [inlet]), ("outlet", [outlet]), ("top", [top]),
                               ("bottom", [bottom]), ("foil", foil))
            gmsh.model.addPhysicalGroup(1, curves, -1, name)
        end
        gmsh.model.addPhysicalGroup(2, [surf], -1, "fluid")

        f = gmsh.model.mesh.field
        bl = f.add("BoundaryLayer")
        f.setNumbers(bl, "CurvesList", foil)
        f.setNumber(bl, "Size", set.first_layer)
        f.setNumber(bl, "Ratio", set.bl_ratio)
        f.setNumber(bl, "Thickness", set.bl_thickness)
        f.setNumber(bl, "Quads", 1)
        f.setNumbers(bl, "FanPointsList", [tags[1]])
        f.setAsBoundaryLayer(bl)
        # cell size growing from the foil and its wake to the outer boundary
        dist = f.add("Distance")
        f.setNumbers(dist, "CurvesList", foil)
        f.setNumber(dist, "Sampling", 200)
        thr = f.add("Threshold")
        f.setNumber(thr, "InField", dist)
        f.setNumber(thr, "SizeMin", set.h_foil)
        f.setNumber(thr, "SizeMax", set.h_far)
        f.setNumber(thr, "DistMin", 0.05)
        f.setNumber(thr, "DistMax", 0.5 * set.far)
        wake = f.add("Box")
        f.setNumber(wake, "VIn", 0.02)
        f.setNumber(wake, "VOut", set.h_far)
        f.setNumber(wake, "XMin", 0.9)
        f.setNumber(wake, "XMax", 3.0)
        f.setNumber(wake, "YMin", set.wake_ymin)
        f.setNumber(wake, "YMax", set.wake_ymax)
        f.setNumber(wake, "Thickness", 1.0)
        near = f.add("Threshold")
        f.setNumber(near, "InField", dist)
        f.setNumber(near, "SizeMin", set.h_near)
        f.setNumber(near, "SizeMax", set.h_far)
        f.setNumber(near, "DistMin", set.d_near)
        f.setNumber(near, "DistMax", set.d_near + 10 * set.h_foil)
        fmin = f.add("Min")
        f.setNumbers(fmin, "FieldsList", [thr, wake, near])
        f.setAsBackgroundMesh(fmin)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 1)
        gmsh.option.setNumber("Mesh.Algorithm", 6)

        gmsh.model.mesh.generate(2)
        gmsh.model.mesh.renumberNodes()
        gmsh.model.mesh.renumberElements()
        gui && gmsh.fltk.run()

        node_tags, xyz, _ = gmsh.model.mesh.getNodes()
        index = Dict(Int(t) => i for (i, t) in enumerate(node_tags))
        xy = Matrix{Float64}(undef, length(node_tags), 2)
        for i in eachindex(node_tags)
            xy[i, 1] = xyz[3i - 2]
            xy[i, 2] = xyz[3i - 1]
        end

        edges = NTuple{2, Int}[]
        groups = Pair{String, Vector{Int}}[]
        for (dim, ptag) in gmsh.model.getPhysicalGroups(1)
            name = gmsh.model.getPhysicalName(dim, ptag)
            members = Int[]
            for curve in gmsh.model.getEntitiesForPhysicalGroup(dim, ptag)
                types, _, enodes = gmsh.model.mesh.getElements(1, curve)
                for (t, en) in zip(types, enodes)
                    t == 1 || error("Unexpected boundary element type $t")
                    for k in 1:2:length(en)
                        push!(edges, (index[Int(en[k])], index[Int(en[k + 1])]))
                        push!(members, length(edges))
                    end
                end
            end
            push!(groups, name => members)
        end

        cells = Vector{Int}[]
        nquad = ntri = 0
        types, _, enodes = gmsh.model.mesh.getElements(2)
        for (t, en) in zip(types, enodes)
            nv = t == 2 ? 3 : t == 3 ? 4 : error("Unexpected cell type $t")
            for k in 1:nv:length(en)
                push!(cells, [index[Int(en[k + j])] for j in 0:(nv - 1)])
            end
            t == 3 ? (nquad += length(en) ÷ 4) : (ntri += length(en) ÷ 3)
        end
        write_unv(path, xy, edges, groups, cells)
        return path, (nodes = size(xy, 1), quads = nquad, triangles = ntri)
    finally
        gmsh.finalize()
    end
end
