# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

# Checks of a solution of solve.jl: y+ of the first cell, drag from a momentum balance
# over the domain, and the surface pressure integrated with face instead of cell values.

"""
    yplus(model; patch=:foil, Cmu=0.09) -> (x, yplus)

y+ of the cells next to `patch`, as the wall functions compute it:
`y+ = Cμ^¼ √k y / ν`, with `y` the normal distance of the cell centre from the face.
Returns the face centre x and y+ for each face.
"""
function yplus(model; patch = :foil, Cmu = 0.09)
    mesh = model.domain
    k = model.turbulence.k.values
    nu = model.fluid.nu[1]
    ID = XCALibre.boundary_index(model.boundary_info, patch)
    xs = Float64[]
    yp = Float64[]
    for fID in mesh.boundaries[ID].IDs_range
        face = mesh.faces[fID]
        c = mesh.boundary_cellsID[fID]
        d = mesh.cells[c].centre - face.centre
        y = abs(d[1] * face.normal[1] + d[2] * face.normal[2])
        push!(xs, face.centre[1])
        push!(yp, Cmu^0.25 * sqrt(max(k[c], 0.0)) * y / nu)
    end
    return xs, yp
end

"""
    strip_integral(f, mesh, x0, dx) -> Float64

∫ f dy along the vertical line x = x0 over the whole domain height, approximated by the
area-weighted sum over the cells whose centre lies in the strip |x - x0| < dx, divided
by the strip width 2dx. `f(i)` is the value of cell `i`.
"""
function strip_integral(f, mesh, x0, dx)
    s = 0.0
    for (i, cell) in enumerate(mesh.cells)
        abs(cell.centre[1] - x0) < dx && (s += f(i) * cell.volume)
    end
    return s / (2dx)
end

"""
    wake_drag(model, U; x_in=-19.0, dx_in=1.0, x_wake=2.0, dx_wake=0.05) -> (cd, mass_error)

Drag coefficient (chord 1, kinematic pressure) from the momentum balance between the
vertical lines `x_in` (near the inlet) and `x_wake` (behind the foil):
`D/ρ = ∫(p + u²) dy |_in - ∫(p + u²) dy |_wake`. This holds because the velocity is fixed
(v = 0) on the top and bottom boundary, so no momentum leaves there. `mass_error` is the
relative difference of `∫u dy` between both lines, a check of the strip integration.
"""
function wake_drag(model, U; x_in = -19.0, dx_in = 1.0, x_wake = 2.0, dx_wake = 0.05)
    mesh = model.domain
    p = model.momentum.p.values
    u = model.momentum.U.x.values
    I(x0, dx) = strip_integral(i -> p[i] + u[i]^2, mesh, x0, dx)
    Q(x0, dx) = strip_integral(i -> u[i], mesh, x0, dx)
    D = I(x_in, dx_in) - I(x_wake, dx_wake)
    q_in, q_wake = Q(x_in, dx_in), Q(x_wake, dx_wake)
    return D / (0.5 * U^2), (q_wake - q_in) / q_in
end

"""
    cell_gradient(mesh, values, c) -> (gx, gy)

Least-squares gradient of the cell values `values` in cell `c` from its neighbour cells.
"""
function cell_gradient(mesh, values, c)
    xc = mesh.cells[c].centre
    a11 = a12 = a22 = b1 = b2 = 0.0
    for fi in mesh.cell_faces_range[c]
        n = mesh.cell_neighbours[fi]
        (n == 0 || n == c) && continue
        dx = mesh.cells[n].centre[1] - xc[1]
        dy = mesh.cells[n].centre[2] - xc[2]
        dv = values[n] - values[c]
        a11 += dx * dx; a12 += dx * dy; a22 += dy * dy
        b1 += dx * dv;  b2 += dy * dv
    end
    det = a11 * a22 - a12^2
    abs(det) < eps() && return (0.0, 0.0)
    return ((a22 * b1 - a12 * b2) / det, (a11 * b2 - a12 * b1) / det)
end

"""
    pressure_force_faces(model; patch=:foil) -> (Fx, Fy)

Pressure force on `patch` (kinematic, per unit span) with the pressure extrapolated
from the owner cell centre to each face centre with the least-squares gradient, instead
of the owner-cell value that `XCALibre.pressure_force` uses.
"""
function pressure_force_faces(model; patch = :foil)
    mesh = model.domain
    p = model.momentum.p.values
    ID = XCALibre.boundary_index(model.boundary_info, patch)
    Fx = Fy = 0.0
    for fID in mesh.boundaries[ID].IDs_range
        face = mesh.faces[fID]
        c = mesh.boundary_cellsID[fID]
        gx, gy = cell_gradient(mesh, p, c)
        d = face.centre - mesh.cells[c].centre
        pf = p[c] + gx * d[1] + gy * d[2]
        Fx += pf * face.area * face.normal[1]
        Fy += pf * face.area * face.normal[2]
    end
    return Fx, Fy
end

"""
    model_fields(model) -> (; Ux, Uy, Uz, p, k, omega, nut)

The cell values of the flow fields of a solved `model`.
"""
model_fields(model) = (Ux = model.momentum.U.x.values, Uy = model.momentum.U.y.values,
    Uz = model.momentum.U.z.values, p = model.momentum.p.values,
    k = model.turbulence.k.values, omega = model.turbulence.omega.values,
    nut = model.turbulence.nut.values)

"""
    read_vtk_fields(path) -> (; Ux, Uy, Uz, p, k, omega, nut)

Read the cell values of the flow fields from an ASCII VTK file written by XCALibre
(`VECTORS U` and `SCALARS p, k, omega, nut` after `CELL_DATA n`), in the cell order of
the mesh.
"""
function read_vtk_fields(path)
    lines = readlines(path)
    i0 = findfirst(l -> startswith(l, "CELL_DATA"), lines)
    n = parse(Int, split(lines[i0])[2])
    function block(header, skip)
        i = findnext(l -> startswith(l, header), lines, i0)
        isnothing(i) && error("$header not found in $path")
        [parse.(Float64, split(l)) for l in lines[i + skip .+ (1:n)]]
    end
    U = block("VECTORS U ", 0)
    scalar(name) = first.(block("SCALARS $name ", 1))
    (Ux = getindex.(U, 1), Uy = getindex.(U, 2), Uz = getindex.(U, 3), p = scalar("p"),
     k = scalar("k"), omega = scalar("omega"), nut = scalar("nut"))
end
