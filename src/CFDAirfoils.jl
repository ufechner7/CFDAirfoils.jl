"""
    CFDAirfoils

Airfoil geometry and 2D RANS CFD polars of airfoils, validated against wind-tunnel data.
"""
module CFDAirfoils

using Printf

export signed_area, self_intersections, naca4
export read_dat, write_dat, write_svg
export export_naca4

const DATA_DIR = joinpath(dirname(@__DIR__), "data")

include("profiles.jl")
include("io.jl")

"""
    export_naca4(code="0012"; outdir=DATA_DIR, n=80) -> Vector{String}

Write the NACA 4-digit airfoil `code` (see [`naca4`](@ref)) as `NACA<code>.dat` and
`NACA<code>.svg` to `outdir` and return the paths. The NACA0012 is the first validation
case of the CFD setup (`docs/validation.md`).
"""
function export_naca4(code::AbstractString = "0012"; outdir = DATA_DIR, n = 80)
    coords = naca4(code; n)
    dat = joinpath(outdir, "NACA$(code).dat")
    svg = joinpath(outdir, "NACA$(code).svg")
    write_dat(dat, coords)
    write_svg(svg, coords; title = basename(dat))
    return [dat, svg]
end

end
