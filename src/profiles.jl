# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

const Point = NTuple{2, Float64}

cross(o, a, b) = (a[1] - o[1]) * (b[2] - o[2]) - (a[2] - o[2]) * (b[1] - o[1])

"""
    signed_area(coords) -> Float64

Area enclosed by the closed outline `coords` (shoelace formula); positive if the
points run counter-clockwise, as in a `.dat` file that starts with the upper surface.
"""
function signed_area(coords::Vector{Point})
    a = 0.0
    for i in 1:(length(coords) - 1)
        a += coords[i][1] * coords[i + 1][2] - coords[i + 1][1] * coords[i][2]
    end
    return a / 2
end

"""
    self_intersections(coords) -> Vector{Tuple{Int, Int}}

Pairs of non-adjacent segments of the closed outline `coords` that cross each other.
"""
function self_intersections(coords::Vector{Point})
    m = length(coords) - 1
    hits = Tuple{Int, Int}[]
    for i in 1:m, j in (i + 2):m
        (i == 1 && j == m) && continue   # first and last segment share the TE point
        a, b = coords[i], coords[i + 1]
        c, d = coords[j], coords[j + 1]
        d1, d2 = cross(c, d, a), cross(c, d, b)
        d3, d4 = cross(a, b, c), cross(a, b, d)
        if d1 * d2 < 0 && d3 * d4 < 0
            push!(hits, (i, j))
        end
    end
    return hits
end

"""
    naca4(code="0012"; n=80) -> Vector{NTuple{2, Float64}}

Coordinates of a NACA 4-digit airfoil with closed trailing edge, cosine spaced, in the
order of a Selig `.dat` file (TE → upper → LE → lower → TE, first point repeated).
"""
function naca4(code = "0012"; n = 80)
    m = parse(Int, code[1]) / 100
    p = parse(Int, code[2]) / 10
    t = parse(Int, code[3:4]) / 100
    xs = [(1 - cos(π * i / n)) / 2 for i in 0:n]
    yt(x) = 5t * (0.2969sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4)
    yc(x) = p == 0 ? 0.0 : x < p ? m / p^2 * (2p * x - x^2) : m / (1 - p)^2 * ((1 - 2p) + 2p * x - x^2)
    dyc(x) = p == 0 ? 0.0 : x < p ? 2m / p^2 * (p - x) : 2m / (1 - p)^2 * (p - x)
    surf(x, s) = (θ = atan(dyc(x)); (x - s * yt(x) * sin(θ), yc(x) + s * yt(x) * cos(θ)))
    upper = [surf(x, 1) for x in reverse(xs)]
    lower = [surf(x, -1) for x in xs[2:end]]
    coords = vcat(upper, lower)
    # the thickness formula is zero at x = 1 only up to rounding (about 1e-17)
    coords[1] = coords[end] = (1.0, 0.0)
    return coords
end
