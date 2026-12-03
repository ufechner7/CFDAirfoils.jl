# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

"""
    write_dat(path, coords)

Write airfoil coordinates as a Selig-style `.dat` file without header: two columns
x/c and y/c with 10 decimals.
"""
function write_dat(path::AbstractString, coords::Vector{Point})
    open(path, "w") do io
        for (x, y) in coords
            @printf(io, " %.10f  %.10f\n", x, y)
        end
    end
    return path
end

"""
    read_dat(path) -> Vector{Point}

Read a two-column airfoil coordinate file. Lines that do not start with two
numbers (e.g. a name header) are skipped.
"""
function read_dat(path::AbstractString)
    coords = Point[]
    for line in eachline(path)
        parts = split(strip(line))
        length(parts) < 2 && continue
        x = tryparse(Float64, parts[1])
        y = tryparse(Float64, parts[2])
        (isnothing(x) || isnothing(y)) && continue
        push!(coords, (x, y))
    end
    return coords
end

"""
    write_svg(path, coords; title=basename(path))

Draw the airfoil `coords` as an SVG (see `data/NACA0012.svg`): profile, dashed
chord line, LE and TE markers, axis labels and point count.
"""
function write_svg(path::AbstractString, coords::Vector{Point}; title = basename(path))
    xs = first.(coords)
    ys = last.(coords)
    x_min, x_max = extrema(xs)
    y_min, y_max = extrema(ys)
    x_range = x_max - x_min
    y_range = y_max - y_min
    # 10 % padding
    x_min -= 0.1x_range
    x_max += 0.1x_range
    y_min -= 0.1y_range
    y_max += 0.1y_range

    svg_width = 800
    svg_height = 400
    if x_range / y_range > svg_width / svg_height
        scale = svg_width / (x_max - x_min)
        offset_x = 0.0
        offset_y = (svg_height - (y_max - y_min) * scale) / 2
    else
        scale = svg_height / (y_max - y_min)
        offset_x = (svg_width - (x_max - x_min) * scale) / 2
        offset_y = 0.0
    end
    to_svg(x, y) = (offset_x + (x - x_min) * scale, offset_y + (y_max - y) * scale)

    path_d = join(
        [@sprintf("%s %.2f %.2f", i == 1 ? "M" : "L", to_svg(x, y)...)
         for (i, (x, y)) in enumerate(coords)], " ") * " Z"
    te_svg = to_svg(coords[1]...)
    le_svg = to_svg(coords[argmin(xs)]...)

    open(path, "w") do io
        write(io, """<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg"
     viewBox="0 0 $svg_width $svg_height"
     width="100%" height="100%">

  <!-- Background -->
  <rect width="$svg_width" height="$svg_height" fill="#f8f9fa" rx="8"/>

  <!-- Title -->
  <text x="$svg_width" y="24" text-anchor="end"
        font-family="sans-serif" font-size="14" fill="#555">
    Airfoil: $title
  </text>

  <!-- Chord line (dashed) -->
  <line x1="$(te_svg[1])" y1="$(te_svg[2])"
        x2="$(le_svg[1])" y2="$(le_svg[2])"
        stroke="#aaa" stroke-width="1" stroke-dasharray="4,3"/>

  <!-- Airfoil profile -->
  <path d="$path_d"
        fill="rgba(66, 133, 244, 0.15)"
        stroke="#4285f4" stroke-width="2" stroke-linejoin="round"/>

  <!-- Leading edge marker -->
  <circle cx="$(le_svg[1])" cy="$(le_svg[2])" r="4" fill="#ea4335"/>
  <text x="$(le_svg[1] + 6)" y="$(le_svg[2] - 6)"
        font-family="sans-serif" font-size="11" fill="#ea4335">LE</text>

  <!-- Trailing edge marker -->
  <circle cx="$(te_svg[1])" cy="$(te_svg[2])" r="4" fill="#34a853"/>
  <text x="$(te_svg[1] + 6)" y="$(te_svg[2] - 6)"
        font-family="sans-serif" font-size="11" fill="#34a853">TE</text>

  <!-- Axis labels -->
  <text x="20" y="$(svg_height - 10)"
        font-family="sans-serif" font-size="11" fill="#888">
    x/c → (chord-wise)
  </text>
  <text x="20" y="20"
        font-family="sans-serif" font-size="11" fill="#888">
    y/c ↑ (thickness)
  </text>

  <!-- Point count -->
  <text x="$svg_width" y="$(svg_height - 10)" text-anchor="end"
        font-family="sans-serif" font-size="11" fill="#888">
    $(length(coords)) points
  </text>

</svg>
""")
    end
    return path
end
