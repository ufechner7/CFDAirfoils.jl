# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

# Create data/NACA0012.dat and data/NACA0012.svg, the profile of the first validation
# case of the CFD setup (docs/validation.md).
#
# Usage:
#   bin/run_julia examples/export_profiles.jl

using CFDAirfoils

for file in export_naca4("0012")
    println("Written: ", file)
end
