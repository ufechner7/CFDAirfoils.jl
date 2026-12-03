# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: MIT

# Menu with the examples of CFDAirfoils. bin/run_julia defines the function menu(),
# which includes this file.
#
# The plotting examples activate the examples environment (GLMakie). The CFD example
# activates the cfd environment (XCALibre, Gmsh) and runs for about 2 h (about 10 min per
# angle, 11 angles); the polar is written to output/.

using REPL.TerminalMenus

examples = [("plot_profiles", "empty!(ARGS); include(\"plot_profiles.jl\")",
             "Show the NACA0012 profile with GLMakie"),
            ("plot_flow", "empty!(ARGS); include(\"plot_flow.jl\")",
             "Flow around the NACA0012 at 15° from the CFD validation (needs output/)"),
            ("plot_validation", "empty!(ARGS); include(\"plot_validation.jl\")",
             "Cl, Cd and Cm of the NACA0012: CFD validation vs. experiment"),
            ("export_profiles", "include(\"export_profiles.jl\")",
             "Create data/NACA0012.dat and data/NACA0012.svg"),
            ("cfd_polars", "empty!(ARGS); include(\"cfd_polars.jl\")",
             "CFD polar of the NACA0012 (about 2 h)")]

name_width = maximum(length(name) for (name, _, _) in examples)
options = [rpad(name, name_width) * "  " * descr for (name, _, descr) in examples]
push!(options, "quit")

function run_menu()
    active = true
    while active
        menu = RadioMenu(options, pagesize=8)
        choice = request("\nChoose function to execute or `q` to quit: ", menu)

        if choice != -1 && choice != length(options)
            eval(Meta.parse(examples[choice][2]))
        else
            println("Left menu. Press <ctrl><d> to quit Julia!")
            active = false
        end
    end
end
run_menu()
