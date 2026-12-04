# CFDAirfoils

Aerodynamic polars of airfoils from 2D RANS CFD with
[XCALibre.jl](https://github.com/mberto79/XCALibre.jl), meshed with
[Gmsh](https://gmsh.info), and their validation against wind-tunnel data.

Validation cases:

- **NACA0012** against the measurements of Ladson (NASA TM-4074): done, see
  [docs/validation.md](docs/validation.md).
- **LEI kite profile** (leading-edge-inflatable kite, TU Delft): planned, see
  [Plan.md](Plan.md).

## Installation

You need a `bash` terminal and [juliaup](https://github.com/JuliaLang/juliaup). Julia 1.13
is supported. The software was developed and tested on Linux.

Check out from git:

```bash
cd repos # any folder of your choice, without spaces in the folder name
git clone https://github.com/ufechner7/CFDAirfoils.jl
cd CFDAirfoils.jl
```

Install the tested package versions:

```bash
bin/install -i
```

`bin/install -i` is the interactive installation. It installs or selects Julia 1.13 with
juliaup, offers to add the alias `jl` for `bin/run_julia` to your `.bashrc`, and offers to
install Revise and to run the tests. Developers who only need a consistent state after a
checkout or a branch switch run `bin/install` without options, which never asks.

The installation precompiles three environments, which takes a few minutes the first time:

| Environment | Folder | Used for |
| --- | --- | --- |
| main | `.` | the package: NACA profiles, `.dat` and `.svg` files |
| examples | `examples/` | plotting with GLMakie |
| cfd | `cfd/` | the CFD simulations with XCALibre and Gmsh |

All environments share one manifest per Julia version (a Julia workspace).
`Manifest-v1.13.toml.default` holds the tested package versions. Maintainers update it with
`bin/update_default_manifests`, which only commits a new default if the tests pass.

## Running the examples

Start Julia with the provided script (or with the alias `jl`):

```bash
bin/run_julia
```

It loads Revise (if installed) and CFDAirfoils, and uses all CPU threads (`-t auto`). At
the Julia prompt, open the menu with the examples:

```julia
menu()
```

Each example can also be run directly from the terminal:

| Example | Command | Duration |
| --- | --- | --- |
| Show the NACA0012 profile with GLMakie | `bin/run_julia examples/plot_profiles.jl` | seconds |
| Flow around the NACA0012 (velocity, streamlines, Cp) from the CFD validation | `bin/run_julia examples/plot_flow.jl 20` | seconds |
| Cl, Cd and Cm of the NACA0012: CFD validation vs. experiment (Ladson) | `bin/run_julia examples/plot_validation.jl` | seconds |
| Create `data/NACA0012.{dat,svg}` | `bin/run_julia examples/export_profiles.jl` | seconds |
| CFD polar of the NACA0012 | `bin/run_julia --project=cfd examples/cfd_polars.jl` | about 2 h |

`plot_profiles.jl` and `cfd_polars.jl` also accept the name of any profile in `data/`
(e.g. `NACA0012` for `data/NACA0012.dat`); `plot_profiles.jl` also accepts the path of
any Selig `.dat` file. `plot_flow.jl <α> [name]` shows a converged CFD solution (default:
NACA0012 at α = 15°). It reads the VTK files of the validation chain in
`output/naca0012_chain/` (α = 10 … 20°) and, for other angles or profiles, those written
by `cfd_polars.jl` in `output/<name>_vtk/`; both exist only on the machine that ran the
CFD.

The CFD polar takes about 10 minutes per angle of attack with 16 threads; each profile is
computed from α = −5° to 20° in steps of 2.5°. The results are written to `output/`, which
git ignores:

- `output/<name>_polar.csv`: the columns `alpha,cl,cd,cm` (the format that
  [VortexStepMethod.jl](https://github.com/OpenSourceAWE/VortexStepMethod.jl) reads)
- `output/<name>_polar_log.csv`: the residuals, iterations and run times
- `output/<name>_vtk/<name>_a<α>.vtk`: the flow field (U, p, k, ω, ν_t) of each angle at
  the last iteration, e.g. `output/NACA0012_vtk/NACA0012_a10.0.vtk`, as ASCII VTK files
  that ParaView can open and `plot_flow.jl` can show

The CSV files are rewritten after every angle, and each VTK file is written as soon as
its angle is finished, so partial results can be inspected while the chain is running. On a laptop, disable
automatic suspend during long runs.

## Validation

The CFD setup is validated on the NACA0012 against the wind-tunnel data of Ladson
(NASA TM-4074, Re = 6e6; CFD at Re = 5e6). The figure compares Cl, Cd and Cm of CFD and experiment over the
angle of attack. Details, the flow fields and the assessment are in
[docs/validation.md](docs/validation.md).

![NACA0012 polars, CFD and experiment](docs/images/naca0012_polars.png)

## Tests

Start Julia with `bin/run_julia`, then run at the Julia prompt:

```julia
using Pkg; Pkg.test()
```

The tests cover the profile generation and the file formats; they do not run the CFD
code.

## Documentation

- [docs/meshing.md](docs/meshing.md): how the CFD meshes are made with Gmsh
- [docs/validation.md](docs/validation.md): validation of the CFD setup on the NACA0012
- [Plan.md](Plan.md): the work plan and the status of each step
