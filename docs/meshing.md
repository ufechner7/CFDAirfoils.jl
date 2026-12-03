# Mesh generation

The 2D CFD meshes for the airfoil simulations with
[XCALibre.jl](https://github.com/mberto79/XCALibre.jl) are made with
[Gmsh](https://gmsh.info), through its Julia package
[Gmsh.jl](https://github.com/JuliaFEM/Gmsh.jl), which calls the Gmsh API directly. The
code is the function `airfoil_mesh` in [`cfd/mesh.jl`](../cfd/mesh.jl).

## Usage

```julia
include("cfd/mesh.jl")

# NACA0012 for validation, or any profile in Selig .dat order (e.g. read_dat(...))
coords = naca4("0012")
set = MeshSettings(first_layer = 5e-6, bl_ratio = 1.2, wake_ymax = 1.0)
unv, stats = airfoil_mesh(coords, "naca0012_a0.unv"; alpha = 0.0, set = set)
# stats = (nodes = ..., quads = ..., triangles = ...); gui = true opens the Gmsh GUI
```

The chord of the mesh is 1 m. The Reynolds number of the real kite is set by the
inflow velocity in `cfd/solve.jl` (see `FlowSettings`).

## How the mesh is built

1. **Geometry.** The foil is drawn with splines through the profile points. A point whose
   direction change is larger than `corner_angle` is a corner, and the splines are
   split there, so sharp corners stay sharp. Corners are the trailing edge and, for
   kite profiles, e.g. the junction of the leading-edge tube and the canopy.
2. **Domain.** The foil lies in a rectangle. The inlet, top and bottom are `far` chords
   from the quarter chord and the outlet is `wake` chords downstream. The boundary
   patches are `inlet`, `outlet`, `top`, `bottom` and `foil`.
3. **Boundary layer.** Gmsh's `BoundaryLayer` field builds stretched quad cells along
   the foil, starting with a first cell of height `first_layer` and growing by
   `bl_ratio` per layer up to a total thickness of `bl_thickness`. A fan of cells is
   placed around the trailing edge.
4. **Triangles.** The rest of the domain is filled with triangles by the
   Frontal-Delaunay algorithm (`Mesh.Algorithm = 6`). Size fields control the cell
   sizes. The smallest of these sizes applies at each point:
   - `Threshold` on the distance to the foil: `h_foil` up to 0.05 chord from the foil,
     growing to `h_far` at half the domain size;
   - `Box` for the wake: 0.02 chord between x = 0.9 and 3 chords, y from `wake_ymin` to
     `wake_ymax`;
   - optional near-wall refinement: `h_near` up to `d_near` from the foil.
5. **Export.** XCALibre reads 2D meshes only as UNV files in the layout that SALOME
   writes, so the mesh is exported by our own `write_unv`. The file contains the nodes
   (dataset 2411), the elements (dataset 2412, first the boundary edges, then the
   cells, numbered sequentially) and the boundary groups (dataset 2467).

## Angle of attack

There are two ways to set the angle of attack:

- `airfoil_mesh(...; alpha)` rotates the foil by −α about the quarter chord, and
  the inflow is along +x. This needs a new mesh for every angle.
- Mesh the foil at α = 0 and use `solve_airfoil(...; alpha, init)`, which rotates the
  inflow. One mesh serves all angles, and each angle can start from the solution of
  the previous one. This is needed above α ≈ 10°. Started from uniform flow,
  the solver converges to a wrong solution there, with the flow wrapping around the
  trailing edge and negative lift. Widen the wake box upwards for this (`wake_ymax`).
  The wake rises by about 2.1 tan α at x = 3 chords.

## Settings (`MeshSettings`)

| Setting | Default | Meaning |
| --- | --- | --- |
| `far` | 20 | distance of inlet, top and bottom from the quarter chord, in chords |
| `wake` | 30 | distance of the outlet from the quarter chord, in chords |
| `h_far` | 1.5 | cell size at the outer boundary |
| `h_foil` | 0.008 | cell size along the foil |
| `h_te` | 0.002 | cell size at the trailing edge and other corners |
| `first_layer` | 1e-3 | height of the first boundary-layer cell |
| `bl_ratio` | 1.2 | growth ratio of the boundary-layer cells |
| `bl_thickness` | 0.005 | total thickness of the quad boundary layer |
| `corner_angle` | 20° | direction change above which a point is a corner |
| `h_near` | 0.008 | cell size near the foil (default: no extra refinement) |
| `d_near` | 0.03 | distance from the foil within which `h_near` is used |
| `wake_ymin`, `wake_ymax` | −0.3, 0.3 | y range of the refined wake box |

The default `first_layer = 1e-3` is for wall functions (y+ ≈ 30–100). For a resolved
wall (y+ ≈ 1, needed for separated flow) use `first_layer = 5e-6`.

## Known limits

- The boundary layer can't be thicker than about 5 mm on profiles with a thin skin.
  With a thicker layer Gmsh failed with "Edge not recovered" at a 2 mm thin
  single-skin trailing part. For a closed profile such as the NACA0012 a thicker layer
  may work; this has not been tested.
- A finer near-wall mesh (3 mm triangles up to 3 cm, 4 mm cells along the foil) did
  not converge with XCALibre at α = 10°. The flow separated and the solution kept
  changing. Only the coarser mesh (8 mm triangles near the wall) converges. On that
  mesh the lift is 2–3 % low and the pressure drag is 2–3× too high for NACA0012. See
  [validation.md](validation.md) for the details.
- The UNV export has only been tested with XCALibre 0.7.
