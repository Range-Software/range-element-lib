## Version 1.0.1

### Fixes

- Reconstructed meshes of models not aligned with the axes are refined again. Nodes of planar
  faces which lie off their plane by rounding errors are no longer covered by flat tetrahedra,
  which did not allow boundary edges to be split. Exact predicates are used for the initial
  tetrahedralization only when the coplanarity tolerance would merge nodes
- Added test `reconstructRotatedBox` to `tst_tetra_mesher`

---

## Version 1.0.0

First version of the library. It generates a 3D tetrahedral mesh of volumes enclosed by a
triangulated surface.

### Highlights

- **Constrained tetrahedral meshing** - input points, lines, surfaces and volumes keep
  their markers in the generated mesh
- **Quality and size control** - radius/edge ratio, dihedral angle, element volume and
  mesh sizes prescribed at nodes
- **Second order elements** - quadratic tetrahedra, triangles and edges
- **Progress and statistics** - progress of every phase and tables with mesh quality

### Features

#### Classes

- **RTetraMesher** generates the mesh: Delaunay tetrahedralization of input nodes, recovery
  of input edges and triangles, removal of tetrahedra outside of the domain and refinement
- **RTetraMeshData** holds the input (nodes, edges, triangles and tetrahedra of a mesh to be
  reconstructed) and the output of the generator, with markers of points, lines, surfaces
  and volumes
- **RTetraMeshOptions** sets quality mesh, maximum radius/edge ratio, minimum dihedral
  angle, maximum element volume, use of mesh sizes prescribed at nodes, tolerance of
  coplanarity and a limit of added nodes
- **RGeometricPredicates** provides exact orientation and in-sphere tests
- **RTetraMesh**, **RDelaunayTetrahedralizer**, **RBoundaryRecovery** and
  **RTetraMeshRefiner** are the steps of mesh generation, which can be used on their own

#### Geometry

- Volumes separated by interfaces and volumes nested in each other are meshed as separate
  regions
- Points and lines are kept. Lines are split where nodes are added on them
- An existing mesh can be reconstructed. Its volumes keep their markers, and their
  interfaces are kept also if there are no triangles on them
- Triangles lying in one plane are treated as one facet, so the generator is not bound to
  the input triangulation of flat faces
- Boundary recovery can adopt the triangulation of a planar patch from the tetrahedral mesh
  before adding nodes, if its boundary, constrained edges, nodes and marker are preserved

#### Elements and mesh size

- Second order elements can be generated: 10-node tetrahedra, 6-node triangles and 3-node
  edges with a shared node in the middle of each straight edge
- Mesh size can be prescribed at input nodes, and is interpolated to added nodes

#### Progress and log

- Every phase reports its text through `RProgress`. Refinement scans and optimization sweeps
  show percentages, other work pulses with work counts. Progress and log indentation are
  finalized also when an exception is thrown
- Delaunay repair and quality sweeps share one progress bar per repair, and the log has one
  summary line per stage
- Verbose output has tables with input and output counts, volume and edge length ranges,
  aspect ratios, face angles and dihedral angles:
  - aspect ratio is the longest edge divided by the shortest altitude of a tetrahedron
  - second order meshes are measured from their corner nodes
  - invalid cells are counted and left out of quality ranges and histograms
- Only the fact that mesh quality targets are not met is logged as a warning. Numbers of
  elements failing each target follow as information
- Boundary recovery errors state why a split was rejected, with the face or edge, its nodes,
  marker, coordinates and the minimum split length. Recovery failures are distinguished from
  detected surface intersections
