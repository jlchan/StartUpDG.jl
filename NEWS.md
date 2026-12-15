# Changelog

StartUpDG.jl follows the interpretation of [semantic versioning (semver)](https://julialang.github.io/Pkg.jl/dev/compatibility/#Version-specifier-format-1) used in the Julia ecosystem. Recent changes will be documented in this file for human readability.

## Unreleased

#### Fixed

* Fixed the VTK node ordering of `Hex` and `Wedge` elements (`vtk_order`, `export_to_vtk`, `MeshData_to_vtk`). The VTK cells were inverted (negative volume), and for `Wedge` elements, the interior nodes of the quadrilateral faces were ordered incorrectly for degree 3 and higher, and the interior nodes of the triangular faces and of the cell for degree 6 and higher. Files written by earlier versions should be regenerated. Note that ParaView renders higher-order cells with a low "Nonlinear Subdivision Level" (default: 1) using triangles whose diagonals depend on the node ordering, such that the data may look different on opposite faces (e.g., zigzag patterns). This is a rendering artifact, which vanishes for higher subdivision levels (e.g., 4).
* `export_to_vtk` and `MeshData_to_vtk` with `equi_dist_nodes = false` now write valid VTK files when `rd.N != rd.Nplot`, e.g., for the default `Nplot = 10`. Previously, the VTK cells were built for the plotting nodes of degree `rd.Nplot` and referenced points that were not written ([#238](https://github.com/jlchan/StartUpDG.jl/pull/238)).
* `export_to_vtk` and `MeshData_to_vtk` now throw an `ArgumentError` for a `TensorProductWedge` with an `SBP` triangle and `equi_dist_nodes = false`, and for a `TensorProductWedge` with a line from SummationByPartsOperators.jl. Previously, they silently wrote invalid VTK files. These cases are not supported, see [#239](https://github.com/jlchan/StartUpDG.jl/issues/239). The existing error for `SBP` approximations on simplices with `equi_dist_nodes = false` is now also an `ArgumentError` ([#238](https://github.com/jlchan/StartUpDG.jl/pull/238)).

## Changes when updating to v1.6.1

#### Fixed

* Fixed the ordering of the plotting nodes of `Quad` elements with `Polynomial` approximations (including `Polynomial{Gauss}`): `rd.Vp` and `rd.rstp` were inconsistent, such that data and coordinates interpolated with `rd.Vp` were transposed relative to `rd.rstp`. This resulted in clockwise (inverted) `Quad` cells when exporting to VTK ([#236](https://github.com/jlchan/StartUpDG.jl/pull/236)).

## Changes when updating to v1.6.0

#### Added

* `RefElemData(Tri(), Polynomial(TensorProductCollapsedGauss()), N)` constructs a polynomial approximation on the reference triangle with tensor-product Legendre-Gauss quadrature in collapsed coordinates, following the operator construction proposed by [Montoya and Zingg (2024)](https://doi.org/10.1137/23M1573963). For this approximation, `hybridized_SBP_operators(rd)` returns sparse hybridized derivative matrices ([#235](https://github.com/jlchan/StartUpDG.jl/pull/235)), allowing for the number of two-point flux evaluations to be reduced for entropy-stable schemes on triangles.

#### Fixed

* 1D `MeshData` and `make_periodic` now accept `is_periodic = (true,)`, consistent with 2D and 3D. Previously, only `is_periodic = true` worked in 1D, and passing a tuple resulted in a `MethodError`.

## Changes when updating to v1.5.0

#### Added

* `TensorProductWedge` now supports all combinations of `Polynomial` and `SBP` triangles with `Polynomial`, `SBP`, or SummationByPartsOperators.jl lines. Previously, using an `SBP` triangle resulted in an error ([#217](https://github.com/jlchan/StartUpDG.jl/pull/217)).
* Added a package extension for [SummationByParts.jl](https://github.com/OptimalDesignLab/SummationByParts.jl) and a new `SummationByPartsDiagE{FaceNodeType}` SBP type. When SummationByParts.jl is loaded, `RefElemData(Tri(), SBP(SummationByPartsDiagE{LobattoFaceNodes}()), N)` (or with `LegendreFaceNodes`) constructs diagonal-E SBP operators from cubature rules generated on demand, with an optional `quadrature_degree` keyword argument (defaults to `2N-1`) ([#231](https://github.com/jlchan/StartUpDG.jl/pull/231)).
* Added support for SBP `RefElemData` on `Tet()` elements via `SummationByPartsDiagE{LobattoFaceNodes}`. `RefElemData(Tet(), SBP(), N)` now defaults to this type ([#231](https://github.com/jlchan/StartUpDG.jl/pull/231)).

#### Changed

* For `RefElemData` built from a `TensorProductWedge` (experimental), `rd.Fmask` is now a flat vector of node indices, consistent with other element types, instead of a tuple of per-face index vectors. For wedges built from `SBP` triangles and lines, `rd.Fmask` is ordered so that `rd.rf == rd.r[rd.Fmask]`. `rd.Vf` is now a sparse matrix ([#217](https://github.com/jlchan/StartUpDG.jl/pull/217)).
* `SBP{T}` now stores its type parameter as a field `data::T`, mirroring `Polynomial{T}`. Both `SBP{T}()` and `SBP(T())` construct an `SBP{T}`, so existing code (e.g., `SBP{Hicken}()`) is unaffected ([#231](https://github.com/jlchan/StartUpDG.jl/pull/231)).
* `inverse_trace_constant` for SBP types without tabulated constants now falls back to an eigenvalue computation ([#231](https://github.com/jlchan/StartUpDG.jl/pull/231)).
* The minimum supported Julia version is now 1.10. This matches the Julia requirement of the supported RecursiveArrayTools.jl versions (v3.8 and later), so StartUpDG.jl could not be installed on earlier Julia versions anyway.

#### Fixed

* Fixed a singular mass matrix in the subtriangulation used to construct `Subtriangulation` volume quadratures for cut-cell meshes with `N = 1` ([#232](https://github.com/jlchan/StartUpDG.jl/issues/232)). The quadrature on each subtriangle is now exact for degree `2N` polynomials or higher.

## Changes when updating to v1.4.1

#### Fixed

* Fixed an incorrect inverse mass matrix used in the projection operator for `Polynomial(TensorProductQuadrature(...))` approximations on quads and hexes. The 1D inverse mass matrix is now computed as `inv(M1D)` instead of `VDM_1D * VDM_1D'`.

## Changes when updating to v1.0.0

Most of the major changes are tracked in this [PR](https://github.com/jlchan/StartUpDG.jl/pull/160). Some descriptions of other changes are listed below. 

#### Added

* Generation of cut-cell meshes using `Subtriangulation` quadrature by default, which ensures positive quadrature weights. The old behavior is retained by specifying a `MomentFitting` quadrature type. 
* Added `subcell_limiting_operators`, which constructs multi-dimensional versions of subcell operators used in [Lin, Chan (2024)](https://doi.org/10.1016/j.jcp.2023.112677). These subcell operators are constructed from sparse operators returned by `sparse_low_order_SBP_operators(rd::RefElemData)`.

#### Changed

* `NamedArrayPartition` was moved to RecursiveArrayTools.jl. 
* The required Julia version was increased to v1.10. This was to make StartUpDG.jl compatibility with RecursiveArrayTools.jl v3.4+ (see above).
* Removed SimpleUnpack.jl as a dependency. Loading StartUpDG.jl will no longer reexport `@unpack`, since destructuring via `(; propertyname) = x` is supported natively in Julia 1.7 and up.
* Updated to NodesAndModes v1.0+, which changed the ordering of triangle nodes to make them consistent with tet node ordering. 
* We introduced a `MultidimensionalQuadrature` type. All `Polynomial` approximation types now utilize either `MultidimensionalQuadrature` or `TensorProductQuadrature` as a type parameter. The previous type parameter `DefaultPolynomialType` is now simply used to determine the default quadrature type parameter. Note that this is internal behavior and should not impact standard usage of StartUpDG.jl.
* Removed Requires.jl in favor of [package extensions](https://pkgdocs.julialang.org/v1/creating-packages/#Conditional-loading-of-code-in-packages-(Extensions)) for Plots.jl and SummationByPartsOperators.jl dependencies. 


## Changes when updating to v0.17

#### Added
* Added support for pyramid reference elements and meshes
* Introduced unified `read_Gmsh_2D(...)` functions 
* Specializations of `RefElemData` for `Polynomial(TensorProductQuadrature(quad_rule_1D))` approximation types
* Add docs on difference between StartUpDG.jl and Nodal DG Matlab codes

#### Changed
* removed `approximationType` as a property of `RefElemData` 
* Made `Base.show` output less verbose. 
* Deprecated CamlCase Gmsh read functions

## Changes when updating to v0.16

#### Added
* Add `Polynomial{Gauss}` type

#### Changed
* add type parameter to `Polynomial`
* Switch from `LittleDict` to `MultipleRefElemData` for hybrid meshes

## Changes when updating to v0.15

#### Added 

* the `NamedArrayPartition` array type, which is similar to `ComponentArrays` but with the storage structure of `ArrayPartition`. This is used for the storage of `MeshData` fields in hybrid and cut-cell meshes, and can be used for the storage of solutions compatible with the OrdinaryDiffEq.jl framework. 
* added precomputed differentiation, face interpolation, mass, and lifting matrices for `CutCellMesh` types. These are specified using `md = MeshData(...; precompute_operators=true)`, and are stored in `md.mesh_type.cut_cell_operators`. 

#### Changed

* The `MeshData` fields `VXYZ` and `EToV` have been moved into a `VertexMappedMesh` type. However, they can still be accessed as a property of `MeshData` (e.g., `md.VX` will still work). 
* Added a `CurvedMesh` type for `MeshData` constructed from modified nodal coordinates, e.g., using the constructor `MeshData(rd, md, xyz...)`. `CurvedMesh` stores the original mesh type as a field. Previously, there was no way to distinguish a curved `MeshData` from a non-curved one.
* Changes related to element types:
  * upstream change in NodesAndModes.jl: the abstract type `AbstractElemShape` is now parametrized by the dimension, e.g., `Line <: AbstractElemShape{1}`, `Tri <: AbstractElemShape{2}`. 
  * the spatial dimension `Dim` parameter in `MeshData` is now inferred from the element type through `elem <: AbstractElemShape{Dim}`
  * the `PhysicalFrame` type now has leading type parameter `PhysicalFrame{NDIMS} <: AbstractElemShape{NDIMS}`
* `PhysicalFrame`'s fields are now restricted to be type `SVector` only (instead of `Union{SVector, Tuple}`)

#### Removed 

* the `Nplot` field has been removed from `RefElemData`
* all usages of `ComponentArrays` have been replaced by `NamedArrayPartition`
* the deprecated `MeshData(md::MeshData, rd::RefElemData, xyz...)` constructor has been removed

#### Deprecated

* the constructor for `MeshData` with all fields as well as `VXYZ`, `EToV` as arguments has been deprecated and will be removed in the next breaking release. This would only be used when extending `MeshData`. The standard `MeshData` constructor involving `VXYZ`, `EToV`, and `rd::RefElemData` is unchanged. 
* the constructor for `RefElemData` with all fields as well as `Nplot` has been deprecated and will be removed in the next breaking release. This is only used if extending `RefElemData`. 

