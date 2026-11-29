"""
    struct RefElemData

RefElemData: contains info (interpolation points, volume/face quadrature, operators)
for a high order nodal basis on a given reference element. 

Example:
```julia
N = 3
rd = RefElemData(Tri(), N)
(; r, s ) = rd
```
"""
struct RefElemData{Dim, ElemShape <: AbstractElementShape{Dim}, ApproximationType,
                   NT, FV, RST, RSTP, RSTQ, RSTF, NRSTJ, FMASK, TVDM,
                   VQ, VF, MM, P, D, L, VP, V1Type, WQ, WF, NP}
    element_type::ElemShape
    approximation_type::ApproximationType # Polynomial / SBP{...}

    N::NT               # polynomial degree of accuracy
    fv::FV               # list of vertices defining faces, e.g., ([1,2],[2,3],[3,1]) for a triangle
    V1::V1Type           # low order interpolation matrix

    rst::RST             # interpolation node coordinates
    VDM::TVDM            # generalized Vandermonde matrix
    Fmask::FMASK         # indices of face nodes

    rstp::RSTP           # plotting nodes
    Vp::VP               # interpolation matrix to plotting nodes

    # volume quadrature 
    rstq::RSTQ
    wq::WQ
    Vq::VQ               # quad interp mat

    # face quadrature 
    rstf::RSTF
    wf::WF               # quad weights
    Vf::VF               # face quad interp mat
    nrstJ::NRSTJ         # reference normals, quad weights

    M::MM                # mass matrix
    Pq::P                # L2 projection matrix

    # Nodal DG operators
    Drst::D              # differentiation operators
    LIFT::L              # lift matrix
    Nplot::NP            # polynomial degree for plotting nodes
end

# need this to use @set outside of StartUpDG
function ConstructionBase.setproperties(rd::RefElemData, patch::NamedTuple)
    fields = (haskey(patch, symbol) ? getproperty(patch, symbol) : getproperty(rd, symbol) for symbol in fieldnames(typeof(rd)))
    return RefElemData(fields...)
end

function ConstructionBase.getproperties(rd::RefElemData)
    (; element_type = rd.element_type, approximation_type = rd.approximation_type, N = rd.N,
     fv = rd.fv, V1 = rd.V1,
     rst = rd.rst, VDM = rd.VDM, Fmask = rd.Fmask, rstp = rd.rstp, Vp = rd.Vp,
     rstq = rd.rstq, wq = rd.wq, Vq = rd.Vq, rstf = rd.rstf, wf = rd.wf, Vf = rd.Vf,
     nrstJ = rd.nrstJ,
     M = rd.M, Pq = rd.Pq, Drst = rd.Drst, LIFT = rd.LIFT)
end

_propertynames(::Type{RefElemData}, private::Bool = false) = (:num_faces, :Np, :Nq, :Nfq)
function Base.propertynames(x::RefElemData{1}, private::Bool = false)
    return (fieldnames(RefElemData)..., _propertynames(RefElemData)...,
            :r, :rq, :rf, :rp, :nrJ, :Dr)
end
function Base.propertynames(x::RefElemData{2}, private::Bool = false)
    return (fieldnames(RefElemData)..., _propertynames(RefElemData)...,
            :r, :s, :rq, :sq, :rf, :sf, :rp, :sp, :nrJ, :nsJ, :Dr, :Ds)
end
function Base.propertynames(x::RefElemData{3}, private::Bool = false)
    return (fieldnames(RefElemData)..., _propertynames(RefElemData)...,
            :r, :s, :t, :rq, :sq, :tq, :rf, :sf, :tf,
            :rp, :sp, :tp, :nrJ, :nsJ, :ntJ, :Dr, :Ds, :Dt)
end

# convenience unpacking routines
function Base.getproperty(x::RefElemData, s::Symbol)
    if s == :r
        return getfield(x, :rst)[1]
    elseif s == :s
        return getfield(x, :rst)[2]
    elseif s == :t
        return getfield(x, :rst)[3]

    elseif s == :rq
        return getfield(x, :rstq)[1]
    elseif s == :sq
        return getfield(x, :rstq)[2]
    elseif s == :tq
        return getfield(x, :rstq)[3]

    elseif s == :rf
        return getfield(x, :rstf)[1]
    elseif s == :sf
        return getfield(x, :rstf)[2]
    elseif s == :tf
        return getfield(x, :rstf)[3]

    elseif s == :rp
        return getfield(x, :rstp)[1]
    elseif s == :sp
        return getfield(x, :rstp)[2]
    elseif s == :tp
        return getfield(x, :rstp)[3]

    elseif s == :nrJ
        return getfield(x, :nrstJ)[1]
    elseif s == :nsJ
        return getfield(x, :nrstJ)[2]
    elseif s == :ntJ
        return getfield(x, :nrstJ)[3]

    elseif s == :Dr
        return getfield(x, :Drst)[1]
    elseif s == :Ds
        return getfield(x, :Drst)[2]
    elseif s == :Dt
        return getfield(x, :Drst)[3]

    elseif s == :Nfaces || s == :num_faces
        return num_faces(getfield(x, :element_type))
    elseif s == :Np
        return length(getfield(x, :rst)[1])
    elseif s == :Nq
        return length(getfield(x, :rstq)[1])
    elseif s == :Nfq
        return length(getfield(x, :rstf)[1])
    else
        return getfield(x, s)
    end
end

"""
    RefElemData(elem; N, kwargs...)
    RefElemData(elem, approx_type; N, kwargs...)

Keyword argument constructor for RefElemData (to "label" `N` via `rd = RefElemData(Line(), N=3)`)
"""
RefElemData(elem; N, kwargs...) = RefElemData(elem, N; kwargs...)
RefElemData(elem, approx_type; N, kwargs...) = RefElemData(elem, approx_type, N; kwargs...)

# default to Polynomial-type RefElemData
RefElemData(elem, N::Int; kwargs...) = RefElemData(elem, Polynomial(), N; kwargs...)

@inline Base.ndims(rd::RefElemData) = Base.ndims(rd.element_type)
@inline Base.ndims(::Line) = 1
@inline Base.ndims(::Union{Tri, Quad}) = 2
@inline Base.ndims(::Union{Tet, Hex}) = 3

@inline num_vertices(rd::RefElemData) = num_vertices(rd.element_type)
@inline num_vertices(::Line) = 2
@inline num_vertices(::Tri) = 3
@inline num_vertices(::Union{Quad, Tet}) = 4
@inline num_vertices(::Hex) = 8
@inline num_vertices(::Wedge) = 6
@inline num_vertices(::Pyr) = 5

@inline num_faces(rd::RefElemData) = num_faces(rd.element_type)
@inline num_faces(::Line) = 2
@inline num_faces(::Tri) = 3
@inline num_faces(::Union{Quad, Tet}) = 4
@inline num_faces(::Union{Wedge, Pyr}) = 5
@inline num_faces(::Hex) = 6

@inline face_type(rd::RefElemData) = face_type(rd.element_type)
@inline face_type(rd::RefElemData, id) = face_type(rd.element_type, id)
@inline face_type(::Union{Tri, Quad}) = Line()
@inline face_type(::Hex) = Quad()
@inline face_type(::Tet) = Tri()

# generic fallback 
@inline face_type(elem::AbstractElementShape, id) = face_type(elem)

# Wedges have different types of faces depending on the face. 
# We define the first three faces to be quadrilaterals and the 
# last two faces to be triangles.
@inline face_type(::Wedge, id) = (id <= 3) ? Quad() : Tri()

# Pyramids have different types of faces depending on the face. 
# We define the first four faces to be triangles and the 
# last face to be the quadrilateral face. 
@inline face_type(::Pyr, id) = (id <= 4) ? Tri() : Quad()

# ====================================================
#          RefElemData approximation types
# ====================================================

"""
    Polynomial{T}

Represents polynomial approximation types (as opposed to finite differences). 
By default, `Polynomial()` constructs a `Polynomial{StartUpDG.DefaultPolynomialType}`.
Specifying a type parameters allows for dispatch on additional structure within a
polynomial approximation (e.g., collocation, tensor product quadrature, etc). 
"""
struct Polynomial{T}
    data::T
end

struct DefaultPolynomialType end
Polynomial() = Polynomial{DefaultPolynomialType}(DefaultPolynomialType())

# this constructor enables us to construct a `Polynomial` type via
# Polynomial{TensorProductQuadrature}() or Polynomial{MultidimensionalQuadrature}().  
Polynomial{T}() where {T} = Polynomial(T())

"""
    MultidimensionalQuadrature

A type parameter for `Polynomial` indicating that the quadrature 
has no specific structure. Example usage: 
```julia
# these are both equivalent
approximation_type = Polynomial{MultidimensionalQuadrature}() 
approximation_type = Polynomial(MultidimensionalQuadrature())
```
"""
struct MultidimensionalQuadrature end

"""
    TensorProductQuadrature{T}

A type parameter to `Polynomial` indicating that the quadrature has a tensor 
product structure. Example usage: 
```julia
# these are both equivalent
approximation_type = Polynomial{TensorProductQuadrature}(gauss_quad(0, 0, 1)) 
approximation_type = Polynomial(TensorProductQuadrature(gauss_quad(0, 0, 1)))
```
"""
struct TensorProductQuadrature{T}
    quad_rule_1D::T  # 1D quadrature nodes and weights (rq, wq)
end

TensorProductQuadrature(args...) = TensorProductQuadrature(args)
Polynomial{TensorProductQuadrature}(args) = Polynomial(TensorProductQuadrature(args))

"""
    TensorProductGaussCollocation

Polynomial{TensorProductGaussCollocation} type indicates a tensor product 
# (N+1)-point Gauss quadrature on tensor product elements. 
"""
struct TensorProductGaussCollocation end
const Gauss = TensorProductGaussCollocation

"""
    TensorProductCollapsedGauss

Polynomial approximation on triangles with tensor-product Legendre-Gauss quadrature in
collapsed coordinates, using sparse SBP operators following the construction of
[Montoya and Zingg (2024)](https://doi.org/10.1137/23M1573963). The operators in `rd.approximation_type.data` act as follows:

- `Qr` and `Qs` map function values at the volume quadrature nodes `(rd.rq, rd.sq)` to
  approximate `r` and `s` partial derivatives, respectively, at the same nodes, weighted
  by `rd.wq`.
- `R` maps values at `(rd.rq, rd.sq)` to values at `(rd.rf, rd.sf)`.
- `V` maps modal expansion coefficients to values at `(rd.rq, rd.sq)`.
"""
struct TensorProductCollapsedGauss{QrType, QsType, RType, VType}
    Qr::QrType
    Qs::QsType
    R::RType
    V::VType
end

# Allow construction without building the operators first
function TensorProductCollapsedGauss()
    TensorProductCollapsedGauss(nothing, nothing, nothing, nothing)
end

# ========= SBP approximation types ============

struct DefaultSBPType end

# line/quad/hex nodes
struct TensorProductLobatto end

# triangle node types
struct Hicken end
struct Kubatko{FaceNodeType} end

# face node types for Kubatko nodes
struct LegendreFaceNodes end
struct LobattoFaceNodes end

"""
    SummationByPartsDiagE{FaceNodeType}(; quadrature_degree = nothing)

Diagonal-E SBP nodes generated on demand by
[SummationByParts.jl](https://github.com/OptimalDesignLab/SummationByParts.jl). Using this type
requires loading SummationByParts.jl first (e.g., `using SummationByParts`).

`FaceNodeType` is either `LobattoFaceNodes` (face nodes include the vertices) or `LegendreFaceNodes`
(face nodes are interior to each face). Only `LobattoFaceNodes` is supported on `Tet()` elements.

`quadrature_degree` is the degree of exactness of the volume cubature rule. If `nothing`, it
defaults to `2N-1`.

Example:
```julia
using StartUpDG, SummationByParts
rd = RefElemData(Tri(), SBP(SummationByPartsDiagE{LobattoFaceNodes}()), N)
rd = RefElemData(Tri(), SBP(SummationByPartsDiagE{LegendreFaceNodes}(quadrature_degree = 2N)), N)
rd = RefElemData(Tet(), SBP(SummationByPartsDiagE{LobattoFaceNodes}()), N)
```
"""
Base.@kwdef struct SummationByPartsDiagE{FaceNodeType}
    quadrature_degree::Union{Int, Nothing} = nothing # `nothing` defaults to 2N-1 at construction
end

"""
    SBP{Type}

Represents multidimensional summation-by-parts (SBP) finite difference approximation types
with diagonal norm and diagonal boundary (E) operators. The type parameter `Type` determines
the SBP nodes used (e.g., `TensorProductLobatto`, `Hicken`, `Kubatko{LobattoFaceNodes}`,
`Kubatko{LegendreFaceNodes}`, or `SummationByPartsDiagE{...}`).

By default, `SBP()` constructs an `SBP{StartUpDG.DefaultSBPType}`, which dispatches to an
element-dependent default. Both `SBP{Type}()` and `SBP(Type())` construct an `SBP{Type}`.
"""
struct SBP{Type}
    data::Type
end

SBP() = SBP(DefaultSBPType()) # no-parameter default

# this constructor enables us to construct an `SBP` type via `SBP{Hicken}()`,
# `SBP{Kubatko{LobattoFaceNodes}}()`, etc.
SBP{T}() where {T} = SBP(T())

# sets default to TensorProductLobatto on Quads
function RefElemData(elem::AbstractTensorProductElement, approxT::SBP{DefaultSBPType}, N;
                     kwargs...)
    RefElemData(elem, SBP{TensorProductLobatto}(), N; kwargs...)
end

# sets default to Kubatko{LobattoFaceNodes} on Tris
function RefElemData(elem::Tri, approxT::SBP{DefaultSBPType}, N; kwargs...)
    RefElemData(elem, SBP{Kubatko{LobattoFaceNodes}}(), N; kwargs...)
end

# sets default to SummationByPartsDiagE{LobattoFaceNodes} on Tets
function RefElemData(elem::Tet, approxT::SBP{DefaultSBPType}, N; kwargs...)
    RefElemData(elem, SBP(SummationByPartsDiagE{LobattoFaceNodes}()), N; kwargs...)
end

# ====================================
#              Printing 
# ====================================

function Base.show(io::IO, ::MIME"text/plain", rd::RefElemData)
    @nospecialize rd
    print(io,
          "RefElemData for a degree $(rd.N) $(_short_typeof(rd.approximation_type)) " *
          "approximation on a $(_short_typeof(rd.element_type)) element.")
end

function Base.show(io::IO, rd::RefElemData)
    @nospecialize basis # reduce precompilation time
    print(io,
          "RefElemData{N=$(rd.N), $(_short_typeof(rd.approximation_type)), $(_short_typeof(rd.element_type))}.")
end

_short_typeof(x) = typeof(x)

_short_typeof(approx_type::Wedge) = "Wedge"
_short_typeof(approx_type::Pyr) = "Pyr"

# _short_typeof(approx_type::Polynomial{<:DefaultPolynomialType}) = "Polynomial"
_short_typeof(approx_type::Polynomial{<:MultidimensionalQuadrature}) = "Polynomial"
function _short_typeof(approx_type::Polynomial{<:TensorProductGaussCollocation})
    "Polynomial{Gauss}"
end
function _short_typeof(::Polynomial{<:TensorProductCollapsedGauss})
    "Polynomial{TensorProductCollapsedGauss}"
end

function _short_typeof(approx_type::Polynomial{<:TensorProductQuadrature})
    "Polynomial{TensorProductQuadrature}"
end
