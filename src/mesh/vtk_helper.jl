"""
    n_verts_between(n, from, to, dim)

Compute the coordinates of n equally distributed points between the points
given by `from` and `to`. `dim` is the dimension of `from` and `to`. 
Inspired by: https://github.com/ju-kreber/paraview-scripts/blob/master/node_ordering.py
"""
function n_verts_between(n, from, to)
    if n <= 0
        return
    end
    dim = length(from)
    @assert length(from) == length(to)
    edge_verts = [LinRange(from[i], to[i], n + 2)[2:(1 + n)] for i in 1:dim]
    return edge_verts
end

"""
    triangle_interior_ij_order(corner_verts, order)

Compute the coordinates of the interior nodes of a triangle of order `order` defined by the
three vertices given as columns of `corner_verts`. The nodes are ordered along the edge from
the first to the second vertex (fastest index `i`) and then along the edge from the first to the
third vertex (index `j`). This is the order which VTK uses for the interior nodes of the
triangular faces and the volume of a `VTK_LAGRANGE_WEDGE`, see `triangleDOFOffset` and
`vtkHigherOrderWedge::PointIndexFromIJK` in
[vtkHigherOrderWedge.cxx](https://gitlab.kitware.com/vtk/vtk/-/blob/v9.3.0/Common/DataModel/vtkHigherOrderWedge.cxx#L683).
In contrast to sorting the nodes by their coordinates, this is not affected by round-off
errors.
"""
function triangle_interior_ij_order(corner_verts, order)
    e_i = (corner_verts[:, 2] - corner_verts[:, 1]) ./ order
    e_j = (corner_verts[:, 3] - corner_verts[:, 1]) ./ order
    coords = Matrix{Float64}(undef, size(corner_verts, 1), 0)
    for j in 1:(order - 2), i in 1:(order - 1 - j)
        coords = hcat(coords, corner_verts[:, 1] + i * e_i + j * e_j)
    end
    return coords
end

"""
    triangle_vtk_order(corner_verts, order, dim, skip = false)

Compute the coordinates of a `VTK_LAGRANGE_TRIANGLE` of a triangle or order `order` 
defined by the coordinates of the vertices given in `corner_verts`. `dim` is the
dimension of the coordinates given. If `skip` is set to true, the coordinates
of the vertex- and edge-points aren't computed, which can be used to compute
points of a `VTK_LAGRANGE_TRIANGLE`
Inspired by: https://github.com/ju-kreber/paraview-scripts/blob/master/node_ordering.py
"""
function triangle_vtk_order(corner_verts, order, dim, skip = false)
    @assert order>=0 "`order` must be non-negative."

    if order == 0 # For recursion
        # convert to Matrix for type stability
        return reshape(corner_verts[:, 1], size(corner_verts, 1), 1)
    end

    #Corner vertices
    coords = Matrix{Float64}(undef, dim, 0)
    if skip == false
        coords = corner_verts
    end
    #edge vertices
    num_nodes_on_edge = order - 1
    # edges in vtk-order
    vtk_edges = SVector((1, 2), (2, 3), (3, 1))
    for (frm, to) in vtk_edges
        if skip == false
            tmp = n_verts_between(num_nodes_on_edge, corner_verts[:, frm],
                                  corner_verts[:, to])
            tmp_vec = Vector{Float64}(undef, dim)
            for i in 1:num_nodes_on_edge
                for j in 1:dim
                    tmp_vec[j] = tmp[j][i]
                end
                coords = hcat(coords, tmp_vec)
            end
        end
    end
    if order == 2
        return coords
    end
    #faces
    e_x = (corner_verts[:, 2] .- corner_verts[:, 1]) ./ order
    e_y = (corner_verts[:, 3] .- corner_verts[:, 1]) ./ order
    inc = [(e_x + e_y) (-2 * e_x + e_y) (e_x - 2 * e_y)]
    if order >= 3
        coords = hcat(coords,
                      triangle_vtk_order(corner_verts .+ inc, order - 3, dim, false))
    end
    return coords
end

"""
    quad_vtk_order(corner_verts, order, dim, skip = false)

Compute the coordinates of a VTK_LAGRANGE_QUAD of a quad of order `order`
defined by the coordinates of the vertices given in `corner_verts`. `dim` is the
dimension of the coordinates given. If `skip` is set to true, the coordinates
of the vertex- and edge-points aren't computed, which can be used to compute
points of a `VTK_LAGRANGE_QUAD`
Inspired by: https://github.com/ju-kreber/paraview-scripts/blob/master/node_ordering.py
"""
function quad_vtk_order(corner_verts, order, dim, skip = false)
    @assert order>=0 "`order` must be non-negative."

    coords = Matrix{Float64}(undef, dim, 0)
    if skip == false
        coords = copy(corner_verts)
    end
    num_nodes_on_edge = order - 1
    edges = SVector((1, 2), (2, 3), (4, 3), (1, 4))
    for (frm, to) in edges
        if skip == false
            tmp = n_verts_between(num_nodes_on_edge, corner_verts[:, frm],
                                  corner_verts[:, to])
            tmp_vec = Vector{Float64}(undef, dim)
            for i in 1:num_nodes_on_edge
                for j in 1:dim
                    tmp_vec[j] = tmp[j][i]
                end
                coords = hcat(coords, tmp_vec)
            end
        end
    end
    e_x = (corner_verts[:, 2] .- corner_verts[:, 1]) ./ order
    e_y = (corner_verts[:, 4] .- corner_verts[:, 1]) ./ order
    pos_y = copy(corner_verts[:, 1])
    for i in 1:num_nodes_on_edge
        pos_y = pos_y .+ e_y
        pos_yx = pos_y
        for j in 1:num_nodes_on_edge
            pos_yx = pos_yx .+ e_x
            coords = hcat(coords, pos_yx)
        end
    end
    return coords
end

"""
    hex_vtk_order(corner_verts, order, dim, skip = false)

Compute the coordinates of a VTK_LAGRANGE_HEXAHEDRON of a hex of order `order`
defined by the coordinates of the vertices given in `corner_verts`. `dim` is
the dimension of the coordinates given. If `skip` is set to true, the
coordinates of the vertex- and edge-points aren't computed, which can be used
to compute points of a `VTK_LAGRANGE_HEXHEDRON`

Inspired by: https://github.com/ju-kreber/paraview-scripts/blob/master/node_ordering.py

The node ordering is defined by `vtkHigherOrderHexahedron::PointIndexFromIJK` in
[vtkHigherOrderHexahedron.cxx](https://gitlab.kitware.com/vtk/vtk/-/blob/v9.3.0/Common/DataModel/vtkHigherOrderHexahedron.cxx#L602),
see also the [Kitware blog post on VTK Lagrange cells](https://www.kitware.com/modeling-arbitrary-order-lagrange-finite-elements-in-the-visualization-toolkit/).
Note that the nodes on the vertical edges are ordered as in VTK versions before 9.1
(see the comment on the edges below).

VTK node numbering of a hexagon:

                8+------+7
                /|     /|
               / |    / |
             5+------+6 |
   z          | 4+---|--+3
   | y        | /    | /
   |/         |/     |/
   0--> x    1+------+2

"""
function hex_vtk_order(corner_verts, order, dim, skip = false)
    @assert order>=0 "`order` must be non-negative."

    coords = copy(corner_verts)
    if order == 0
        return coords
    end

    # Edges.
    # The vertical edges are ordered as in VTK versions before 9.1, i.e., the edge (4, 8)
    # comes before the edge (3, 7) in the 1-based numbering used here. VTK 9.1 swapped
    # these two edges, see
    # https://gitlab.kitware.com/vtk/vtk/-/blob/master/Documentation/release/9.1.md#data
    # When reading XML files with a file version below 2.1, VTK converts the old ordering
    # to the new one, see
    # https://gitlab.kitware.com/vtk/vtk/-/blob/v9.3.0/IO/XML/vtkXMLUnstructuredGridReader.cxx#L295
    # https://gitlab.kitware.com/vtk/vtk/-/blob/v9.3.0/Common/DataModel/vtkHigherOrderHexahedron.cxx#L660
    # https://gitlab.kitware.com/vtk/vtk/-/merge_requests/6678
    # WriteVTK.jl writes the file version 1.0 by default, such that the files written by
    # `MeshData_to_vtk` and by Trixi2Vtk.jl (which uses `vtk_order`) are read correctly
    # by old and new VTK versions. Writing files with `vtk_grid(...; vtkversion = :latest)`
    # (file version 2.2) disables the conversion and requires swapping these two edges, see
    # https://juliavtk.github.io/WriteVTK.jl/stable/grids/syntax/#Setting-the-VTK-file-version
    num_nodes_on_edge = order - 1
    edges = SVector(
                    # VTK ordering. See hexagon schematic above.
                    (1, 2), (2, 3), (4, 3), (1, 4), # bottom face
                    (5, 6), (6, 7), (8, 7), (5, 8), # top face
                    (1, 5), (2, 6), (4, 8), (3, 7))
    for (frm, to) in edges
        tmp = n_verts_between(num_nodes_on_edge, corner_verts[:, frm], corner_verts[:, to])
        tmp_vec = Vector{Float64}(undef, dim)
        for i in 1:num_nodes_on_edge
            for j in 1:dim
                tmp_vec[j] = tmp[j][i]
            end
            coords = hcat(coords, tmp_vec)
        end
    end

    # Faces.
    # The faces are ordered as the faces normal to the first, second, and third parametric
    # direction (at 0 before 1). The interior nodes of each face are ordered along the
    # lower parametric direction first, independent of the orientation of the face, e.g.,
    # `s` fastest and then `t` on the faces normal to `r`. See the face DOFs in
    # `vtkHigherOrderHexahedron::PointIndexFromIJK`:
    # https://gitlab.kitware.com/vtk/vtk/-/blob/v9.3.0/Common/DataModel/vtkHigherOrderHexahedron.cxx#L602
    quad_faces = SVector(
                         # VTK ordering. See hexagon schematic above.
                         (1, 4, 8, 5), # left
                         (2, 3, 7, 6), # right
                         (1, 2, 6, 5), # front
                         (4, 3, 7, 8), # back
                         (1, 2, 3, 4), # bottom
                         (5, 6, 7, 8))
    for indices in quad_faces
        tmp_vec = Vector{Float64}(undef, dim)
        quad_nodes = Matrix{Float64}(undef, dim, 0)
        for j in indices
            quad_nodes = hcat(quad_nodes, corner_verts[:, j])
        end
        face_coords = quad_vtk_order(quad_nodes, order, 3, true)
        if length(face_coords) > 0
            for i in 1:size(face_coords)[2]
                for j in 1:dim
                    tmp_vec[j] = face_coords[j, i]
                end
                coords = hcat(coords, tmp_vec)
            end
        end
    end

    # Volume.
    # The interior nodes are ordered along the edges from the first to the second
    # vertex (fastest), from the first to the fourth vertex, and from the first to the fifth
    # vertex (slowest), which is the order of the interior nodes returned by `quad_vtk_order`
    # for the bottom face, shifted along the vertical edges.
    e_z = (corner_verts[:, 5] - corner_verts[:, 1]) ./ order
    interior_quad_verts = corner_verts[:, 1:4]
    face_coords = quad_vtk_order(interior_quad_verts, order, 3, true)
    for i in range(1, num_nodes_on_edge)
        tmp_vec = Vector{Float64}(undef, dim)
        face_coords = face_coords .+ e_z
        if length(face_coords) > 0
            for k in 1:size(face_coords, 2)
                for j in 1:dim
                    tmp_vec[j] = face_coords[j, k]
                end
                coords = hcat(coords, tmp_vec)
            end
        end
    end

    return coords
end

"""
    tet_vtk_order(corner_verts, order, dim, skip = false)

Compute the coordinates of a VTK_LAGRANGE_TETRAHEDRON of a quad of order `order`
defined by the coordinates of the vertices given in `corner_verts`. `dim` is the
dimension of the coordinates given.

Inspired by: https://github.com/ju-kreber/paraview-scripts/blob/master/node_ordering.py
"""
function tet_vtk_order(corner_verts, order, dim, skip = false)
    @assert order>=0 "`order` must be non-negative."

    coords = copy(corner_verts)

    if order == 0
        return coords
    end

    # Edges.
    num_nodes_on_edge = order - 1
    edges = SVector(
                    # VTK ordering. https://www.kitware.com/modeling-arbitrary-order-lagrange-finite-elements-in-the-visualization-toolkit/
                    (1, 2), (2, 3), (3, 1), (1, 4), (2, 4), (3, 4))
    for (frm, to) in edges
        tmp = n_verts_between(num_nodes_on_edge, corner_verts[:, frm], corner_verts[:, to])
        tmp_vec = Vector{Float64}(undef, dim)
        for i in 1:num_nodes_on_edge
            for j in 1:dim
                tmp_vec[j] = tmp[j][i]
            end
            coords = hcat(coords, tmp_vec)
        end
    end

    # Faces.
    tri_faces = SVector(
                        # VTK ordering. 
                        (1, 2, 4), # left
                        (3, 4, 2), # right
                        (1, 4, 3), # front
                        (1, 3, 2))
    for indices in tri_faces
        tmp_vec = Vector{Float64}(undef, dim)
        tri_nodes = Matrix{Float64}(undef, dim, 0)
        for j in indices
            tri_nodes = hcat(tri_nodes, corner_verts[:, j])
        end
        face_coords = triangle_vtk_order(tri_nodes, order, 3, true)
        if length(face_coords) > 0
            for i in 1:size(face_coords)[2]
                for j in 1:dim
                    tmp_vec[j] = face_coords[j, i]
                end
                coords = hcat(coords, tmp_vec)
            end
        end
    end

    # Volume. Recursively find nodes in volume.
    e_12 = (corner_verts[:, 2] - corner_verts[:, 1]) ./ order
    e_13 = (corner_verts[:, 3] - corner_verts[:, 1]) ./ order
    e_14 = (corner_verts[:, 4] - corner_verts[:, 1]) ./ order
    e_23 = (corner_verts[:, 3] - corner_verts[:, 2]) ./ order
    e_24 = (corner_verts[:, 4] - corner_verts[:, 2]) ./ order
    e_34 = (corner_verts[:, 4] - corner_verts[:, 3]) ./ order

    # Find inner corners of reduced order tetrahedron
    a_1 = corner_verts[:, 1] + e_12 + e_13 + e_14
    a_2 = corner_verts[:, 2] - e_12 + e_23 + e_24
    a_3 = corner_verts[:, 3] - e_13 - e_23 + e_34
    a_4 = corner_verts[:, 4] - e_34 - e_24 - e_14

    interior_verts = hcat(a_1, a_2, a_3, a_4)
    if order > 4
        tmp_coords = tet_vtk_order(interior_verts, order - 4, dim)
        coords = hcat(coords, tmp_coords)
        # Order 4 tetrahedra will have one node in the center, we do this to account for not having an implementation for N = 0.
    elseif order == 4
        center = (corner_verts[:, 1] + corner_verts[:, 2] + corner_verts[:, 3] +
                  corner_verts[:, 4]) / 4
        coords = hcat(coords, center)
    end

    return coords
end

"""
    wedge_vtk_order(corner_verts, order, dim)

Compute the coordinates of a VTK_LAGRANGE_WEDGE of order `order` 
defined by the coordinates of the vertices given in `corner_verts`. `dim` is the
dimension of the coordinates given. 
Inspired by: https://github.com/ju-kreber/paraview-scripts/blob/master/node_ordering.py
"""
function wedge_vtk_order(corner_verts, order, dim)
    @assert order>=0 "`order` must be non-negative."

    coords = copy(corner_verts)
    if order == 0
        return coords
    end
    num_nodes_on_edge = order - 1
    edges = SVector((1, 2), (2, 3), (3, 1), (4, 5), (5, 6), (6, 4), (1, 4), (2, 5), (3, 6))
    for (frm, to) in edges
        tmp = n_verts_between(num_nodes_on_edge, corner_verts[:, frm], corner_verts[:, to])
        tmp_vec = Vector{Float64}(undef, dim)
        for i in 1:num_nodes_on_edge
            for j in 1:dim
                tmp_vec[j] = tmp[j][i]
            end
            coords = hcat(coords, tmp_vec)
        end
    end
    #faces
    tri_faces = SVector((1, 2, 3), (4, 5, 6))
    # The interior nodes of a quadrilateral face are ordered along the face edges from the
    # first to the second and from the first to the fourth vertex. VTK defines the third
    # face as (2, 0, 3, 5) in its 0-based numbering, i.e., starting at the third vertex.
    # See `vtkHigherOrderWedge21QuadFace` and `vtkHigherOrderWedge::PointIndexFromIJK` in
    # https://gitlab.kitware.com/vtk/vtk/-/blob/v9.3.0/Common/DataModel/vtkHigherOrderWedge.cxx#L53
    # https://gitlab.kitware.com/vtk/vtk/-/blob/v9.3.0/Common/DataModel/vtkHigherOrderWedge.cxx#L683
    quad_faces = SVector((1, 2, 5, 4), (2, 3, 6, 5), (3, 1, 4, 6))
    #triangular faces
    for indices in tri_faces
        tri_nodes = Matrix{Float64}(undef, dim, 0)
        tmp_vec = Vector{Float64}(undef, dim)
        for j in indices
            tri_nodes = hcat(tri_nodes, corner_verts[:, j])
        end
        face_coords = triangle_interior_ij_order(tri_nodes, order)
        if length(face_coords) > 0
            for i in range(1, size(face_coords, 2))
                for j in 1:dim
                    tmp_vec[j] = face_coords[j, i]
                end
                coords = hcat(coords, tmp_vec)
            end
        end
    end
    #quadrilateral faces
    for indices in quad_faces
        tmp_vec = Vector{Float64}(undef, dim)
        quad_nodes = Matrix{Float64}(undef, dim, 0)
        for j in indices
            quad_nodes = hcat(quad_nodes, corner_verts[:, j])
        end
        face_coords = quad_vtk_order(quad_nodes, order, 3, true)
        if length(face_coords) > 0
            for i in 1:size(face_coords)[2]
                for j in 1:dim
                    tmp_vec[j] = face_coords[j, i]
                end
                coords = hcat(coords, tmp_vec)
            end
        end
    end
    #volume
    e_z = (corner_verts[:, 4] - corner_verts[:, 1]) ./ order
    interior_tri_verts = corner_verts[:, 1:3]
    face_coords = triangle_interior_ij_order(interior_tri_verts, order)
    for i in range(1, num_nodes_on_edge)
        tmp_vec = Vector{Float64}(undef, dim)
        face_coords = face_coords .+ e_z
        if length(face_coords) > 0
            for k in 1:size(face_coords, 2)
                for j in 1:dim
                    tmp_vec[j] = face_coords[j, k]
                end
                coords = hcat(coords, tmp_vec)
            end
        end
    end
    return coords
end

"""
    vtk_order(elem::Tri, order)

Construct all node-points of a `VTK_LAGRANGE_TRIANGLE` of order `order`. The corner-nodes are
given by the reference-triangle used by StartUpDG in the order defined by vtk
"""
function vtk_order(::Tri, order)
    tri_vtk_vertices = permutedims(hcat(nodes(Tri(), 1)...))
    return triangle_vtk_order(tri_vtk_vertices, order, 2)
end

"""
    vtk_order(elem::Quad, order)

Construct all node-points of a VTK_LAGRANGE_QUAD of order `order`. The corner-nodes are
given by the reference quadrilateral used by StartUpDG in the order defined by vtk
"""
function vtk_order(::Quad, order)
    quad_sud_vertices = permutedims(hcat(nodes(Quad(), 1)...))
    perm = SVector(1, 2, 4, 3)
    quad_vtk_vertices = quad_sud_vertices[:, perm]
    return quad_vtk_order(quad_vtk_vertices, order, 2)
end

"""
    vtk_order(elem::Hex, order)

Construct all node-points of a VTK_LAGRANGE_HEXAHEDRON of order `order`. The
corner-nodes are given by the reference hexahedron used by StartUpDG in the
order defined by vtk.
"""
function vtk_order(::Hex, order)
    hex_sud_vertices = permutedims(hcat(nodes(Hex(), 1)...))
    # The vertices of `nodes(Hex(), 1)` are ordered such that `s` varies fastest, followed by
    # `r` and `t`. VTK expects the vertices (r, s) = (-1, -1), (1, -1), (1, 1), (-1, 1) of the
    # bottom face (counterclockwise when viewed from the top face), followed by the
    # corresponding vertices of the top face. Otherwise, the VTK cells are inverted.
    # See the vertex DOFs in `vtkHigherOrderHexahedron::PointIndexFromIJK`:
    # https://gitlab.kitware.com/vtk/vtk/-/blob/v9.3.0/Common/DataModel/vtkHigherOrderHexahedron.cxx#L602
    #
    # Note: ParaView renders higher-order cells by splitting their faces into triangles,
    # with a resolution set by the "Nonlinear Subdivision Level" (default: 1), see
    # https://docs.paraview.org/en/latest/UsersGuide/displayingData.html
    # For low levels, the direction of the triangle diagonals depends on the node ordering
    # of the cell, such that the data can look different (e.g., zigzag patterns) on some
    # faces than on the opposite faces. Changing the vertex order changes which faces look
    # like this. This is a rendering artifact, which vanishes for higher subdivision levels
    # (e.g., 4), and not a sign of a wrong node ordering.
    perm = SVector(1, 3, 4, 2, 5, 7, 8, 6)
    hex_vtk_vertices = hex_sud_vertices[:, perm]
    return hex_vtk_order(hex_vtk_vertices, order, 3)
end

"""
    vtk_order(elem::Wedge, order)

Construct all node-points of a VTK_LAGRANGE_WEDGE of order `order`. The corner-nodes are
given by the reference-wedge used by StartUpDG
"""
function vtk_order(::Wedge, order)
    # The vertices of `nodes(Wedge(), 1)` already match the vertex order of a
    # `VTK_LAGRANGE_WEDGE`, i.e., the bottom triangle (r, s) = (-1, -1), (1, -1), (-1, 1)
    # (counterclockwise when viewed from the top face), followed by the top triangle.
    # Note that this differs from the linear `VTK_WEDGE`, whose bottom triangle is oriented
    # clockwise when viewed from the top face, see
    # https://gitlab.kitware.com/vtk/vtk/-/blob/v9.3.0/Common/DataModel/vtkLagrangeWedge.h#L9-14
    wedge_vtk_vertices = permutedims(hcat(nodes(Wedge(), 1)...))
    return wedge_vtk_order(wedge_vtk_vertices, order, 3)
end

"""
    vtk_order(elem::Tet, order)

Construct all node-points of a VTK_LAGRANGE_TETRAHEDRON of order `order`. The corner-nodes are
given by the reference-tet used by StartUpDG
"""
function vtk_order(::Tet, order)
    tet_sud_vertices = permutedims(hcat(nodes(Tet(), 1)...))
    perm = SVector(1, 2, 3, 4)
    tet_vtk_vertices = tet_sud_vertices[:, perm]
    return tet_vtk_order(tet_vtk_vertices, order, 3)
end

"""
    SUD_to_vtk_order(rd::RefElemData, dim)

Compute the permutation of the nodes between StartUpDG and VTK
"""
function SUD_to_vtk_order(rd::RefElemData{DIM}) where {DIM}

    # For tensor-product elements in which the polynomial degree is a tuple, we currently
    # only support elements with the same polynomial degree in all directions.
    if length(rd.Nplot) > 1
        @assert length(Set(rd.Nplot))==1 "`order` must have equal elements."
        order = first(rd.Nplot)
    else
        order = rd.Nplot
    end

    #nodes in vtk order
    vtk_nodes = vtk_order(rd.element_type, order)
    vtk_formatted = ntuple(i -> vtk_nodes[i, :], DIM)

    #nodes in StartUpDG order
    equi_dist_vertices = rd.rstp

    #permutation
    return match_coordinate_vectors(vtk_formatted, equi_dist_vertices, tol = 100 * eps())
end

"""
    type_to_vtk(elem::Tri)
    return the VTK-type
"""
function type_to_vtk(elem::Tri)
    return VTKCellTypes.VTK_LAGRANGE_TRIANGLE
end

"""
    type_to_vtk(elem::Quad)
    return the VTK-type
"""
function type_to_vtk(elem::Quad)
    return VTKCellTypes.VTK_LAGRANGE_QUADRILATERAL
end

"""
    type_to_vtk(elem::Hex)
    return the VTK-type
"""
function type_to_vtk(elem::Hex)
    return VTKCellTypes.VTK_LAGRANGE_HEXAHEDRON
end

"""
    type_to_vtk(elem::Wedge)
    return the VTK-type
"""
function type_to_vtk(elem::Wedge)
    return VTKCellTypes.VTK_LAGRANGE_WEDGE
end

"""
    type_to_vtk(elem::Tet)
    return the VTK-type
"""
function type_to_vtk(elem::Tet)
    return VTKCellTypes.VTK_LAGRANGE_TETRAHEDRON
end
