@testset "VTK tests" begin

    # test expected output of `vtk_order`
    deg_one_order(::Tri) = permutedims(hcat(nodes(Tri(), 1)...))
    deg_zero_order(::Tri) = [-1.0; -1.0]
    deg_one_order(::Quad) = [-1.0 1.0 1.0 -1.0; -1.0 -1.0 1.0 1.0]
    # The vertices of 3D elements are ordered such that the VTK cells have a positive volume,
    # i.e., the bottom face is oriented counterclockwise when viewed from the top face.
    deg_one_order(::Hex) = [-1.0 1.0 1.0 -1.0 -1.0 1.0 1.0 -1.0;
                            -1.0 -1.0 1.0 1.0 -1.0 -1.0 1.0 1.0;
                            -1.0 -1.0 -1.0 -1.0 1.0 1.0 1.0 1.0]
    deg_one_order(::Wedge) = [-1.0 1.0 -1.0 -1.0 1.0 -1.0
                              -1.0 -1.0 1.0 -1.0 -1.0 1.0
                              -1.0 -1.0 -1.0 1.0 1.0 1.0]
    deg_one_order(::Tet) = [-1.0 1.0 -1.0 -1.0;
                            -1.0 -1.0 1.0 -1.0;
                            -1.0 -1.0 -1.0 1.0]
    deg_zero_order(elem::Union{Quad, Hex, Wedge, Tet}) = deg_one_order(elem)

    @testset "VTKWriter test for $elem" for elem in [Tri(), Quad(), Hex(), Wedge(), Tet()]
        @testset "Write Mesh" begin
            function quad(x, y)
                return (x + y)^2
            end
            rd = RefElemData(elem, 2) # test only N=2 for CI time
            md = MeshData(uniform_mesh(elem, 2)..., rd)
            interpolate = vandermonde(rd.element_type, rd.N,
                                      equi_nodes(rd.element_type, rd.N)...) / rd.VDM
            pdata = [quad.(interpolate * md.x, interpolate * md.y)]
            filename = replace(string(elem), "()" => "") * "_" * string(rd.N)
            check = filename * ".vtu"
            # Todo: Can we implement a better check?
            vtu_name = MeshData_to_vtk(md, rd, pdata, ["(x+y)^2"], filename, true)
            @test vtu_name[1] == check
            # `vtk_order(Hex(), N)` requires a file version below 2.1, see `MeshData_to_vtk`
            @test occursin(r"<VTKFile [^>]*version=\"1\.0\"",
                           readuntil(check, "<UnstructuredGrid"))
            rm(check) # remove created file after test is done

            # ======= check `export_to_vtk` interfaces

            # copy of MeshData_to_vtk but with rd, md reversed for consistency
            vtu_name = export_to_vtk(rd, md, pdata, ["(x+y)^2"], filename;
                                     equi_dist_nodes = false)
            @test vtu_name[1] == check
            rm(check) # remove created file after test is done

            # Without interpolation, the VTK cells consist of the nodes `rd.rst` of degree
            # `rd.N` instead of the plotting nodes of degree `rd.Nplot`. For N = 2, the
            # nodes `rd.rst` are equispaced, i.e., the nodes of a VTK Lagrange cell.
            perm = StartUpDG.SUD_to_vtk_order(rd; equi_dist_nodes = false)
            @test permutedims(hcat(rd.rst...))[:, perm] ≈ StartUpDG.vtk_order(elem, rd.N)

            # without filename specified
            vtu_name = export_to_vtk(rd, md, pdata, filename)
            @test vtu_name[1] == check
            rm(check) # remove created file after test is done

            # with data/dataname specified via Dict
            data = quad.(interpolate * md.x, interpolate * md.y)
            vtu_name = export_to_vtk(rd, md, Dict("(x+y)^2" => data), filename)
            @test vtu_name[1] == check
            rm(check) # remove created file after test is done
        end

        @testset "VTK-Node degree $order" for order in [0, 1]
            @testset "VTK order" begin
                @test_throws AssertionError StartUpDG.vtk_order(elem, -1)
                if order == 0
                    @test StartUpDG.vtk_order(elem, order) ≈ deg_zero_order(elem)
                else
                    @test StartUpDG.vtk_order(elem, order) ≈ deg_one_order(elem)
                end
            end
        end
    end

    # Degrees 0 and 1 have no face nodes. Thus, we additionally compare the nodes of a
    # VTK_LAGRANGE_WEDGE of degree 3 to the parametric coordinates of VTK's `vtkLagrangeWedge`
    # (multiplied by 3), which are given on the VTK reference wedge with
    # (r, s) in the unit triangle and t in [0, 1].
    @testset "VTK order of degree 3 Wedge" begin
        pcoords = [0 3 0 0 3 0 1 2 2 1 0 0 1 2 2 1 0 0 0 0 3 3 0 0 1 1 1 2 1 2 2 1 2 1 0 0 0 0 1 1;
                   0 0 3 0 0 3 0 0 1 2 2 1 0 0 1 2 2 1 0 0 0 0 3 3 1 1 0 0 0 0 1 2 1 2 2 1 2 1 1 1;
                   0 0 0 3 3 3 0 0 0 0 0 0 3 3 3 3 3 3 1 2 1 2 1 2 0 3 1 1 2 2 1 1 2 2 1 1 2 2 1 2] /
                  3
        # map the VTK reference wedge to the vertices of the StartUpDG reference wedge
        # using the linear wedge shape functions
        vertices = deg_one_order(Wedge())
        expected = similar(pcoords)
        for i in axes(pcoords, 2)
            r, s, t = pcoords[:, i]
            shape_functions = [(1 - r - s) * (1 - t), r * (1 - t), s * (1 - t),
                (1 - r - s) * t, r * t, s * t]
            expected[:, i] = vertices * shape_functions
        end
        @test StartUpDG.vtk_order(Wedge(), 3) ≈ expected
    end

    # For degrees >= 4, the interior nodes of the triangular faces form more than one row
    # in each direction. VTK orders them along the edge from the first to the second vertex
    # (fastest) and then along the edge from the first to the third vertex, i.e., the bottom
    # face has the VTK parametric coordinates (i, j, 0) / order for j = 1, ..., order - 2 and
    # i = 1, ..., order - 1 - j. They follow the vertices and the nodes on the 9 edges.
    @testset "VTK order of triangular face interior nodes of degree $order Wedge" for order in 4:8
        vertices = deg_one_order(Wedge())
        expected = reduce(hcat,
                          [vertices[:, 1] + i / order * (vertices[:, 2] - vertices[:, 1]) +
                           j / order * (vertices[:, 3] - vertices[:, 1])
                           for j in 1:(order - 2) for i in 1:(order - 1 - j)])
        offset = 6 + 9 * (order - 1)
        nodes_vtk = StartUpDG.vtk_order(Wedge(), order)
        @test nodes_vtk[:, offset .+ (1:size(expected, 2))] ≈ expected
    end

    @testset "TensorProduct VTKWriter" begin
        @testset "Degree ($tri_N, $line_N)" for tri_N in 2, line_N in 3
            function quad(x, y)
                return (x + y)^2
            end
            line = RefElemData(Line(), line_N)
            tri = RefElemData(Tri(), tri_N)
            tensor = TensorProductWedge(tri, line)
            rd = RefElemData(Wedge(), tensor)
            md = MeshData(uniform_mesh(Wedge(), 2)..., rd)
            pdata = [quad.(md.x, md.y)]
            filename = "TensorProductWedge" * "_" * string(tri_N) * "_" * string(line_N)
            check = filename * ".vtu"
            # Todo: Can we implement a better check?
            vtu_name = MeshData_to_vtk(md, rd, pdata, ["(x+y)^2"], filename, true, true)
            @test vtu_name[1] == check
            rm(check) # remove created file after test is done
        end
    end

    @testset "Unsupported non-interpolated SBP VTK output on simplices" begin
        filename = "SBP_Tri_unsupported"
        rd = RefElemData(Tri(), SBP(), 2)
        md = MeshData(uniform_mesh(Tri(), 1)..., rd)
        @test_throws ArgumentError export_to_vtk(rd, md, [md.x], filename;
                                                 equi_dist_nodes = false)
        @test !isfile(filename * ".vtu")
    end

    # The points written for these wedges are not the nodes of a VTK Lagrange wedge, see
    # https://github.com/jlchan/StartUpDG.jl/issues/239
    @testset "Unsupported TensorProductWedge VTK output" begin
        filename = "TensorProductWedge_unsupported"
        check = filename * ".vtu"

        # SBP triangle: only supported with interpolation to equispaced nodes
        tri = RefElemData(Tri(), SBP(), 2)
        rd = RefElemData(Wedge(), TensorProductWedge(tri, RefElemData(Line(), 2)))
        md = MeshData(uniform_mesh(Wedge(), 1)..., rd)
        @test_throws ArgumentError export_to_vtk(rd, md, [md.x], filename;
                                                 equi_dist_nodes = false)
        @test !isfile(check)
        vtu_name = export_to_vtk(rd, md, [md.x], filename)
        @test vtu_name[1] == check
        rm(check) # remove created file after test is done

        # line from SummationByPartsOperators.jl: not supported
        D = derivative_operator(MattssonNordström2004(), derivative_order = 1,
                                accuracy_order = 2, xmin = -1.0, xmax = 1.0, N = 8)
        tri = RefElemData(Tri(), 2)
        rd = RefElemData(Wedge(), TensorProductWedge(tri, RefElemData(Line(), D)))
        md = MeshData(uniform_mesh(Wedge(), 1)..., rd)
        for equi_dist_nodes in (true, false)
            @test_throws ArgumentError export_to_vtk(rd, md, [md.x], filename;
                                                     equi_dist_nodes)
        end
        @test !isfile(check)
    end

    # VTK versions before 9.1 order the edge between the 4th and 8th vertex before the edge
    # between the 3rd and 7th vertex. VTK converts this ordering when reading files with a
    # file version below 2.1, such as the files written by `MeshData_to_vtk`.
    @testset "VTK order of vertical edges of Hex" begin
        nodes_vtk = StartUpDG.vtk_order(Hex(), 2)
        midpoint(i, j) = (nodes_vtk[:, i] + nodes_vtk[:, j]) / 2
        # The 8 vertices are followed by one node on each of the 12 edges, of which the last
        # 4 edges are the vertical edges.
        @test nodes_vtk[:, 17:20] ≈ hcat(midpoint(1, 5), midpoint(2, 6), midpoint(4, 8),
                   midpoint(3, 7))
    end
end # VTK tests
