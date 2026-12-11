@testset "VTK tests" begin

    # test expected output of `vtk_order`
    deg_one_order(::Tri) = permutedims(hcat(nodes(Tri(), 1)...))
    deg_zero_order(::Tri) = [-1.0; -1.0]
    deg_one_order(::Quad) = [-1.0 1.0 1.0 -1.0; -1.0 -1.0 1.0 1.0]
    deg_one_order(::Hex) = [-1.0 -1.0 1.0 1.0 -1.0 -1.0 1.0 1.0;
                            -1.0 1.0 1.0 -1.0 -1.0 1.0 1.0 -1.0;
                            -1.0 -1.0 -1.0 -1.0 1.0 1.0 1.0 1.0]
    deg_one_order(::Wedge) = [-1.0 -1.0 1.0 -1.0 -1.0 1.0
                              -1.0 1.0 -1.0 -1.0 1.0 -1.0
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
