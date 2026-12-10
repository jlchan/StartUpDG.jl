using SparseArrays: issparse

# some code not tested to avoid redundancy from tests in NodesAndModes.
@testset "Reference elements" begin
    tol = 5e2 * eps()

    N = 2
    @testset "Interval" begin
        rd = RefElemData(Line(), N)
        @test rd.r == rd.rst[1]
        @test rd.Np == length(rd.r)
        @test abs(sum(rd.rq .* rd.wq)) < tol
        @test rd.nrJ ≈ [-1, 1]
        @test rd.Pq * rd.Vq ≈ I
        @test rd.r[rd.Fmask[:]] ≈ rd.rf
        @test StartUpDG.eigenvalue_inverse_trace_constant(rd) ≈ inverse_trace_constant(rd)
        @test propertynames(rd)[1] == :element_type
    end

    @testset "Triangle" begin
        rd = RefElemData(Tri(), N)
        @test rd.r == rd.rst[1]
        @test rd.Np == length(rd.r)
        @test rd.Nq == length(rd.rq)
        @test abs(sum(rd.wq)) ≈ 2
        @test abs(sum(rd.wf)) ≈ 6
        @test abs(sum(rd.wf .* rd.nrJ)) + abs(sum(rd.wf .* rd.nsJ)) < tol
        @test rd.Pq * rd.Vq ≈ I
        Vf = vandermonde(Line(), N, quad_nodes(Line(), N)[1]) /
             vandermonde(Line(), N, nodes(Line(), N))
        rstf = (x -> Vf * x[reshape(rd.Fmask, :, rd.Nfaces)]).(rd.rst)
        @test all(vec.(rstf) .≈ rd.rstf)
        @test StartUpDG.eigenvalue_inverse_trace_constant(rd) ≈ inverse_trace_constant(rd)
        @test propertynames(rd)[1] == :element_type

        @test StartUpDG.num_vertices(Tri()) == 3
        @test StartUpDG.num_faces(Tri()) == 3
    end

    @testset "Quad" begin
        rd = RefElemData(Quad(), N)
        @test rd.r == rd.rst[1]
        @test rd.Np == length(rd.r)
        @test rd.Nq == length(rd.rq)
        @test abs(sum(rd.wq)) ≈ 4
        @test abs(sum(rd.wf)) ≈ 8
        @test abs(sum(rd.wf .* rd.nrJ)) + abs(sum(rd.wf .* rd.nsJ)) < tol
        @test rd.Pq * rd.Vq ≈ I
        Vfp = vandermonde(Line(), N, quad_nodes(Line(), N)[1]) /
              vandermonde(Line(), N, nodes(Line(), N))
        rstf = (x -> Vfp * x[reshape(rd.Fmask, :, rd.Nfaces)]).(rd.rst)
        @test all(vec.(rstf) .≈ rd.rstf)

        @test StartUpDG.eigenvalue_inverse_trace_constant(rd) ≈ inverse_trace_constant(rd)
        @test StartUpDG.num_vertices(Quad()) == 4
        @test StartUpDG.num_faces(Quad()) == 4
    end

    @testset "Hex" begin
        rd = RefElemData(Hex(), N)
        @test propertynames(rd)[1] == :element_type
        @test rd.t == rd.rst[3]
        @test rd.tf == rd.rstf[3]
        @test rd.tq == rd.rstq[3]
        @test rd.rp == rd.rstp[1]
        @test rd.sp == rd.rstp[2]
        @test rd.tp == rd.rstp[3]
        @test rd.Np == length(rd.r)
        @test rd.Nq == length(rd.rq)
        @test abs(sum(rd.wq)) ≈ 8
        @test abs(sum(rd.wf)) ≈ 6 * 4
        @test abs(sum(rd.wf .* rd.nrJ)) < tol
        @test abs(sum(rd.wf .* rd.nsJ)) < tol
        @test abs(sum(rd.wf .* rd.ntJ)) < tol
        @test rd.Pq * rd.Vq ≈ I

        @test StartUpDG.eigenvalue_inverse_trace_constant(rd) ≈ inverse_trace_constant(rd) # currently broken on Windows Julia 1...

        @test StartUpDG.num_vertices(Hex()) == 8
        @test StartUpDG.num_faces(Hex()) == 6
    end

    @testset "Tet" begin
        rd = RefElemData(Tet(), N)
        @test propertynames(rd)[1] == :element_type
        @test rd.t == rd.rst[3]
        @test rd.tf == rd.rstf[3]
        @test rd.tq == rd.rstq[3]
        @test rd.rp == rd.rstp[1]
        @test rd.sp == rd.rstp[2]
        @test rd.tp == rd.rstp[3]
        @test rd.Np == length(rd.r)
        @test rd.Nq == length(rd.rq)
        @test abs(sum(rd.wq)) ≈ 4 / 3
        @test abs(sum(rd.wf)) ≈ 8
        @test abs(sum(rd.wf .* rd.nrJ)) < tol
        @test abs(sum(rd.wf .* rd.nsJ)) < tol
        @test abs(sum(rd.wf .* rd.ntJ)) < tol
        @test rd.Pq * rd.Vq ≈ I
        @test StartUpDG.eigenvalue_inverse_trace_constant(rd) ≈ inverse_trace_constant(rd)

        @test StartUpDG.num_vertices(Tet()) == 4
        @test StartUpDG.num_faces(Tet()) == 4

        @test StartUpDG.face_type(Tet(), 3) == StartUpDG.face_type(Tet())
    end

    @testset "Wedge" begin
        rd = RefElemData(Wedge(), N)

        @test propertynames(rd)[1] == :element_type
        @test rd.r == rd.rst[1]
        @test rd.s == rd.rst[2]
        @test rd.t == rd.rst[3]

        @test rd.rf == rd.rstf[1]
        @test rd.sf == rd.rstf[2]
        @test rd.tf == rd.rstf[3]

        @test rd.rq == rd.rstq[1]
        @test rd.sq == rd.rstq[2]
        @test rd.tq == rd.rstq[3]

        @test rd.rp == rd.rstp[1]
        @test rd.sp == rd.rstp[2]
        @test rd.tp == rd.rstp[3]

        @test isapprox(rd.rf, rd.Vf * rd.r)
        @test isapprox(rd.rq, rd.Vq * rd.r)

        @test isapprox(rd.sf, rd.Vf * rd.s)
        @test isapprox(rd.sq, rd.Vq * rd.s)

        @test isapprox(rd.tf, rd.Vf * rd.t)
        @test isapprox(rd.tq, rd.Vq * rd.t)

        @test rd.Np == length(rd.r)
        @test rd.Nq == length(rd.rq)

        @test abs(sum(rd.wf .* rd.nrJ)) < tol
        @test abs(sum(rd.wf .* rd.nsJ)) < tol
        @test abs(sum(rd.wf .* rd.ntJ)) < tol

        (; node_ids_by_face) = rd.element_type
        @test sum(rd.wf[node_ids_by_face[1]]) ≈ 4
        # Note: this is not the true area of face 2. Because we map 
        # all faces back to the reference face, there is a factor of 
        # sqrt(2) difference from the true area. 
        @test sum(rd.wf[node_ids_by_face[2]]) ≈ 4
        @test sum(rd.wf[node_ids_by_face[3]]) ≈ 4
        @test sum(rd.wf[node_ids_by_face[4]]) ≈ 2
        @test sum(rd.wf[node_ids_by_face[5]]) ≈ 2

        @test rd.Pq * rd.Vq ≈ I

        # 1/2 of a hex
        @test sum(rd.wq) ≈ 4

        @test StartUpDG.num_faces(Wedge()) == 5
        @test StartUpDG.num_vertices(Wedge()) == 6

        @test face_type(Wedge(), 3) == Quad()
        @test inverse_trace_constant(rd) ≈ 18.56357670538197
    end

    @testset "Pyr" begin
        rd = RefElemData(Pyr(), N)

        @test propertynames(rd)[1] == :element_type
        @test rd.r == rd.rst[1]
        @test rd.s == rd.rst[2]
        @test rd.t == rd.rst[3]

        @test rd.rf == rd.rstf[1]
        @test rd.sf == rd.rstf[2]
        @test rd.tf == rd.rstf[3]

        @test rd.rq == rd.rstq[1]
        @test rd.sq == rd.rstq[2]
        @test rd.tq == rd.rstq[3]

        @test rd.rp == rd.rstp[1]
        @test rd.sp == rd.rstp[2]
        @test rd.tp == rd.rstp[3]

        @test isapprox(rd.rf, rd.Vf * rd.r)
        @test isapprox(rd.rq, rd.Vq * rd.r)

        @test isapprox(rd.sf, rd.Vf * rd.s)
        @test isapprox(rd.sq, rd.Vq * rd.s)

        @test isapprox(rd.tf, rd.Vf * rd.t)
        @test isapprox(rd.tq, rd.Vq * rd.t)

        @test rd.Np == length(rd.r)
        @test rd.Nq == length(rd.rq)

        @test abs(sum(rd.wf .* rd.nrJ)) < tol
        @test abs(sum(rd.wf .* rd.nsJ)) < tol
        @test abs(sum(rd.wf .* rd.ntJ)) < tol

        (; node_ids_by_face) = rd.element_type
        @test sum(rd.wf[node_ids_by_face[1]]) ≈ 2
        @test sum(rd.wf[node_ids_by_face[3]]) ≈ 2
        # Note: this is not the true area of faces 2 and 4. Because we map 
        # all faces back to the reference face, there is a factor of sqrt(2) 
        # difference from the true area. 
        @test sum(rd.wf[node_ids_by_face[2]]) ≈ 2
        @test sum(rd.wf[node_ids_by_face[4]]) ≈ 2
        @test sum(rd.wf[node_ids_by_face[5]]) ≈ 4

        @test rd.Pq * rd.Vq ≈ I

        # 1/2 * base * height, where base = 4 and 
        # height = 2 for a biunit right pyramid.
        @test sum(rd.wq) ≈ 8 / 3

        @test StartUpDG.num_faces(Pyr()) == 5
        @test StartUpDG.num_vertices(Pyr()) == 5

        @test face_type(Pyr(), 1) == Tri()
        @test face_type(Pyr(), 5) == Quad()
        @test inverse_trace_constant(rd) ≈ 17.524350232967805

        @test StartUpDG._short_typeof(rd.element_type) == "Pyr"
    end

    @testset "Collapsed coordinate quadratures" for elem in [Tri(), Tet(), Wedge(), Pyr()]
        rd = RefElemData(elem, Polynomial(), 2)
        rd_tp = RefElemData(elem, Polynomial(TensorProductQuadrature()), 2)
        @test rd.M ≈ rd_tp.M
    end
end

function inverse_trace_constant_compare(rd::RefElemData{3, <:Wedge, <:TensorProductWedge})
    ((9.0, 13.898979485566365, 19.292060161853993, 26.999999999999808),
     (12.0, 16.898979485566365, 22.292060161853993, 29.999999999999808),
     (16.0, 20.898979485566365, 26.292060161853993, 33.99999999999981),
     (21.0, 25.898979485566365, 31.292060161853993, 38.99999999999981))
end

@testset "Tensor product wedges" begin
    tol = 5e2 * eps()
    @testset "Degree $tri_grad triangle" for tri_grad in [2, 3]
        @testset "Degree $line_grad line" for line_grad in [1, 2]
            line = RefElemData(Line(), line_grad)
            tri = RefElemData(Tri(), tri_grad)
            tensor = TensorProductWedge(tri, line)
            rd = RefElemData(Wedge(), tensor)

            @test rd.approximation_type.line.N == line_grad
            @test rd.approximation_type.tri.N == tri_grad

            @test rd.r == rd.rst[1]
            @test rd.s == rd.rst[2]
            @test rd.t == rd.rst[3]

            @test rd.rf == rd.rstf[1]
            @test rd.sf == rd.rstf[2]
            @test rd.tf == rd.rstf[3]

            @test rd.rq == rd.rstq[1]
            @test rd.sq == rd.rstq[2]
            @test rd.tq == rd.rstq[3]

            @test rd.rp == rd.rstp[1]
            @test rd.sp == rd.rstp[2]
            @test rd.tp == rd.rstp[3]

            @test isapprox(rd.rf, rd.Vf * rd.r)
            @test isapprox(rd.rq, rd.Vq * rd.r)

            @test isapprox(rd.sf, rd.Vf * rd.s)
            @test isapprox(rd.sq, rd.Vq * rd.s)

            @test isapprox(rd.tf, rd.Vf * rd.t)
            @test isapprox(rd.tq, rd.Vq * rd.t)

            @test rd.Np == length(rd.r)
            @test rd.Nq == length(rd.rq)

            @test abs(sum(rd.wf .* rd.nrJ)) < tol
            @test abs(sum(rd.wf .* rd.nsJ)) < tol
            @test abs(sum(rd.wf .* rd.ntJ)) < tol

            (; node_ids_by_face) = rd.element_type
            @test sum(rd.wf[node_ids_by_face[1]]) ≈ 4
            # Note: this is not the true area of face 2. Because we map 
            # all faces back to the reference face, there is a factor of 
            # sqrt(2) difference from the true area. 
            @test sum(rd.wf[node_ids_by_face[2]]) ≈ 4
            @test sum(rd.wf[node_ids_by_face[3]]) ≈ 4
            @test sum(rd.wf[node_ids_by_face[4]]) ≈ 2
            @test sum(rd.wf[node_ids_by_face[5]]) ≈ 2

            @test rd.Pq * rd.Vq ≈ I

            # 1/2 of a hex
            @test sum(rd.wq) ≈ 4

            @test StartUpDG.num_faces(Wedge()) == 5
            @test StartUpDG.num_vertices(Wedge()) == 6

            @test face_type(Wedge(), 1) == Quad()
            @test face_type(Wedge(), 2) == Quad()
            @test face_type(Wedge(), 3) == Quad()
            @test face_type(Wedge(), 4) == Tri()
            @test face_type(Wedge(), 5) == Tri()

            @test StartUpDG._short_typeof(rd.element_type) == "Wedge"

            @test inverse_trace_constant(rd) ≈
                  inverse_trace_constant_compare(rd)[line_grad][tri_grad]
        end
    end

    @testset "SBP wedge: Fmask consistent with Vf" begin
        @testset "Degree $tri_grad triangle" for tri_grad in [1, 2, 3]
            @testset "Degree $line_grad line" for line_grad in [1, 2, 3]
                line = RefElemData(Line(), SBP(), line_grad)
                tri = RefElemData(Tri(), SBP(), tri_grad)
                rd = RefElemData(Wedge(), TensorProductWedge(tri, line))

                @test length(rd.Fmask) == length(rd.rf)
                @test all(vec.(rd.rstf) .≈ (x -> getindex(x, rd.Fmask)).(rd.rst))
                u = randn(rd.Np)
                @test rd.Vf * u ≈ u[rd.Fmask]
            end
        end
    end
end

@testset "TensorProductQuadrature matches MultidimensionalQuadrature" begin
    tol = 1e4 * eps()
    quad_rules = (gauss_quad, gauss_lobatto_quad)

    for elem in (Quad(), Hex()), N in (2, 3)
        for quad_vol in quad_rules, quad_face in quad_rules
            quad_rule_vol = quad_vol(0, 0, N)
            quad_rule_face = quad_face(0, 0, N)
            quad_rule_face_md = elem isa Quad ? quad_rule_face :
                                StartUpDG.tensor_product_quadrature(face_type(elem),
                                                                    quad_rule_face...)

            rd_tp = RefElemData(elem,
                                Polynomial(TensorProductQuadrature(quad_rule_vol)), N;
                                quad_rule_face = quad_rule_face_md)
            rd_md = RefElemData(elem,
                                Polynomial{MultidimensionalQuadrature}(), N;
                                quad_rule_vol = StartUpDG.tensor_product_quadrature(elem,
                                                                                    quad_rule_vol...),
                                quad_rule_face = quad_rule_face_md)

            @test rd_tp.M≈rd_md.M atol=tol
            @test rd_tp.Pq≈rd_md.Pq atol=tol
            @test rd_tp.LIFT≈rd_md.LIFT atol=tol
        end
    end
end

@testset "Plotting interpolation matrix Vp is consistent with plotting nodes rstp" begin
    for elem in (Quad(), Hex()),
        approx_type in (Polynomial(), Polynomial{Gauss}(),
                        Polynomial{MultidimensionalQuadrature}(), SBP()),
        N in 2:8,
        Nplot in (N + 1):(2 * N)

        # skip expensive high-degree Hex cases
        (elem isa Hex && N > 4) && continue

        rd = RefElemData(elem, approx_type, N; Nplot)
        Vp = vandermonde(elem, N, rd.rstp...) / vandermonde(elem, N, rd.rst...)
        @test rd.Vp ≈ Vp
    end
end

@testset "Tensor product Gauss collocation" begin
    N = 3
    @testset "element_type = $element_type" for element_type in [Line(), Quad(), Hex()]
        rd = RefElemData(element_type, Polynomial{Gauss}(), N)

        # test that quadrature is equivalent to interpolation
        @test StartUpDG._short_typeof(rd.approximation_type) == "Polynomial{Gauss}"
        @test size(rd.Vq, 1) == size(rd.Vq, 2)
        @test length(rd.wq) == (N + 1)^ndims(element_type)
    end
end

@testset "Tensor-product Legendre-Gauss SBP operators on the triangle (N = $N)" for N in 1:4
    rd = RefElemData(Tri(), Polynomial(TensorProductCollapsedGauss()), N)
    (; Qr, Qs, R, V) = rd.approximation_type.data

    @test StartUpDG._short_typeof(rd.approximation_type) ==
          "Polynomial{TensorProductCollapsedGauss}"

    # Check that the quadrature rules have the expected number of points
    @test length(rd.wq) == (N + 1)^2
    @test length(rd.wf) == 3 * (N + 1)

    # Check polynomial exactness of facet interpolation
    @test R * rd.Vq ≈ rd.Vf

    # Check polynomial exactness of volume differentiation
    Vrq, Vsq = grad_vandermonde(rd.element_type, N, rd.rstq...)
    Wq = Diagonal(rd.wq)
    @test Qr * V ≈ Wq * Vrq && Qs * V ≈ Wq * Vsq

    # Reproduce a degree N polynomial on the faces and its derivatives in the volume
    p(r, s) = 1 + r + (r - 2s)^N
    pq = p.(rd.rq, rd.sq)
    @test R * pq ≈ p.(rd.rf, rd.sf)
    dp = @. N * (rd.rq - 2 * rd.sq)^(N - 1)
    @test Qr * pq ≈ rd.wq .* (1 .+ dp)
    @test Qs * pq ≈ rd.wq .* (-2 .* dp)

    # Check the SBP property of the volume operators
    br = rd.wf .* rd.nrJ
    bs = rd.wf .* rd.nsJ
    @test Qr + Qr' ≈ R' * Diagonal(br) * R && Qs + Qs' ≈ R' * Diagonal(bs) * R

    # Check that the hybridized collapsed tensor-product operators are sparse and that
    # they satisfy the appropriate SBP-like property (Chan, JCP 2018, Theorem 1).
    (Qrh, Qsh), _, _, _ = hybridized_SBP_operators(rd)
    volume_zeros = zeros(eltype(rd.wq), rd.Nq)
    Brh = Diagonal([volume_zeros; br])
    Bsh = Diagonal([volume_zeros; bs])
    @test issparse(Qrh) && issparse(Qsh) && Qrh + Qrh' ≈ Brh && Qsh + Qsh' ≈ Bsh

    # Check that the hybridized operators annihilate constants
    constant = ones(eltype(rd.wq), rd.Nq + rd.Nfq)
    tol = 5e2 * eps(eltype(rd.wq)) # since comparisons to zero default to exact equality
    residuals = [Qrh * constant Qsh * constant]
    @test residuals≈zero(residuals) atol=tol
end

@testset "RefElemData SBP keyword arguments" begin
    for elem in [Line(), Tri(), Quad(), Hex()]
        # make sure Nplot is accepted as a kwarg
        @test_nowarn rd = RefElemData(elem, SBP(), 1; Nplot = 11)
    end
end
