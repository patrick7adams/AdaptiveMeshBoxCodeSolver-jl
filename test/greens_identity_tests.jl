using TestItems

@testmodule Greens_Identity begin
    using Test
    using AdaptiveMeshSolver
    using Inti
    using StaticArrays
    using LinearAlgebra
    using Gmsh
    using InteractiveUtils
    using Profile, PProf
    using BenchmarkTools
    using Pkg

    function test_simple_quadtree_greens_third_identity_zero()
        @testset "Greens Third Identity, u=x^2-y^2" begin
            op = Inti.Laplace(; dim=2)

            # compute exact solution
            u = (x) -> x[1]^2 - x[2]^2
            du = (x, normal) -> dot((2*x[1], -2*x[2]), normal)

            laplacian_u = (x) -> 0.0

            # now create meshes
            parametrizations::Vector{Vector{Function}} = [[(x) -> (cos(x*2*pi), sin(x*2*pi))]]
            meshes = AdaptiveMeshSolver.createQuadtreeMesh(parametrizations, laplacian_u, false)
            println("Generated mesh!")
            # error("bruh")
            domain_quadratures = AdaptiveMeshSolver.AdaptiveQuadrature(meshes, 8, 17)
            boundary_quadratures = [AdaptiveMeshSolver.getBoundaryQuadrature(mesh, 18) for mesh in meshes[2:end]]
            # AdaptiveMeshSolver.showMeshes(meshes)
            # println(meshes[2])
            # AdaptiveMeshSolver.showMesh(meshes[1], [[-0.18906250000000005, -0.30550088025258804], [-0.20625000000000004, -0.48125000000000007]])
            # error("HI")
            f_vals = stack(laplacian_u.(AdaptiveMeshSolver.target_points(domain_quadratures)))

            vol_pot = AdaptiveMeshSolver.adaptive_volume_potential(; 
                op=op, 
                source=domain_quadratures, 
                compression=(method = :fmm, tol=1e-14)
            )            
            potentials = vol_pot * f_vals

            target = Vector{SVector{2, Float64}}()
            multiplicative_terms = []
            for (i, quadrature) in enumerate(domain_quadratures)
                points = [SVector{2, Float64}(q.coords[1], q.coords[2]) for q in quadrature]
                append!(target, points)
            end
            
            # count = 1
            # for (i, quadrature) in enumerate(domain_quadratures)
            #     l = length(quadrature)
            #     terms = [i >= count && i < count+l ? :inside : :outside for i in 1:length(target)]
            #     push!(multiplicative_terms, terms)
            #     count += l
            # end
            # potentials = AdaptiveMeshSolver.calculateVolumePotential(domain_quadratures, meshes, laplacian_u, target, multiplicative_terms, true)

            for quad in boundary_quadratures
                S, D = Inti.single_double_layer(;
                    op,
                    # AdaptiveMeshSolver.target_points(domain_quadratures),
                    target,
                    source = quad,
                    compression = (method = :none, ), 
                    correction = (method = :dim, target_location = :inside, maxdist = Inf)
                )

                γ₀u = map(q -> u(q.coords), quad)
                γ₁u = map(q -> du(q.coords, q.normal), quad)
                
                contribution = S*γ₁u - D*γ₀u
                potentials += contribution
            end
            errors = abs.(potentials - u.(target))
            # @show errors[1:250]
            # @show argmax(errors)
            # @show errors[argmax(errors)]
            # @show target[argmax(errors)]
            n = length(errors)
            L2_error = sqrt(1/n * sum(errors.^2))
            max_error = maximum(errors)
            @show L2_error
            @show max_error
            # AdaptiveMeshSolver.showErrorMesh(meshes, target, errors)
        end
    end

    function test_simple_quadtree_greens_third_identity_quadratic()
        @testset "Greens Third Identity, u=x^2+y^2" begin
            op = Inti.Laplace(; dim=2)

            # compute exact solution
            u = (x) -> x[1]^2 + x[2]^2
            du = (x, normal) -> dot((2*x[1], 2*x[2]), normal)

            laplacian_u = (x) -> 4.0

            # now create meshes
            
            
            println("Generated mesh!")
            # error("bruh")
            

            parametrizations::Vector{Vector{Function}} = [[(x) -> (cos(x*2*pi), sin(x*2*pi))]]
            meshes = AdaptiveMeshSolver.createQuadtreeMesh(parametrizations, laplacian_u, false)
            # AdaptiveMeshSolver.showMesh(meshes[1], [[0.5499999999999999, 0.275], [0.6875, 0.27499999999999997], [0.55, 0.4124999999999999], [0.6875, 0.4124999999999999]])
            AdaptiveMeshSolver.showMeshes(meshes)
            domain_quadratures = AdaptiveMeshSolver.AdaptiveQuadrature(meshes, 8, 17)
            f_vals = stack(laplacian_u.(AdaptiveMeshSolver.target_points(domain_quadratures)))
            vol_pot = AdaptiveMeshSolver.adaptive_volume_potential(; 
                op=op, 
                source=domain_quadratures, 
                compression=(method = :fmm, tol=1e-14)
            )
            potentials = vol_pot * f_vals

            boundary_quadratures = [AdaptiveMeshSolver.getBoundaryQuadrature(mesh, 18) for mesh in meshes[2:end]]

            target = Vector{SVector{2, Float64}}()
            multiplicative_terms = []
            for (i, quadrature) in enumerate(domain_quadratures)
                points = [SVector{2, Float64}(q.coords[1], q.coords[2]) for q in quadrature]
                append!(target, points)
            end
            
            for quad in boundary_quadratures
                S, D = Inti.single_double_layer(;
                    op,
                    # AdaptiveMeshSolver.target_points(domain_quadratures),
                    target,
                    source = quad,
                    compression = (method = :none, ), 
                    correction = (method = :dim, target_location = :inside, maxdist = Inf)
                )

                γ₀u = map(q -> u(q.coords), quad)
                γ₁u = map(q -> du(q.coords, q.normal), quad)
                
                contribution = S*γ₁u - D*γ₀u
                potentials += contribution
            end
            errors = abs.(potentials - u.(target))
            n = length(errors)
            L2_error = sqrt(1/n * sum(errors.^2))
            max_error = maximum(errors)
            @show L2_error
            @show max_error
            AdaptiveMeshSolver.showErrorMesh(meshes, target, errors)
        end
    end

    function test_simple_quadtree_greens_third_identity_sin_term()
        @testset "Greens Third Identity, u=sin(kπx)sin(kπy), k=0.25, 0.5, 1.0, 2.0, 4.0" begin
            op = Inti.Laplace(; dim=2)

            # compute exact solution
            u = (x) -> exp(x[1])*cos(x[2]) + log((x[1]-2.0)^2 + x[2]^2)
            du = (x, normal) -> dot((
                exp(x[1])*cos(x[2]) + (2*(x[1]-2)) / ((x[1]-2)^2 + x[2]^2),
                -exp(x[1])*sin(x[2]) + (2*x[2]) / ((x[1]-2)^2 + x[2]^2)
            ), normal)
            laplacian_u = (x) -> 0.0

            # now create meshes
            parametrizations::Vector{Vector{Function}} = [[(x) -> (cos(x*2*pi), sin(x*2*pi))]]
            meshes = AdaptiveMeshSolver.createQuadtreeMesh(parametrizations, laplacian_u)
            # AdaptiveMeshSolver.showMeshes(meshes)

            # create quadratures + get target points
            domain_quadratures = [AdaptiveMeshSolver.getDomainQuadrature(mesh, 4) for mesh in meshes]
            boundary_quadratures = [AdaptiveMeshSolver.getBoundaryQuadrature(mesh, 6) for mesh in meshes[2:end]]
            target = []
            multiplicative_terms = []
            for (i, quadrature) in enumerate(domain_quadratures)
                points = [(q.coords[1], q.coords[2]) for q in quadrature]
                append!(target, points)
            end
            count = 1
            for (i, quadrature) in enumerate(domain_quadratures)
                l = length(quadrature)
                terms = [i >= count && i < count+l ? :inside : :outside for i in 1:length(target)]
                push!(multiplicative_terms, terms)
                count += l
            end
            quad = boundary_quadratures[1]
            S, D = Inti.single_double_layer(;
                op,
                target,
                source = quad,
                compression = (method = :none, ), 
                correction = (method = :dim, target_location = :inside, maxdist = 1.0)
            )

            γ₀u = map(q -> u(q.coords), quad)
            γ₁u = map(q -> du(q.coords, q.normal), quad)
            potentials = S*γ₁u - D*γ₀u
            errors = abs.(potentials - u.(target))
            replace!(errors, 0.0 => 1e-16) # fix exact errors
            # AdaptiveMeshSolver.showErrorMesh(meshes, target, errors)
        end
    end

    function test_simple_quadtree_greens_third_identity_complex_forcing()
        @testset "Greens Third Identity, Complex u" begin
            println("Starting test!")
            σ = 0.08
            op = Inti.Laplace(; dim=2)
            x_0 = 0.0
            y_0 = 0.0

            # compute exact solution
            u = (x) -> exp(-((x[1]-x_0)^2 + (x[2]-y_0)^2)/(2*σ^2))
            du = (x, normal) -> dot((-(x[1]-x_0)/σ^2 * u(x), -(x[2]-y_0)/σ^2 * u(x)), normal)

            laplacian_u = (x) -> (((x[1]-x_0)^2 + (x[2]-y_0)^2)/σ^4 - 2 / σ^2) * u(x)

            # now create meshes
            parametrizations::Vector{Vector{Function}} = [[(x) -> (cos(x*2*pi), sin(x*2*pi))]]
            meshes = AdaptiveMeshSolver.createQuadtreeMesh(parametrizations, laplacian_u, false)
            # AdaptiveMeshSolver.showMesh(meshes[1], [[0.5500000000000002, -0.06875], [0.5671875000000001, -0.06875], [0.5500000000000002, -0.05156250000000009], [0.5671875000000001, -0.05156250000000009]])
            AdaptiveMeshSolver.showMeshes(meshes)
            println("Generated mesh!")
            domain_quadratures = AdaptiveMeshSolver.AdaptiveQuadrature(meshes, 12, 30)
            boundary_quadratures = [AdaptiveMeshSolver.getBoundaryQuadrature(mesh, 18) for mesh in meshes[2:end]]
            f_vals = stack(laplacian_u.(AdaptiveMeshSolver.target_points(domain_quadratures)))

            vol_pot = AdaptiveMeshSolver.adaptive_volume_potential(; 
                op=op, 
                source=domain_quadratures, 
                compression=(method = :fmm, tol=1e-14)
            )            
            for i in 1:5
                @time potentials = vol_pot * f_vals
            end
            @time potentials = vol_pot * f_vals
            target = Vector{SVector{2, Float64}}()
            multiplicative_terms = []
            for (i, quadrature) in enumerate(domain_quadratures)
                points = [SVector{2, Float64}(q.coords[1], q.coords[2]) for q in quadrature]
                append!(target, points)
            end
            
            for quad in boundary_quadratures
                S, D = Inti.single_double_layer(;
                    op,
                    target,
                    source = quad,
                    compression = (method = :none, ), 
                    correction = (method = :dim, target_location = :inside, maxdist = Inf)
                )

                γ₀u = map(q -> u(q.coords), quad)
                γ₁u = map(q -> du(q.coords, q.normal), quad)
                
                contribution = S*γ₁u - D*γ₀u
                potentials += contribution
            end
            errors = abs.(potentials - u.(target))
            # @show errors[1:250]
            # @show errors[81400:end]
            @show maximum(errors)
            @show argmax(errors)
            @show errors[argmax(errors)]
            @show target[argmax(errors)]
            @show length(target)
            @show length([x for x in Inti.elements(meshes[1])])
            n = length(errors)
            L2_error = sqrt(1/n * sum(errors.^2))
            max_error = maximum(errors)
            @show L2_error
            @show max_error

            AdaptiveMeshSolver.showErrorMesh(meshes, target, errors)
        end
    end

    function test_simple_quadtree_greens_third_identity_comparison()
        @testset "Greens Third Identity, Comparison" begin
            println("Starting test!")
            σ = 0.08
            op = Inti.Laplace(; dim=2)
            x_0 = 0.0
            y_0 = 0.0

            # compute exact solution
            u = (x) -> exp(-((x[1]-x_0)^2 + (x[2]-y_0)^2)/(2*σ^2))
            du = (x, normal) -> dot((-(x[1]-x_0)/σ^2 * u(x), -(x[2]-y_0)/σ^2 * u(x)), normal)

            laplacian_u = (x) -> (((x[1]-x_0)^2 + (x[2]-y_0)^2)/σ^4 - 2 / σ^2) * u(x)

            # now create meshes
            # Inti.meshgen on a parametric curve only meshes the 1D curve (no triangles),
            # so the unit disk is triangulated with gmsh instead
            meshsize = 0.01
            gmsh.initialize()
            gmsh.option.setNumber("General.Verbosity", 2)
            gmsh.model.occ.addDisk(0.0, 0.0, 0.0, 1.0, 1.0)
            gmsh.model.occ.synchronize()
            gmsh.option.setNumber("Mesh.MeshSizeMax", meshsize)
            gmsh.model.mesh.generate(2)
            gmsh.model.mesh.setOrder(2) # curved triangles so the boundary matches the circle
            tri_mesh = Inti.import_mesh(; dim=2)
            gmsh.finalize()
            println("Generated mesh!")

            # domain + boundary of the triangle mesh
            Ω = Inti.Domain(e -> Inti.geometric_dimension(e) == 2, tri_mesh)

            # visualize the triangle mesh (each triangle edge sampled through the element map)
            function show_tri_mesh(msh, dom, meshsize)
                Mk = AdaptiveMeshSolver.CairoMakie
                fig = Mk.Figure(; size = (1000, 1000))
                ax = Mk.Axis(fig[1, 1]; aspect = Mk.DataAspect(), title = "Triangle mesh, meshsize = $meshsize")
                ref_edges = [(s -> SVector(s, 0.0)), (s -> SVector(1.0 - s, s)), (s -> SVector(0.0, 1.0 - s))]
                for el in Inti.elements(Inti.view(msh, dom))
                    for edge in ref_edges
                        pts = [Mk.Point2f(el(edge(s))...) for s in range(0.0, 1.0; length = 6)]
                        Mk.lines!(ax, pts; color = :black, linewidth = 0.5)
                    end
                end
                Mk.save(joinpath(@__DIR__, "..", "nice_outputs", "comparison_tri_mesh.png"), fig)
                display(fig)
            end
            # show_tri_mesh(tri_mesh, Ω, meshsize)

            Γ = Inti.boundary(Ω)
            domain_quadrature = Inti.Quadrature(Inti.view(tri_mesh, Ω); qorder = 8)
            boundary_quadrature = Inti.Quadrature(Inti.view(tri_mesh, Γ); qorder = 18)

            target = [SVector{2, Float64}(q.coords[1], q.coords[2]) for q in domain_quadrature]
            f_vals = [laplacian_u(q.coords) for q in domain_quadrature]

            vol_pot = Inti.volume_potential(;
                op,
                target,
                source = domain_quadrature,
                compression = (method = :fmm, tol = 1e-14),
                correction = (method = :dim, target_location = :inside, maxdist = 0.1)
            )
            # >>> VOLUME POTENTIAL OPERATOR APPLICATION <<<
            # (Inti's Laplace kernel satisfies ΔG = -δ, so u = Sγ₁u - Dγ₀u - V[Δu])
            @time potentials = -(vol_pot * f_vals)
            for i in 1:5
                @time potentials = -(vol_pot * f_vals)
            end

            S, D = Inti.single_double_layer(;
                op,
                target,
                source = boundary_quadrature,
                compression = (method = :fmm, tol = 1e-14),
                correction = (method = :dim, target_location = :inside, maxdist = 0.1)
            )
            γ₀u = map(q -> u(q.coords), boundary_quadrature)
            γ₁u = map(q -> du(q.coords, q.normal), boundary_quadrature)
            potentials += S*γ₁u - D*γ₀u

            errors = abs.(potentials - u.(target))
            @show argmax(errors)
            @show target[argmax(errors)]
            n = length(errors)
            L2_error = sqrt(1/n * sum(errors.^2))
            max_error = maximum(errors)
            @show L2_error
            @show max_error

            # AdaptiveMeshSolver.showErrorMesh(meshes, target, errors)
        end
    end
end


@testitem "Greens_Identity: Greens Third Identity, u=x^2-y^2" setup=[Greens_Identity] begin
    Greens_Identity.test_simple_quadtree_greens_third_identity_zero()
end

@testitem "Greens_Identity: Greens Third Identity, u=x^2+y^2" setup=[Greens_Identity] begin
    Greens_Identity.test_simple_quadtree_greens_third_identity_quadratic()
end

@testitem "Greens_Identity: Greens Third Identity, u=sin(kπx)sin(kπy), k=0.25, 0.5, 1.0, 2.0, 4.0" setup=[Greens_Identity] begin
    Greens_Identity.test_simple_quadtree_greens_third_identity_sin_term()
end

@testitem "Greens_Identity: Greens Third Identity, complex u" setup=[Greens_Identity] begin
    Greens_Identity.test_simple_quadtree_greens_third_identity_complex_forcing()
end

@testitem "Greens_Identity: Greens Third Identity, Comparison" setup=[Greens_Identity] begin
    Greens_Identity.test_simple_quadtree_greens_third_identity_comparison()
end