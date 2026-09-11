using Inti
using Gmsh
using LinearAlgebra
using Meshes
using CairoMakie

function distance(a, b)
    return sqrt((a[1] - b[1])^2 + (a[2] - b[2])^2)
end

function getBoundaryPoints(parametrization::Function, num_points::Int64)::Vector{Tuple{Float64, Float64}}
    boundary = Vector{Tuple{Float64, Float64}}()
    for t in range(0, stop=1, length=num_points+1)[1:end-1]
        point = parametrization(t)
        push!(boundary, point)
    end
    return boundary
end

function createSplines(parametrizations::Vector{Function}; num_points::Int64 = 16)::Vector{Int32}
    first_point_tag = -1
    splines = Vector{Int32}()
    for (j, func) in enumerate(parametrizations)
        points = getBoundaryPoints(func, num_points)
        # println("-----")
        # println(points)
        point_tags = Vector{Int32}()
        for point in points
            # println(point)
            point_tag = gmsh.model.occ.addPoint(point..., 0.0)
            if first_point_tag == -1
                first_point_tag = point_tag
            end
            push!(point_tags, point_tag)
            # println(point)
        end
        if j == length(parametrizations)
            push!(point_tags, first_point_tag)
            # println(point_tags)
        else
            push!(point_tags, gmsh.model.occ.addPoint(func(1.0)..., 0.0))
        end
            # there are parametrizations that follow this one, should be connected in series
        # println(point_tags)
        spline = gmsh.model.occ.addSpline(point_tags)
        
        push!(splines, spline)
    end
    return splines
end

function showErrorMesh(mesh, quadrature_points, errors)
    println("Showing error mesh!!!")
    quadtree_dom = Inti.Domain((e) -> Inti.geometric_dimension(e) == 2, mesh)
    # quadtree_mesh = view(meshes[1], quadtree_dom)
    quadtree_mesh = @views mesh[quadtree_dom]

    # quadrature_pointset = Point2f.(quadrature_points)
    xs, ys = ([q.coords[i] for q in quadrature_points] for i in 1:2)
    colors = log10.(errors .+ 1e-16)

    fig, ax, plt = tricontourf(
        xs, ys, colors; 
        colormap = :inferno, 
        levels = 20, 
        axis = (aspect = DataAspect(),), 
        figure = (; size = (1000, 1000))
    )
    Colorbar(fig[1, 2]; colormap = :inferno, colorrange = (minimum(colors), maximum(colors)), label = "log_{10} of error")
    
    display(fig)

    return
end

op = Inti.Laplace(; dim=2)

# compute exact solution
u = (x) -> x[1]^2 + x[2]^2
du = (x, normal) -> dot((2*x[1], 2*x[2]), normal)

laplacian_u = (x) -> 4.0

# now, create the mesh         
parametrizations::Vector{Function} = [(x) -> (cos(2*x*pi), sin(2*x*pi))]

parametrizations2::Vector{Function} = [(x) -> (cos(-2*x*pi)*0.2, sin(-2*x*pi)*0.2)]
gmsh.initialize()
gmsh.option.setNumber("General.Verbosity", 1) 
gmsh.clear()
splines = createSplines(parametrizations)
curve = gmsh.model.occ.addCurveLoop(splines)
splines2 = createSplines(parametrizations2)
curve2 = gmsh.model.occ.addCurveLoop(splines2)
surface = gmsh.model.occ.addPlaneSurface([curve, curve2])
# surface = gmsh.model.occ.addPlaneSurface([curve])
gmsh.model.occ.synchronize()
gmsh.model.addPhysicalGroup(1, splines, -1, "Boundary")
gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 30)
gmsh.model.mesh.removeDuplicateNodes()
gmsh.model.mesh.generate(2)
mesh = Inti.import_mesh(; dim=2)
gmsh.finalize()

# create quadratures + get target points
domain = Inti.Domain((e) -> Inti.geometric_dimension(e) == 2, mesh)
domain_mesh = Inti.view(mesh, domain)
domain_quadrature = Inti.Quadrature(domain_mesh; qorder = 8)

boundary = Inti.boundary(domain)
boundary_mesh = Inti.view(mesh, boundary)
boundary_quadrature = Inti.Quadrature(boundary_mesh; qorder = 60)

target = [(q.coords[1], q.coords[2]) for q in domain_quadrature]

multiplicative_terms = [:inside for i in 1:length(target)]

# set max dist to Inf, it doesn't matter (always gives back one triangle)
max_dist = Inf
potentials = [0.0 for x in target]
laplacian_points = [laplacian_u(q.coords) for q in domain_quadrature]

inside_volume_potential = Inti.volume_potential(; 
    op, 
    target = target, 
    source = domain_quadrature,
    compression = (method = :none, ),
    # correction = (method = :adaptive, maxdist = 0.15, atol = 1e-6)
    correction = (method = :dim, maxdist=max_dist, target_location=:inside), 
)

inside_potentials = inside_volume_potential * laplacian_points
for i in 1:length(inside_potentials)
    potentials[i] = -inside_potentials[i] 
end

S, D = Inti.single_double_layer(;
    op,
    target = target,
    source = boundary_quadrature,
    compression = (method = :none, ), 
    # correction = (method = :adaptive, maxdist = 0.15, atol = 1e-6)
    correction = (method = :dim, target_location = :inside, maxdist = Inf)
)
γ₀u = map(q -> u(q.coords), boundary_quadrature)
γ₁u = map(q -> du(q.coords, q.normal), boundary_quadrature)
potentials += S*γ₁u - D*γ₀u

errors = abs.(potentials - u.(target))

showErrorMesh(mesh, domain_quadrature, errors)

σ = 1 / 2
xs = ntuple(i -> 3, 2)
@show xs
T = Inti.default_density_eltype(op)
c = rand(T)
u = (qnode) -> Inti.SingleLayerKernel(op)(qnode, xs) * c
dudn = (qnode) -> Inti.AdjointDoubleLayerKernel(op)(qnode, xs) * c
γ₀u = map(u, boundary_quadrature)
γ₁u = map(dudn, boundary_quadrature)
Smat = Inti.assemble_matrix(Inti.IntegralOperator(Inti.SingleLayerKernel(op), target, boundary_quadrature))
Dmat = Inti.assemble_matrix(Inti.IntegralOperator(Inti.DoubleLayerKernel(op), target, boundary_quadrature))
S, D = Inti.single_double_layer(;
    op,
    target = target,
    source = boundary_quadrature,
    compression = (method = :none, ), 
    correction = (method = :dim, target_location = :inside, maxdist = Inf)
)
e0 = Smat * γ₁u - Dmat * γ₀u
e1 = S*γ₁u - D*γ₀u

pot_error = abs.(e0-e1)
showErrorMesh(mesh, domain_quadrature, pot_error)

# @test norm(e0, Inf) > norm(e1, Inf)
# @test norm(e1, Inf) < rtol1