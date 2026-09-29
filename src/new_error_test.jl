using Inti
using Gmsh
using LinearAlgebra
using Meshes
using CairoMakie
using Infiltrator
using Debugger
using FMM2D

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

function createSplines(parametrizations::Vector{Function}; num_points::Int64 = 256)::Tuple{Vector{Int32}, Vector{Int32}}
    first_point_tag = -1
    splines = Vector{Int32}()
    corner_points = Vector{Int32}() # points where one parametrization meets the next; geometric corners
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
        push!(corner_points, point_tags[1])
        if j == length(parametrizations)
            push!(point_tags, first_point_tag)
            # println(point_tags)
        else
            closing_tag = gmsh.model.occ.addPoint(func(1.0)..., 0.0)
            push!(point_tags, closing_tag)
            push!(corner_points, closing_tag)
        end
            # there are parametrizations that follow this one, should be connected in series
        # println(point_tags)
        spline = gmsh.model.occ.addSpline(point_tags)

        push!(splines, spline)
    end
    return splines, corner_points
end

# Square hole, CCW, centered at `center` with half-width `half_width`.
# `fillet_radius = 0.0` gives sharp corners (4 straight edges); any value in
# (0, half_width) replaces each corner with a quarter-circle fillet of that
# radius, so error-vs-corner-sharpness can be swept with one parameter while
# holding everything else (hole size/position, num_points, mesh options)
# fixed. Traced CCW to match the outer boundary's rotational sense -- never
# reverse a hole's orientation, see project memory on the hole-normal bug.
function squareHole(; center::Tuple{Float64,Float64} = (0.0, 0.0),
        half_width::Float64 = 0.25, fillet_radius::Float64 = 0.0)::Vector{Function}
    cx, cy = center
    hw = half_width
    r = fillet_radius
    @assert r >= 0.0 "fillet_radius must be nonnegative"
    @assert r < hw "fillet_radius must be smaller than half_width"

    if r == 0.0
        corners = [(hw, -hw), (hw, hw), (-hw, hw), (-hw, -hw)]
        edges = Vector{Function}()
        for i in 1:4
            p0 = corners[i]
            p1 = corners[i % 4 + 1]
            push!(edges, (t) -> (cx + p0[1] + t * (p1[1] - p0[1]),
                                  cy + p0[2] + t * (p1[2] - p0[2])))
        end
        return edges
    end

    # corner arc centers (inset by r from each true corner) and their CCW
    # angle sweep, in path order starting at the east point of the
    # bottom-right fillet
    br = (hw - r, -hw + r)
    tr = (hw - r, hw - r)
    tl = (-hw + r, hw - r)
    bl = (-hw + r, -hw + r)

    right_edge  = (t) -> (cx + hw,           cy + (-hw + r) + t * (2 * (hw - r)))
    tr_fillet   = (t) -> (cx + tr[1] + r * cos(t * pi / 2),
                           cy + tr[2] + r * sin(t * pi / 2))
    top_edge    = (t) -> (cx + (hw - r) - t * (2 * (hw - r)), cy + hw)
    tl_fillet   = (t) -> (cx + tl[1] + r * cos(pi / 2 + t * pi / 2),
                           cy + tl[2] + r * sin(pi / 2 + t * pi / 2))
    left_edge   = (t) -> (cx - hw,           cy + (hw - r) - t * (2 * (hw - r)))
    bl_fillet   = (t) -> (cx + bl[1] + r * cos(pi + t * pi / 2),
                           cy + bl[2] + r * sin(pi + t * pi / 2))
    bottom_edge = (t) -> (cx + (-hw + r) + t * (2 * (hw - r)), cy - hw)
    br_fillet   = (t) -> (cx + br[1] + r * cos(3 * pi / 2 + t * pi / 2),
                           cy + br[2] + r * sin(3 * pi / 2 + t * pi / 2))

    return [right_edge, tr_fillet, top_edge, tl_fillet,
            left_edge, bl_fillet, bottom_edge, br_fillet]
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

function showMesh(msh, points=[])
    println("Showing mesh!!!")

    Ω = Inti.Domain(e -> Inti.geometric_dimension(e) == 2, msh)
    Ω_msh = @views msh[Ω]
    # Ω_msh = view(msh, Ω)
    # viz(Ω_msh; strokewidth = 1)
    fig = viz(
        Ω_msh;
        segmentsize = 1,
        showsegments = true,
        axis = (aspect = DataAspect(),),
        figure = (; size = (1000, 1000)),
    )
    # fig = Inti.plot(Ω_msh; linewidth=3)
    # fig, ax, plt = plot(Ω_msh; strokewidth = 1, axis = (aspect = DataAspect(),), figure=(; size = (1000, 1000)))
    Γ = Inti.boundary(Ω)
    # Γ = Inti.boundary(Ω)
    if length(keys(Γ)) > 0 # boundary exists
        Γ_msh = @views msh[Γ]
        viz!(Γ_msh; color = :red, segmentsize = 1, showsegments = true)
    end
    if length(points) > 0
        pointset = Meshes.PointSet([Meshes.Point((point[1], point[2])) for point in points])
        # pointset = Point2f.(points)
        viz!(pointset; color = :red, pointsize = 3, showpoints = true)
    end
    display(fig)
end


op = Inti.Laplace(; dim=2)

# compute exact solution
# u = (x) -> x[1]^2 + x[2]^2
# du = (x, normal) -> dot((2*x[1], 2*x[2]), normal)
# laplacian_u = (x) -> 4.0

u = (x) -> x[1]^2
du = (x, normal) -> dot((2*x[1], 0.0), normal)
laplacian_u = (x) -> 2.0

# bands of accuracy do not depend on outside boundary length
# they do not depend on the function (they depend on laplacian_u of course but removing y dependence does nothing)
# bands of accuracy follow the hole placement
# this is with both dim corrections on

# now, create the mesh         
parametrizations::Vector{Function} = [(x) -> (cos(2*x*pi), sin(2*x*pi))]
r = 0.4
offset = 0.0
# parametrizations2::Vector{Function} = [(t) -> (0.25*t, 0.0),
#         (t) -> (0.25+offset*t, 0.25*t),
#         (t) -> ((0.25+offset) + (0.4-offset)*t, 0.25-0.25*t),
#         (t) -> (0.65-0.4*t, -0.25*t),
#         (t) -> (0.25-0.25*t, -0.25+0.25*t)
#     ]
# parametrizations2::Vector{Function} = [(x) -> (cos(2*x*pi)*r+1.0, sin(2*x*pi)*r)]

# fillet_radius = 0.0 -> sharp corners (same shape/error-mode as the pentagon
# above); increase toward (but below) half_width to round the corners and
# see whether the vertex-concentrated / radiate-outward error goes away.
fillet_radius = 0.15
parametrizations2::Vector{Function} = squareHole(;
    center = (0.0, 0.0), half_width = 0.2, fillet_radius = fillet_radius)
gmsh.initialize()
gmsh.option.setNumber("General.Verbosity", 1) 
gmsh.clear()
splines, _ = createSplines(parametrizations)
curve = gmsh.model.occ.addCurveLoop(splines)
splines2, corner_points2 = createSplines(parametrizations2)
curve2 = gmsh.model.occ.addCurveLoop(splines2)
surface = gmsh.model.occ.addPlaneSurface([curve, curve2])
# surface = gmsh.model.occ.addPlaneSurface([curve])
gmsh.model.occ.synchronize()
gmsh.model.addPhysicalGroup(1, splines, -1, "Boundary")
gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 60)
# gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
# MeshSizeFromCurvature is blind to straight-line corners (curvature=0 along a
# straight edge); grade the mesh explicitly at the hole's corner points instead.
corner_mesh_size = 0.01
# gmsh.model.mesh.setSize([(0, pt) for pt in corner_points2], corner_mesh_size)
gmsh.model.mesh.removeDuplicateNodes()
gmsh.model.mesh.generate(2)
mesh = Inti.import_mesh(; dim=2)
gmsh.finalize()
showMesh(mesh)

# create quadratures + get target points
domain = Inti.Domain((e) -> Inti.geometric_dimension(e) == 2, mesh)
domain_mesh = Inti.view(mesh, domain)
domain_quadrature = Inti.Quadrature(domain_mesh; qorder = 8)

boundary = Inti.boundary(domain)
boundary_mesh = Inti.view(mesh, boundary)
boundary_quadrature = Inti.Quadrature(boundary_mesh; qorder = 60)

target = [(q.coords[1], q.coords[2]) for q in domain_quadrature]
# target = [(0.24775673222850345, 0.24046611197113968)]

multiplicative_terms = [:inside for i in 1:length(target)]

# set max dist to Inf, it doesn't matter (always gives back one triangle)
max_dist = Inf
potentials = [0.0 for x in target]
laplacian_points = [laplacian_u(q.coords) for q in domain_quadrature]

# @infiltrate
inside_volume_potential = Inti.volume_potential(; 
    op, 
    target = target, 
    source = domain_quadrature,
    compression = (method = :fmm, tol=1e-14),
    # correction = (method = :adaptive, maxdist = 0.2, atol = 1e-7)
    correction = (method = :dim, maxdist=max_dist, target_location=:inside), 
    # correction = (method = :none, )
)

inside_potentials = inside_volume_potential * laplacian_points
for i in 1:length(inside_potentials)
    potentials[i] = -inside_potentials[i] 
end

S, D = Inti.single_double_layer(;
    op,
    target = target,
    source = boundary_quadrature,
    compression = (method = :fmm, tol=1e-14), 
    # correction = (method = :adaptive, maxdist = 0.1, atol = 1e-4)
    correction = (method = :dim, target_location = :inside, maxdist = max_dist)
    # correction = (method = :none, )
)
γ₀u = map(q -> u(q.coords), boundary_quadrature)
γ₁u = map(q -> du(q.coords, q.normal), boundary_quadrature)
# @show potentials
potentials += S*γ₁u - D*γ₀u
errors = abs.(potentials - u.(target))

# @show layer_potential
# @show u.(target)

function print_min()
    min_point = nothing
    min_point_err = -1.0
    for (i, target_point) in enumerate(target)
        if norm(target_point) < 0.5 && errors[i] > min_point_err
            min_point = target_point
            min_point_err = errors[i]
        end
    end
    @show min_point_err
    @show min_point
end

# print_min()


@show "-----------"
# @show errors
@show maximum(errors)
@show sum(errors) / length(errors)
showErrorMesh(mesh, domain_quadrature, errors)



# No hole
# sdl dim, vol dim: 5.5e-8 max error
# sdl none, vol dim: 0.038 max error, but good on inside
# sdl dim, vol none: error inside each triangle, lower error along triangle boundaries, max error 0.006
# sdl dim, vol none: higher error everywhere with triangle lines, max error 0.04

# hole
# sdl dim, vol dim: fairly uniform error, 1.31e-7 max error
# sdl none, vol dim: high error next to boundaries, max error 0.06
# sdl dim, vol none: increasing error going inwards from outside boundary, max error 0.26
# sdl none, vol none: high error in the inside boundary, max error 0.255

# with no hole and both dim corrections on, we have low error, especially on the internals.
# but with a hole and both dim corrections on, we have higher error everywhere; the error is not internalized to a certain point or something.

# "-----------" = "-----------"
# r = 0.05
# maximum(errors) = 5.389342860873114e-8
# sum(errors) / length(errors) = 3.9616718419436906e-10
# "-----------" = "-----------"
# r = 0.1
# maximum(errors) = 6.600657398436738e-8
# sum(errors) / length(errors) = 1.5409176498920787e-9
# "-----------" = "-----------"
# r = 0.15000000000000002
# maximum(errors) = 9.16832350039698e-8
# sum(errors) / length(errors) = 3.2496540223365255e-9
# "-----------" = "-----------"
# r = 0.2
# maximum(errors) = 1.308044005332576e-7
# sum(errors) / length(errors) = 6.078380525554786e-9
# "-----------" = "-----------"
# r = 0.25
# maximum(errors) = 1.974890480038738e-7
# sum(errors) / length(errors) = 9.631675345271071e-9
# "-----------" = "-----------"
# r = 0.30000000000000004
# maximum(errors) = 3.564812631751124e-7
# sum(errors) / length(errors) = 1.6327535422295945e-8
# "-----------" = "-----------"
# r = 0.35000000000000003
# maximum(errors) = 6.868616142519102e-7
# sum(errors) / length(errors) = 3.21464071680953e-8
# "-----------" = "-----------"
# r = 0.4
# maximum(errors) = 1.4102506500357492e-6
# sum(errors) / length(errors) = 6.96945578476212e-8
# "-----------" = "-----------"
# r = 0.45
# maximum(errors) = 2.279099432955789e-6
# sum(errors) / length(errors) = 1.7115649425521083e-7
# "-----------" = "-----------"
# r = 0.5
# maximum(errors) = 3.128589784573421e-6
# sum(errors) / length(errors) = 3.0252523587199736e-7
# "-----------" = "-----------"
# r = 0.55
# maximum(errors) = 5.483220439694847e-6
# sum(errors) / length(errors) = 5.868914702405936e-7
# "-----------" = "-----------"
# r = 0.6000000000000001
# maximum(errors) = 9.204495499570697e-6
# sum(errors) / length(errors) = 1.2666297416186257e-6
# "-----------" = "-----------"
# r = 0.65
# maximum(errors) = 1.2848268800214058e-5
# sum(errors) / length(errors) = 2.1377620727031544e-6
# "-----------" = "-----------"
# r = 0.7000000000000001
# maximum(errors) = 1.414986734971091e-5
# sum(errors) / length(errors) = 3.5427482942633676e-6
# "-----------" = "-----------"
# r = 0.75
# maximum(errors) = 2.333112397412407e-5
# sum(errors) / length(errors) = 6.564214575494591e-6
# "-----------" = "-----------"
# r = 0.8
# maximum(errors) = 3.6591312779776786e-5
# sum(errors) / length(errors) = 1.1442593125123956e-5
# "-----------" = "-----------"
# r = 0.8500000000000001
# maximum(errors) = 5.388651731408345e-5
# sum(errors) / length(errors) = 1.970504439747077e-5
# "-----------" = "-----------"
# r = 0.9
# maximum(errors) = 0.00011213415900690471
# sum(errors) / length(errors) = 4.127811430848899e-5
# "-----------" = "-----------"
# r = 0.9500000000000001
# maximum(errors) = 0.00020589940767390402
# sum(errors) / length(errors) = 0.00012190403215080356
# Showing error mesh!!!

# so another key fact: as hole size grows, error grows quickly with both dim corrections
# but this could have many causes.

# another thing: laplacian of func is uniform, function radiates outwards. Yet, with volume dim correction removed,
# (so just sdl correction applied), error radiates outwards from the hole. But with no corrections applied, error still radiates outwards from
# the hole? where could this error come from?
# also, ring at r=1 from the hole center has low error, increases outwards from that. This is not related to the function itself.