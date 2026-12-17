# Project Requirements:
# - Look into p4est for managing the quadtree
# - Create a simple test for the solver with a known analytical solution 
#   to compare to on the region [0,1] x [0,1]
# - Create algorithm for seeing if quad should be refined, based on 
#   function values with chebyshev points
# - Create heatmap display for integral error at different levels of 
#   quadtree depth, generally create multiple methods of display

@enum GEOS null=0 cut=1 regular=2 contains=3 outside=4

p = 12 # deg of interpolating polys for function refinement
len = 2^30# size of default quadtree
contain_tol = 1e-15
curvature_size = 50

mesh_len = -1.0
num_boundaries = -1
bndry_mesh_points = []
bndry_mesh_orientations = []
bndry_mesh_splines = []
global delta = 0.1
global eps = 0.25
global const forcing = Ref{Function}((x) -> 0)


const max_num_boundaries = 16

struct geo_dom_data
    GEO::GEOS
    DOM::NTuple{max_num_boundaries, Int32}
    PARENT_GEO::GEOS
    PARENT_DOM::NTuple{max_num_boundaries, Int32}
end

tol = 1e-14
# tol = 8e-15

function treeToCoords(x, y)
    # right now just converts to unit square. change later lol
    bounds[1][1]+x/len*mesh_len, bounds[1][2]+y/len*mesh_len
end

function ResolvedSourceCheby(Q, f, tol)
    # first, get coefficients of interpolant into c
    coord = P4estTypes.coordinates(Q)
    width = len / 2^P4estTypes.level(Q)
    lb = treeToCoords(coord[1], coord[2])
    ub = treeToCoords(coord[1] + width, coord[2] + width)
    x = chebpoints((p, p), lb, ub)
    chebpoly = chebinterp(f.(x), lb, ub, tol=0)
    c = chebpoly.coefs
    c_size = size(c)[1]
    # then, calculate error
    E = 0
    for i  = 1:c_size
        E += abs(c[i, c_size]) + abs(c[c_size, i])
    end
    if E / (2p) < tol
    # if E < tol
        true
    else
        false
    end
end

function QuadToCoords(quadrant)
    coord = P4estTypes.coordinates(quadrant)
    level = P4estTypes.level(quadrant)
    width = mesh_len / 2^level
    tl = treeToCoords(coord[1], coord[2])
    tr = (tl[1]+width, tl[2])
    bl = (tl[1], tl[2]+width)
    br = (tl[1]+width, tl[2]+width)
    return [tl, tr, br, bl]
end

function classifyQuad(quadrant, boundaries, orientations)
    GEO = regular
    DOM = Set()
    BiQ = [[] for boundary in boundaries]
    QiB = [[] for boundary in boundaries]
    quad = QuadToCoords(quadrant)
    for (i, boundary) in enumerate(boundaries)
        for boundary_point in boundary
            bndry_contains = PolygonAlgorithms.contains(quad, boundary_point, atol=0.0)
            push!(BiQ[i], bndry_contains)
        end
        for quad_point in quad
            bndry_contains = PolygonAlgorithms.contains(boundary, quad_point, atol=0.0)
            orient_bool = orientations[i] > 0 ? false : true
            push!(QiB[i], xor(bndry_contains, orient_bool))
        end
    end
    for (i, boundary) in enumerate(boundaries)
        # if no quad points are in the boundary and some boundary point is not in the quad
        if !any(QiB[i])
            GEO = outside
            DOM = i
            return GEO, DOM
        end
    end
    # now deal with quadrants that are partially inside bdry
    for (i, boundary) in enumerate(boundaries)
        # if any boundary point is in the quadrant, it is cut
        BiQ_cond = any(BiQ[i])
        # if any quadrant point is not in the boundary, it is cut
        QiB_cond = !all(QiB[i])
        if BiQ_cond || QiB_cond
            GEO = cut
            DOM = i
            # but if all boundary points are in the quadrant, it is contains
            if all(BiQ[i])
                GEO = contains
            end
            break
        end
    end
    if P4estTypes.level(quadrant) == 0
        return GEO, DOM
    end
    (parent_GEO, parent_DOM) = getParentData(quadrant)
    if length(parent_DOM) > 0
        if GEO == regular
            DOM = classifyQuadDomainClose(quadrant, boundaries)
        end
    end
    return GEO, DOM
end

function getParentData(quadrant)
    if P4estTypes.level(quadrant) == 0
        error("Level 0 quad is asking for ParentData, ensure starting quad encompasses the whole mesh boundary")
    end
    geo_dom_struct = P4estTypes.unsafe_loaduserdata(quadrant, geo_dom_data)
    GEO = geo_dom_struct.PARENT_GEO
    DOM = Set(geo_dom_struct.PARENT_DOM)
    delete!(DOM, -1)
    return GEO, DOM
end

function checkNearbyCorners(quad, h, point)
    for k in 2:4
        dist = distance(quad[k], point)
        if dist < (1+delta)*h
            return true
        end
    end
    return false
end

function classifyQuadDomainClose(quadrant, boundaries)
    DOM = []
    quad = QuadToCoords(quadrant)
    max_quad_len = distance(quad[1], quad[3]) # corner to corner distance

    for (i, boundary) in enumerate(boundaries)
        # first, initial pass for the first quadrant point
        for (j, point) in enumerate(boundary)
            dist = distance(quad[1], point)
            # now calc h
            h = get_h(boundary, j)
            # end if close to boundary
            if dist < (1+delta)*h
                push!(DOM, i)
                break
            end
            # if the point is almost close to the quad, check the other corners
            if dist < (1+delta)*h + max_quad_len
                if checkNearbyCorners(quad, h, point)
                    push!(DOM, i)
                    break
                end
            end
        end
    end
    
    return DOM
end

function get_h(boundary, j)
    boundary_len = length(boundary)
    if j > 1 && j < boundary_len
        return (distance(boundary[j-1], boundary[j]) + distance(boundary[j], boundary[j+1]))/2
    elseif j == 1
        return (distance(boundary[boundary_len], boundary[j]) + distance(boundary[j], boundary[j+1]))/2
    elseif j == boundary_len
        return (distance(boundary[j-1], boundary[j]) + distance(boundary[j], boundary[1]))/2
    end
end

function get_GEO_DOM(quadrant)
    geo_dom_struct = P4estTypes.unsafe_loaduserdata(quadrant, geo_dom_data)
    GEO = geo_dom_struct.GEO
    DOM = Set(geo_dom_struct.DOM)
    delete!(DOM, -1)
    return GEO, DOM
end

# !!! ADD TO THIS LATER AS WE DEAL WITH HARDER BOUNDARIES !!! #
function refinementStage(forest, treeid, quadrant)
    GEO, DOM = get_GEO_DOM(quadrant)
    quad_level = P4estTypes.level(quadrant)
    quad_coords = QuadToCoords(quadrant)
    formatted_coords = [quad_coords[1][1], quad_coords[3][1], quad_coords[1][2], quad_coords[3][2]]
    if GEO == regular
        if ~ResolvedSourceCheby(quadrant, forcing[], tol)
            return true
        end
        if length(DOM) == 0
            return false
        end
    elseif GEO == outside
        return false
    elseif GEO == contains
        return true
    end
    # now the quad is either cut or regular and close to a boundary
    # so we check further
    for j in DOM
        boundary = bndry_mesh_points[j]
        # loop through close boundaries
        for (i, point) in enumerate(boundary)
            dist = minimum(distance(point, quad_coords[k]) for k in 1:4)
            local_h = get_h(boundary, i)
            quad_h = distance(quad_coords[1], quad_coords[2])
            max_quad_h = distance(quad_coords[1], quad_coords[3])

            # if the quad is close to the boundary and a similar size to the
            # boundary discretization, then possibly refine
            if ((dist < (1+delta)*local_h + max_quad_h) 
                && (quad_h > (1+eps) * local_h))
                return (GEO != regular || dist < (1+delta)*local_h)
            end
        end
    end
    return false
end

function coarsenStage(forest, treeid, siblings)
    # first, we must get the GEO value of each of the siblings
    for quadrant in siblings
        GEO, DOM = get_GEO_DOM(quadrant)
        if GEO == regular
            return false
        end
    end
    return true
end

function initializeQuadrant(forest, treeid, quadrant)
    # classifyQuad should NEVER RUN if quadrant doesn't have parent data defined!!!
    GEO, DOM = classifyQuad(quadrant, bndry_mesh_points, bndry_mesh_orientations)
    # parent is (939524096, 536870912) level 4
    # child is (973078528, 536870912) level 5
    DOM_list = [x for x in DOM] 
    DOM_list = vcat(DOM_list, [-1 for i in 1:max_num_boundaries-length(DOM_list)])
    null_list = NTuple{max_num_boundaries, Int32}([-1 for i in 1:max_num_boundaries])
    DOM_NTuple = NTuple{max_num_boundaries, Int32}(DOM_list)
    geo_dom_val = geo_dom_data(GEO, DOM_NTuple, null, null_list)
    P4estTypes.unsafe_storeuserdata!(quadrant, geo_dom_val)
end

function replaceQuadrant(forest, treeid, outgoing, incoming)
    if length(outgoing) == 1 && length(incoming) > length(outgoing)
        parent_GEO, parent_DOM = get_GEO_DOM(outgoing[1])
        DOM_list = [x for x in parent_DOM] 
        DOM_list = vcat(DOM_list, [-1 for i in 1:max_num_boundaries-length(DOM_list)])
        null_list = NTuple{max_num_boundaries, Int32}([-1 for i in 1:max_num_boundaries])
        parent_DOM_NTuple = NTuple{max_num_boundaries, Int32}(DOM_list)
        for quadrant in incoming
            geo_dom_val_tmp = geo_dom_data(null, null_list, parent_GEO, parent_DOM_NTuple)
            P4estTypes.unsafe_storeuserdata!(quadrant, geo_dom_val_tmp)
            GEO, DOM = classifyQuad(quadrant, bndry_mesh_points, bndry_mesh_orientations)
            DOM_list = [x for x in DOM] 
            DOM_list = vcat(DOM_list, [-1 for i in 1:max_num_boundaries-length(DOM_list)])
            DOM_NTuple = NTuple{max_num_boundaries, Int32}(DOM_list)
            geo_dom_val = geo_dom_data(GEO, DOM_NTuple, parent_GEO, parent_DOM_NTuple)
            P4estTypes.unsafe_storeuserdata!(quadrant, geo_dom_val)
        end
    elseif length(incoming) == 1 && length(incoming) < length(outgoing)
        GEO, DOM = classifyQuad(incoming[1], bndry_mesh_points, bndry_mesh_orientations)
        DOM_list = [x for x in DOM] 
        DOM_list = vcat(DOM_list, [-1 for i in 1:max_num_boundaries-length(DOM_list)])
        DOM_NTuple = NTuple{max_num_boundaries, Int32}(DOM_list)
        # now just associate parent_DOM with all boundaries of the outgoing doms
        # TO BE CLEAR: THIS IS NOT FINISHED! NEED BETTER SYSTEM FOR GEO ASSOCIATION
        # BUT DOM IS THE ONLY THING NEEDED NOW SO ONLY DOING THAT
        parent_DOM = Set{Int32}()
        for quadrant in outgoing
            child_GEO, child_DOM = get_GEO_DOM(quadrant)
            union!(parent_DOM, child_DOM)
        end
        parent_DOM_list = [x for x in parent_DOM] 
        parent_DOM_list = vcat(parent_DOM_list, [-1 for i in 1:max_num_boundaries-length(parent_DOM_list)])
        parent_DOM_NTuple = NTuple{max_num_boundaries, Int32}(parent_DOM_list)
        geo_dom_val = geo_dom_data(GEO, DOM_NTuple, null, parent_DOM_NTuple)
        P4estTypes.unsafe_storeuserdata!(incoming[1], geo_dom_val)
    end
end

function getInternalBoundaryPoints(tree)
    # new algorithm idea:
    # 1. get all edges of quads in the boundary strip, add to a set (won't be too many)
    # 2. filter such that we only have edges of quads that are also in the regular region of the quadtree
    # 3. 
    
    function roundEdge(p1, p2)::Tuple{Tuple{Float64, Float64}, Tuple{Float64, Float64}}
        r_p1 = (round(p1[1], digits=12)+0.0, round(p1[2], digits=12)+0.0)
        r_p2 = (round(p2[1], digits=12)+0.0, round(p2[2], digits=12)+0.0)
        return (r_p1, r_p2)
    end

    function getPossibleBoundaryEdges(coords)
        short_edges = Vector{Tuple{Tuple{Float64, Float64}, Tuple{Float64, Float64}}}()
        long_edges = Vector{Tuple{Tuple{Float64, Float64}, Tuple{Float64, Float64}}}()
        # only reversed edges are possible for these boundaries
        for i in 1:4
            p1 = coords[i]
            p2 = coords[mod1(i+1, 4)]
            x_len = p2[1] - p1[1]
            y_len = p2[2] - p1[2]
            midpoint = ((p1[1]+p2[1])/2.0, (p1[2]+p2[2])/2.0)
            left_outside = (p1[1]-x_len, p1[2]-y_len)
            right_outside = (p2[1]+x_len, p2[2]+y_len)
            # note: could be errors based on floating point approx here
            tmp_short_edges = [roundEdge(p2, p1), roundEdge(p2, midpoint), roundEdge(midpoint, p1)]
            tmp_long_edges = [roundEdge(right_outside, p1), roundEdge(p2, left_outside)]
            # println(tmp_edges)
            # tmp_edges = [roundEdge(p2, p1), roundEdge(p2, midpoint), roundEdge(midpoint, p1)]
            append!(short_edges, tmp_short_edges)
            append!(long_edges, tmp_long_edges)
        end
        return short_edges, long_edges
    end

    function getPossibleDomainEdges(coords)
        edges = Vector{Tuple{Tuple{Float64, Float64}, Tuple{Float64, Float64}}}()
        # only reversed edges are possible for these boundaries
        for i in 1:4
            p1 = coords[i]
            p2 = coords[mod1(i+1, 4)]
            midpoint = ((p1[1]+p2[1])/2.0, (p1[2]+p2[2])/2.0)
            tmp_edges = [roundEdge(p1, p2), roundEdge(p1, midpoint), roundEdge(midpoint, p2)]
            append!(edges, tmp_edges)
        end
        return edges
    end

    function addNextEdge(good_edges, edge_connections; remove_elements = true)::Bool
        # returns the next point
        found_edge = false
        for edge in good_edges
            if distance(edge[1], edge_connections[end]) < 1e-10 && distance(edge[2], edge_connections[end-1]) >= 1e-10
                push!(edge_connections, edge[2])
                if remove_elements
                    pop!(good_edges, edge)
                end
                found_edge = true
                break
            elseif distance(edge[2], edge_connections[end]) < 1e-10 && distance(edge[1], edge_connections[end-1]) >= 1e-10
                push!(edge_connections, edge[1])
                if remove_elements
                    pop!(good_edges, edge)
                end
                found_edge = true
                break
            end
        end
        return found_edge
    end
    
    function getFirstPoints(good_edges)
        start_edge = first(good_edges)
        edge_connections = [start_edge[2], start_edge[1]] # so this goes in reverse now
        found_edge = addNextEdge(good_edges, edge_connections; remove_elements = false)
        while found_edge
            found_edge = addNextEdge(good_edges, edge_connections; remove_elements = false)
            if edge_connections[1] == edge_connections[end]
                # then this is a loop, any point works, just return something
                break 
            end
        end
        # then final element will be the start
        return edge_connections[end], edge_connections[end-1]
    end

    edge_list = Vector{Vector{Tuple{Float64, Float64}}}()
    # first pass, get regular edges
    regular_edges = Set{Tuple{Tuple{Float64, Float64}, Tuple{Float64, Float64}}}()
    for quad in tree
        GEO, DOM = get_GEO_DOM(quad)
        if GEO == regular && length(DOM) == 0
            coords = QuadToCoords(quad)
            for i in 1:4
                p1 = coords[i]
                p2 = coords[mod1(i+1, 4)]
                edge = roundEdge(p1, p2)
                # rev_edge = roundEdge(p2, p1)
                push!(regular_edges, edge)
                # push!(regular_edges, rev_edge)
            end
        end
    end
    edge_list_associations = []
    for boundary in 1:num_boundaries
        # second pass, filter by boundary info
        good_edges = Set{Tuple{Tuple{Float64, Float64}, Tuple{Float64, Float64}}}()
        for quad in tree
            GEO, DOM = get_GEO_DOM(quad)
            if (GEO == regular && boundary in DOM || GEO == cut && boundary in DOM)
            # if (GEO == regular && length(boundary) > 0) || (GEO == cut && length(boundary) > 0)
                coords = QuadToCoords(quad)
                short_edges, long_edges = getPossibleBoundaryEdges(coords)
                skip_tag = false
                for edge in short_edges
                    if edge in regular_edges
                        push!(good_edges, edge)
                    end
                end
                for (j, edge) in enumerate(long_edges)
                    side = Int64(ceil(j/2))-1
                    if edge in regular_edges
                        push!(good_edges, short_edges[3*side+1])
                    end
                end
            end
        end
        # showEdgeList(good_edges)
        # final pass, reconnect large edges. should be very quick
        for quad in tree
            GEO, DOM = get_GEO_DOM(quad)
            if GEO == regular && length(DOM) == 0
                coords = QuadToCoords(quad)
                edges = getPossibleDomainEdges(coords)
                for j in 0:3
                    if edges[3*j+2] in good_edges && edges[3*j+3] in good_edges
                        pop!(good_edges, edges[3*j+2])
                        pop!(good_edges, edges[3*j+3])
                        push!(good_edges, edges[3*j+1])
                    end
                end
            end
        end
        # then connect edges
        
        # ts is too long!!
        n = length(good_edges)
        # println(n)
        edge_connection_list = Vector{Vector{Tuple{Float64, Float64}}}()
        while length(good_edges) > 0
            og_len = length(good_edges)
            k = 0
            edge_connections = [getFirstPoints(good_edges)...]
            if Tuple(edge_connections) in good_edges
                pop!(good_edges, Tuple(edge_connections))
            end

            found_edge = true
            while found_edge
                # println("----")
                # println(edge_connections)
                found_edge = addNextEdge(good_edges, edge_connections)
                k += 1
                if k > n
                    println(edge_connections)
                    error("stop infinite loop")
                end
            end
            push!(edge_connection_list, edge_connections)
            if length(good_edges) == og_len
                println(length(good_edges))
                error("no change in length")
            end
        end
        append!(edge_list_associations, [boundary for x in 1:length(edge_connection_list)])
        append!(edge_list, edge_connection_list)
    end
    # now associate edge sets with each other if they are open
    final_edge_list_associations = []
    final_edge_list = []
    for (i, edge_set) in enumerate(edge_list)
        if distance(edge_set[1], edge_set[end]) <= 1e-10
            push!(final_edge_list_associations, [edge_list_associations[i]])
            push!(final_edge_list, edge_set[1:end-1])
            continue
        end
        # otherwise, set must be open

        # suppose separated quadtree. then we have three edge sets, each associated with the same boundary
        # suppose hole close to quadtree. Then we have two edge sets, one associated with each boundary, that should be combined into one.
        found_before = false
        for association_set in final_edge_list_associations
            if edge_list_associations[i] in association_set && length(association_set) > 1
                found_before = true
            end
        end
        if found_before
            continue
        end
        edge_list_association = [i]
        j = 1
        repeat = true
        count = 0
        while repeat && count < length(edge_list)
            repeat = false
            for (j, other_edge_set) in enumerate(edge_list)
                break_k = false
                for k in 1:5
                    # check first few elements of the next one for distance then cut off there
                    if distance(edge_set[end], other_edge_set[k]) <= 1e-10
                        if !(edge_list_associations[j] in edge_list_association)
                            push!(edge_list_association, edge_list_associations[j])
                        end
                        append!(edge_set, other_edge_set[k+1:end])
                        repeat = true
                        if distance(edge_set[1], edge_set[end]) <= 1e-10
                            repeat = false
                        end
                        break_k = true
                        break
                    end
                end
                if break_k
                    break
                end
            end
            count += 1
        end
        push!(final_edge_list_associations, edge_list_association)
        push!(final_edge_list, edge_set[1:end-1])
    end
    # for edge_set in final_edge_list
    #     showEdgeList(edge_set)
    # end
    # println(final_edge_list)
    # for i in 1:length(final_edge_list[1])
    #     if distance(final_edge_list[1][i], final_edge_list[1][mod1(i+1, length(final_edge_list[1]))]) < 1e-8
    #         println(final_edge_list[1][i])
    #         println(final_edge_list[1][mod1(i+1, length(final_edge_list[1]))])
    #         println(i)
    #     end
    # end
    # println(final_edge_list_associations)
    # error("hi")
    return final_edge_list_associations, final_edge_list
end

function createMeshByGeoFromQuadtree(forest)
    # first is regular + empty dom
    # second is regular + elements in dom
    # third is cut
    # fourth is contains
    # fifth is outside
    # sixth is null
    box_lists = [[] for i in 1:(5 + num_boundaries)]
    for quad in forest[1]
        coords = QuadToCoords(quad)
        GEO, DOM = get_GEO_DOM(quad)
        box = Meshes.Box(coords[1], coords[3])
        if GEO == regular && length(DOM) == 0
            push!(box_lists[1], box)
        elseif GEO == cut
            push!(box_lists[2], box)
        elseif GEO == contains
            push!(box_lists[3], box)
        elseif GEO == outside
            push!(box_lists[4], box)
        elseif GEO == null
            push!(box_lists[5], box)
        elseif GEO == regular && length(DOM) > 0
            push!(box_lists[5+minimum(DOM)], box)
        end
    end
    geometries = []
    for (i, box_list) in enumerate(box_lists)
        if length(box_list) > 0
            push!(geometries, Meshes.GeometrySet(box_list))
        else
            push!(geometries, [])
        end
    end
    return geometries
end

function showGeoQuadtreeMesh(meshes, forest)
    println("Showing GEO Quadtree mesh!")
    geometries = createMeshByGeoFromQuadtree(forest)
    boundary_meshes = [view(mesh, get_boundary(mesh)) for mesh in meshes[2:end]]
    fig = Figure(size = (1000, 1000))
    ax = Axis(fig[1, 1]; aspect = DataAspect(), xticklabelsvisible = false, yticklabelsvisible = false)
    viz!(
        boundary_meshes[1];
        segmentsize = 1,
        showsegments = true,
        color= :red,
        # axis = (aspect = DataAspect(),),
        # figure = (; size = (1000, 1000)),
    )
    
    
    color_vals = [0.8, 0.5, 0, 0.2, 1]
    legend_vals = ["Regular", "Cut", "Contains", "Outside", "Null"]
    for i = 1:num_boundaries
        push!(color_vals, 0.8 - i*(0.2)/num_boundaries)
        push!(legend_vals, string("Regular, boundary ", i))
    end
    legend_elements = []
    legend_labels = []
    colorfier = Colorfy.Colorfier(color_vals)
    colors = Colorfy.colors(colorfier)
    # println(geometries)
    for i in 1:length(geometries)
        if length(geometries[i]) > 0
            push!(legend_elements, PolyElement(color = colors[i], strokecolor = :black, strokewidth = 1))
            push!(legend_labels, legend_vals[i])
            viz!(geometries[i]; color=colors[i], showsegments = true, segmentsize = 1)
        end
    end
    for boundary_mesh in boundary_meshes
        println("Showing a boundary")
        viz!(boundary_mesh; color = :red, segmentsize = 1)
    end    
    axislegend(ax, legend_elements, legend_labels, "GEO Labels", position = :rt; labelsize=30)

    display(fig)
end

function showGeoQuadtreeMesh(forest)
    println("Showing GEO Quadtree mesh!")
    geometries = createMeshByGeoFromQuadtree(forest)
    color_vals = [0.8, 0.5, 0, 0.2, 1]
    for i = 1:num_boundaries
        push!(color_vals, 0.8 - i*(0.2)/num_boundaries)
    end
    colorfier = Colorfy.Colorfier(color_vals)
    colors = Colorfy.colors(colorfier)
    fig = viz(
        geometries[1];
        segmentsize = 1,
        showsegments = true,
        color= colors[1],
        axis = (aspect = DataAspect(),),
        figure = (; size = (1000, 1000)),
    )
    for i in 2:length(geometries)
        if geometries[i] != []
            viz!(geometries[i]; color=colors[i], showsegments = true, segmentsize = 1)
        end
    end
    for boundary in bndry_mesh_points
        for point in boundary
            viz!(Meshes.Point(point...), color=:red, pointsize=6, showpoints=true)
        end
    end
    display(fig)
end

function getBoundaryPoints(parametrization::Function, num_points::Int64)::Vector{Tuple{Float64, Float64}}
    boundary = Vector{Tuple{Float64, Float64}}()
    for t in range(0, stop=1, length=num_points+1)[1:end-1]
        point = parametrization(t)
        push!(boundary, point)
    end
    return boundary
end

function getMeshBounds(boundary_parametrizations::Vector{Function})::Tuple{Tuple{Float64, Float64}, Tuple{Float64, Float64}}
    lb = [Inf, Inf]
    ub = [-Inf, -Inf]
    # using 1000 sample points, this doesn't have to be perfect:
    for parametrization in boundary_parametrizations
        for point in getBoundaryPoints(parametrization, 128)
            for j in 1:2
                if point[j] < lb[j]
                    lb[j] = point[j]
                end
                if point[j] > ub[j]
                    ub[j] = point[j]
                end
            end
        end
    end
    return ((lb[1], lb[2]), (ub[1], ub[2]))
end

function check_line_segment(points)
    for point in points[2:end-1]
        if !PolygonAlgorithms.on_segment(point, (points[1], points[end]), atol=1e-12)
            return "Curved"
        end
    end
    return "Straight"
end

function classify_boundary(points, num_points)
    num_segments = Int64(length(points) / num_points)
    classifications = []
    for i in 0:num_segments-1
        tmp_points = points[i*num_points+1:(i+1)*num_points]
        push!(tmp_points, points[mod1((i+1)*num_points+1, length(points))])

        push!(classifications, check_line_segment(tmp_points))
    end
    return classifications
end

function refinementTriangleStage(triangle, quad_points, func, Qw, R, degs, Iorder)
    # takes in a triangle, returns true if triangle should refine, false if not
    c, r = Inti.translation_and_scaling(triangle)
    d = func.(Inti.coords.(quad_points))
    # w = Inti.weight.(quad_points)
    mat = zeros(length(quad_points), length(quad_points))
    for (i, point) in enumerate(quad_points)
        pnt = 1/r * (point.coords .- c)
        for (j, deg) in enumerate(degs)
            mat[i, j] = (1/factorial(deg[1]))*pnt[1]^deg[1] * (1/factorial(deg[2]))*pnt[2]^deg[2]
        end
    end
    coeffs = mat \ d
    # coeffs = R * (Qw' * (sqrt.(w) .* d))
    # coeffs = Qw' * d
    
    good_coeffs = []
    for (deg, coeff) in zip(degs, coeffs)
        if deg[1]+deg[2] == Iorder
            push!(good_coeffs, coeff)
        end
    end
    rel_sum = norm(good_coeffs) / max(norm(coeffs), 1e-12)
    abs_sum = norm(good_coeffs)

    return abs_sum > 1e-1 && rel_sum > 1e-1
end

function generateMesh(surf, boundary_splines, boundary_corners, linetags, func, Iorder, maxiter = 5)
    qorder = Inti.TRIANGLE_VR_IORDER_TO_QORDER[Iorder]
    num_points_per_quad = Inti.TRIANGLE_VR_ORDER_TO_NPTS[qorder]
    qrule = Inti.TRIANGLE_VR_QRULES[num_points_per_quad]

    size_field = -1

    degs = sort([(i, j) for i in 0:Iorder, j in 0:Iorder if i+j <= Iorder], by = sum)
    len_vander = Int64((Iorder+1)*(Iorder+2) / 2)

    # create reference vandermonde matrix for the given qrule
    mat = zeros(num_points_per_quad, len_vander)
    for (i, node) in enumerate(qrule)
        pnt = node[1]
        for (j, deg) in enumerate(degs)
            mat[i, j] = (1/factorial(deg[1]))*pnt[1]^deg[1] * (1/factorial(deg[2]))*pnt[2]^deg[2]
        end
    end

    A = sqrt.([node[2] for node in qrule]) .* mat
    F = qr(A)
    Qw = Matrix(F.Q)[:, 1:size(mat, 2)]
    R = Matrix(F.R)

    gmsh.model.occ.addPlaneSurface(surf)
    gmsh.model.occ.synchronize()
    # for tag in linetags
    #     gmsh.model.mesh.setTransfiniteCurve(tag, 2)
    # end
    
    gmsh.model.addPhysicalGroup(1, boundary_splines, -1, "Boundary")
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", curvature_size)
    gmsh.model.mesh.removeDuplicateNodes()

    for iter in 1:maxiter
        gmsh.model.mesh.clear()
        gmsh.model.mesh.generate(2)
        mesh = Inti.import_mesh(; dim=2)

        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)

        dom = Inti.Domain((e) -> Inti.geometric_dimension(e) == 2, mesh)
        dom_mesh = view(mesh, dom)
        quadrature = Inti.Quadrature(dom_mesh; qorder = qorder)
        
        c1, c2 = 0, 0
        vertex_dict = Dict()
        data = []

        triangles = Inti.elements(mesh, Inti.LagrangeElement{Inti.ReferenceSimplex{2}, 3, StaticArraysCore.SVector{2, Float64}})
        for (i, elem) in enumerate(triangles)
            v1, v2, v3 = ((round(v[1], digits=8), round(v[2], digits=8)) for v in Inti.vertices(elem))
            quad_points = quadrature[(i-1)*num_points_per_quad+1:i*num_points_per_quad]
            if iter > 1
                center = Inti.center(elem)
                target, _ = gmsh.view.probe(size_field, center[1], center[2], 0.0)
                size = target[1]
            else
                size = maximum((norm(v1.-v2), norm(v2.-v3), norm(v1.-v3)))
            end

            if refinementTriangleStage(elem, quad_points, func, Qw, R, degs, Iorder)
                size /= 2.0
                c2 += 1
            else
                c1 += 1
            end

            for v in (v1, v2, v3)
                if haskey(vertex_dict, v)
                    push!(vertex_dict[v], size)
                else
                    vertex_dict[v] = [size]
                end
            end
        end

        if c2 == 0
            break
        end

        filtered_size_dict = Dict()
        for (k, v) in vertex_dict
            newsum = minimum(v)
            filtered_size_dict[k] = newsum
        end

        for (i, elem) in enumerate(triangles)
            v1, v2, v3 = ((round(v[1], digits=8), round(v[2], digits=8)) for v in Inti.vertices(elem))
            size1 = filtered_size_dict[v1]
            size2 = filtered_size_dict[v2]
            size3 = filtered_size_dict[v3]
            push!(data, v1[1], v2[1], v3[1], v1[2], v2[2], v3[2], 0.0, 0.0, 0.0, size1, size2, size3)
        end

        size_field = gmsh.view.add("mesh size field")
        gmsh.view.addListData(size_field, "ST", length(triangles), data)

        bg_field = gmsh.model.mesh.field.add("PostView")
        gmsh.model.mesh.field.setNumber(bg_field, "ViewTag", size_field)
        gmsh.model.mesh.field.setAsBackgroundMesh(bg_field)
    end
    corner_mesh_size = 0.01
    # if length(boundary_corners) > 1
    #     gmsh.model.mesh.setSize([(0, pt) for pt in boundary_corners], corner_mesh_size)
    # end
    gmsh.model.mesh.generate(2)
    mesh = Inti.import_mesh(; dim=2)
    return mesh
end

function createBoundaryStripMeshes(boundary_associations, internal_points, parametrizations, func, Iorder)
    function getCurve(i)
        splines, corners = createSplines(parametrizations[i])
        return gmsh.model.occ.addCurveLoop(splines), splines, corners
    end

    iter = 1
    meshes = []
    gmsh.clear()
    boundary_splines = Vector{Int32}()
    boundary_corners = Vector{Int32}()
    surfaces = Vector{Int32}()
    linetags = Vector{Int32}()

    external_associations = [association for association in boundary_associations if 1 in association]
    internal_associations = [association for association in boundary_associations if !(1 in association)]
    
    boundary_curve, splines, corners = getCurve(1)
    push!(surfaces, boundary_curve)
    push!(boundary_splines, splines...)
    push!(boundary_corners, corners...)

    for (i, association) in enumerate(external_associations)
        internal_curve_loop, internal_linetags = createCurveLoop(internal_points[i])
        append!(linetags, internal_linetags)
        push!(surfaces, internal_curve_loop)
        for j in association
            j != 1 || continue
            curve, splines, corners = getCurve(j)
            push!(surfaces, curve)
            push!(boundary_splines, splines...)
            push!(boundary_corners, corners...)
        end
    end
    msh = generateMesh(surfaces, boundary_splines, boundary_corners, linetags, func, Iorder)
    push!(meshes, msh)
    gmsh.clear()
    for (i, association) in enumerate(internal_associations)
        boundary_splines = Vector{Int32}()
        boundary_corners = Vector{Int32}()
        surfaces = Vector{Int32}()
        linetags = Vector{Int32}()
        
        internal_curve_loop, internal_linetags = createCurveLoop(internal_points[i+length(external_associations)])
        append!(linetags, internal_linetags)
        for j in association
            curve, splines, corners = getCurve(j)
            push!(surfaces, curve)
            push!(boundary_splines, splines...)
            push!(boundary_corners, corners...)
        end
        msh = generateMesh([internal_curve_loop, surfaces...], boundary_splines, boundary_corners, linetags, func, Iorder, maxiter = 15)
        push!(meshes, msh)
        gmsh.clear()
    end
    # print(meshes)
    # for mesh in meshes
    #     showMesh(mesh)
    # end

    return meshes
end

function createQuadtree(maxlevel = -1)
    conn = P4estTypes.Connectivity{4}(:unitsquare)
    forest = pxest(conn; min_level=2, init_function = initializeQuadrant, data_type = geo_dom_data)
    refine!(forest; refine = refinementStage, replace = replaceQuadrant, recursive = true, maxlevel = maxlevel)
    coarsen!(forest; coarsen = coarsenStage, replace = replaceQuadrant, recursive = true)
    balance!(forest; replace = replaceQuadrant)
    return forest
end

function get_circle_radius(p1::Tuple{Float64, Float64}, p2::Tuple{Float64, Float64}, p3::Tuple{Float64, Float64})
    e1_dist = distance(p1, p2)
    e2_dist = distance(p2, p3)
    e3_dist = distance(p3, p1)
    area = 1/2 * abs(p1[1] * (p2[2] - p3[2]) + p2[1] * (p3[2] - p1[2]) + p3[1] * (p1[2] - p2[2]))
    return e1_dist*e2_dist*e3_dist / (4*area)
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

function initializeMeshVariables(parametrizations::Vector{Vector{Function}}, forcing_func::Function)
    tmp_bounds = getMeshBounds(parametrizations[1])
    global forcing[] = forcing_func
    tmp_mesh_len = [tmp_bounds[2][1] - tmp_bounds[1][1], tmp_bounds[2][2] - tmp_bounds[1][2]]
    global bounds = Tuple(Tuple(tmp_bounds[i][j] + (-1)^i * tmp_mesh_len[j] * 0.05 for j in 1:2) for i in 1:2)
    global mesh_len = max(bounds[2][1] - bounds[1][1], bounds[2][2] - bounds[1][2])
    # println(bounds)
    # println(mesh_len)
    global bndry_mesh_points = Vector{Vector{Tuple{Float64, Float64}}}()
    global bndry_mesh_orientations = Vector{Int32}()
    global num_boundaries = length(parametrizations)

    # first enforcement on boundary points: must be divisible by four for symmetry
    for i in 1:num_boundaries
        # first check if parametrization is closed
        if distance(parametrizations[i][1](0.0), parametrizations[i][end](1.0)) > 1e-8
            error("Parametrization ", i, " is not closed! start value ", parametrizations[i][1](0.0), " is not equal to end value ", parametrizations[i][end](1.0), "!")
        end
        boundary_points = Vector{Tuple{Float64, Float64}}()
        splines, _ = createSplines(parametrizations[i])
        gmsh.model.occ.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", curvature_size)
        gmsh.model.mesh.generate(1)
        for spline in splines
            _, node_coords, _ = gmsh.model.mesh.getNodes(1, spline, true, true)
            new_points = [(node_coords[3*k+1], node_coords[3*k+2]) for k in 0:Int64(length(node_coords)/3)-1]
            insert!(new_points, 1, popat!(new_points, length(new_points)-1))   
            new_points = new_points[1:end-1]

            append!(boundary_points, new_points)
        end
        push!(bndry_mesh_points, boundary_points)
        push!(bndry_mesh_splines, splines)
        # println(boundary_points)
        # println("Boundary ", i, " Length: ", length(bndry_mesh_points[i]))
        
        if i == 1
            push!(bndry_mesh_orientations, 1)
        else
            push!(bndry_mesh_orientations, -1)
        end
    end

    if num_boundaries > max_num_boundaries
        error("Too many boundaries! Should be < ", max_num_boundaries)
    end
end

function createQuadtreeMesh(forest)
    gmsh.clear()
    surface_tag = gmsh.model.addDiscreteEntity(2)
    element_type = 3
    numQuads = 0
    node_coords = []
    for quadrant in forest[1]
        quad_coords = QuadToCoords(quadrant)
        geo, dom = get_GEO_DOM(quadrant)
        if geo == regular && length(dom) == 0
            numQuads += 1
            for coord in quad_coords
                push!(node_coords, coord[1], coord[2], 0.0)
            end
        end
    end
    node_tags = [x for x in 1:numQuads*4]
    element_tags = [x for x in 1:numQuads]

    gmsh.model.mesh.addNodes(2, surface_tag, node_tags, node_coords)
    gmsh.model.mesh.addElementsByType(surface_tag, element_type, element_tags, node_tags)

    gmsh.model.occ.synchronize()
    gmsh.model.mesh.removeDuplicateNodes()
    gmsh.model.mesh.generate(2)
    msh = Inti.import_mesh(; dim = 2)

    # showMesh(msh)

    return msh
end

function getQuadFromPoint(tree::P4estTypes.Tree, point::Tuple{Float64, Float64})::P4estTypes.QuadrantWrapper
    for quad in tree
        coords = QuadToCoords(quad)
        if PolygonAlgorithms.contains(coords, point, atol = 0.0)
            return quad
        end
    end
end

function createQuadtreeMesh(parametrizations::Vector{Vector{Function}}, forcing_func::Function, verbose=false, Iorder=2)
    # Creates the meshes describing the boundary region and the quadtree
    # important note: the first function in parametrizations is assumed to be the boundary, the others are assumed to be holes
    gmsh.initialize()
    gmsh.option.setNumber("General.Verbosity", 3)
    Inti.clear_entities!()
    if verbose
        println("Creating Quadtree")
    end

    initializeMeshVariables(parametrizations, forcing_func)
    if verbose
        println("Initialized Mesh Variables")
    end

    # println(bndry_mesh_points)
    
    forest = createQuadtree()
    if verbose
        println("Created Quadtree")
    end

    quad_mesh = createQuadtreeMesh(forest)
    if verbose
        println("Meshed Quadtree")
    end
    
    point_associations, internal_points = getInternalBoundaryPoints(forest[1])
    if verbose
        println("Created Internal Boundary")
    end

    boundary_strip_meshes = createBoundaryStripMeshes(point_associations, internal_points, parametrizations, forcing_func, Iorder)
    if verbose
        println("Meshed Boundary Strips")
    end

    meshes = [quad_mesh, boundary_strip_meshes...]

    showGeoQuadtreeMesh(meshes, forest)

    gmsh.clear()
    gmsh.finalize()

    return meshes
end

# maybe have two functions? one for domain integrals, one for boundary integrals
function getDomainQuadrature(mesh::Inti.AbstractMesh{N, T}, order::Int) where {N, T}
    domain = Inti.Domain((e) -> Inti.geometric_dimension(e) == 2, mesh)
    domain_mesh = Inti.view(mesh, domain)
    domain_quadrature = Inti.Quadrature(domain_mesh; qorder = order)
    return domain_quadrature
end

function getBoundaryQuadrature(mesh, order)
    boundary = get_boundary(mesh)
    # domain = Inti.Domain((e) -> Inti.geometric_dimension(e) == 2, mesh)
    # boundary = Inti.boundary(domain)
    boundary_mesh = Inti.view(mesh, boundary)
    boundary_quadrature = Inti.Quadrature(boundary_mesh; qorder = order)
    return boundary_quadrature
end

# restructure plan:
# change the kdtree from nearby points to nearby quads (if that is possible? construct kdtree with element centers, then filter on L_map)
# then, when applying: for a given element, get the nearby elements from the kdtree
# next, for each nearby element, we need to add this source quad's contribution to each target point in that target quad
#  - to do this, map the center point of this quad to an index into a condensed L_map, that contains an 81 x 81 matrix representing the L mat for each
#    target point in the target quad
#  - then, with this condensed L, do the same calculations that we have done above. 

# the kdtree should be done by quad index; then there is no more haskey check (corrections can be added easily by checking if source idx = target idx)
# additionally, it will be easy to slice the quadrature/target points if target quad idx is known
# L_map should map from 

# I now have all relative quad centers, can store these in a set.
# I now need to, for each quad center, get the points associated
# with that center and create the big L mat.

# new L_map should be done
# next: store centers set
# create kdtree based on quad centers, filter based on centers set, store nearby quad centers
# modify quad contribution based on this

# what should quad contribution here be then, for a given element -> element contribution?

# in any case, we multiply L for the given target element by the f_vals of the given source element.
# then, if e1 == e2, we can add in a set correction mat (the correction vec just needs to multiply elementwise against f_vals)
# then we add all contributions to the target potentials by idx
# if e1 == e2: then 

function center_to_idx(center)
    return round(Int64, center[1]*1e6) << 32 + round(Int32, center[2]*1e6)
end

function getRelativeTargetPoints(order, deg)
    # gets the location of all target points relative to 

    # this function should return a dictionary that maps target points to L matrices for every possible target point location,
    # given the balance restriction.
    # points to add: 
    # size 4x: all quads 2h away
    
    # size 2x: all quads 0h, 1h, 2h away
    # size 1x: all quads 0h, 1h, 2h away
    # size 0.5x: all quads 0h, 0.5h, 1h away
    # size 0.25x: all quads 0.5h away
    q_points = Inti.qcoords(Inti._qrule_for_reference_shape(Inti.ReferenceSquare(), order))
    np = size(q_points)[1]
    L_map = Dict{Int64, Matrix{Float64}}()

    nodes, weights = PolynomialBases.gauss_legendre_nodes_and_weights(deg-1)
    V = PolynomialBases.legendre_vandermonde(nodes) # 17x17 V mat 
    P = [(2*(i-1)+1)/2 * weights[j]*V[j, i] for i in 1:np, j in 1:np ]

    ref_q_points = vec((q_points .- Ref(SVector{2, Float64}(0.5, 0.5))) * 2)
    ref_q_weights = vec(Inti.qweights(Inti._qrule_for_reference_shape(Inti.ReferenceSquare(), order)) .* 4.0)

    for (size_coeff, offset) in [(2, 0), (1, 0), (0.5, 0), ]
    # for (size_coeff, offset) in [(4, 2), (2, 2), (2, 1), (2, 0), (1, 2), (1, 1), (1, 0), (0.5, 1.5), (0.5, 1), (0.5, 0.5), (0.5, 0), (0.25, 0.75), (0.25, 0.5)]
        scaled_center = SVector{2, Float64}(0.5, 0.5) * size_coeff*2
        scaled_points = q_points * size_coeff*2
        stepsize = min(size_coeff, 1)*2
        num_points = Int64(max(size_coeff, 1/size_coeff))+1+2*offset*max(1, 1/size_coeff)
        offset_points = []
        corner_pts = (
            SVector{2, Float64}(-1-size_coeff*2 - offset*2, 1+offset*2),
            SVector{2, Float64}(1+offset*2, 1+offset*2),
            SVector{2, Float64}(1+offset*2, -1-size_coeff*2 - offset*2),
            SVector{2, Float64}(-1-size_coeff*2 - offset*2, -1-size_coeff*2 - offset*2),
        )
        offsets = (
            SVector{2, Float64}(stepsize, 0.0),
            SVector{2, Float64}(0.0, -stepsize),
            SVector{2, Float64}(-stepsize, 0.0),
            SVector{2, Float64}(0.0, stepsize)
        )
        for i in 0:num_points-1
            for (pnt, off) in zip(corner_pts, offsets)
                push!(offset_points, pnt + off*i)
            end
        end
        for (i, offset) in enumerate(offset_points)
            tmp_center = scaled_center + offset
            tmp_points = Vector{SVector{2, Float64}}()
            shifted_mat = scaled_points .+ Ref(offset)
            L = Matrix{Float64}(undef, np^2, np^2)
            for (j, point) in enumerate(shifted_mat)
                log_vec = [log(norm(point-qp))*qw for (qp, qw) in zip(ref_q_points, ref_q_weights)]
                L_row = Float64.(MultivariateSingularIntegrals.newtoniansquare(big.(point), deg))
                L[j, :] = vec(transpose(P)*L_row*P) - vec(log_vec)
            end
            @show tmp_center
            @show i
            L_map[center_to_idx(tmp_center)] = L
        end
    end
    # handle initial square separately
    L = Matrix{Float64}(undef, np^2, np^2)
    for (j, point) in enumerate(ref_q_points)
        log_vec = [norm(point-qp) > 1e-12 ? log(norm(point-qp))*qw : 0.0 for (qp, qw) in zip(ref_q_points, ref_q_weights)]
        L_row = Float64.(MultivariateSingularIntegrals.newtoniansquare(big.(point), deg))
        L[j, :] = vec(transpose(P)*L_row*P) - vec(log_vec)
    end
    L_map[center_to_idx(SVector{2, Float64}([0.0, 0.0]))] = L
        
    Serialization.serialize(string("L_map_", order, "_", deg, ".jls"), L_map)
    return L_map
end

struct AdaptiveQuadrature{N, T} <: AbstractVector{Inti.Quadrature{N, T}}
    quadratures::Vector{Inti.Quadrature{N, T}}
    quad_mesh::Inti.AbstractMesh{N, T}
    target_points::Vector{SVector{N, T}}
    quad_qorder::Int64
    kdtree::NearestNeighbors.KDTree
end

Base.size(AQ::AdaptiveQuadrature{N, T}) where {N, T} = size(AQ.quadratures)
Base.length(AQ::AdaptiveQuadrature{N, T}) where {N, T} = length(AQ.quadratures)
Base.getindex(AQ::AdaptiveQuadrature{N, T}, i) where {N, T} = AQ.quadratures[i]
Base.setindex!(AQ::AdaptiveQuadrature{N, T}, quadrature::Inti.Quadrature{N, T}, i) where {N, T} = (AQ.quadratures[i] = quadrature)

quad_mesh(AQ::AdaptiveQuadrature{N, T}) where {N, T} = AQ.quad_mesh
target_points(AQ::AdaptiveQuadrature{N, T}) where {N, T} = AQ.target_points
kdtree(AQ::AdaptiveQuadrature{N, T}) where {N, T} = AQ.kdtree
quad_qorder(AQ::AdaptiveQuadrature{N, T}) where {N, T} = AQ.quad_qorder
num_points_per_quad(AQ::AdaptiveQuadrature{N, T}) where {N, T} = length(Inti._qrule_for_reference_shape(:square, AQ.quad_qorder))

function AdaptiveQuadrature(quadratures::AbstractVector{Inti.Quadrature{N, T}}, q_qorder::Int64) where {N, T}
    quad_mesh = Inti.mesh(quadratures[1])
    target_points = Vector{SVector{2, Float64}}()
    for quadrature in quadratures
        points = [SVector{2, Float64}(q.coords[1], q.coords[2]) for q in quadrature]
        append!(target_points, points)
    end
        
    kdtree = NearestNeighbors.KDTree(target_points)
    return AdaptiveQuadrature{N, T}(
        quadratures,
        quad_mesh,
        target_points,
        q_qorder,
        kdtree
    )
end

function AdaptiveQuadrature(meshes::AbstractVector{<:Inti.AbstractMesh{N, T}}, tri_qorder::Int64, q_qorder::Int64) where {N, T}
    quadratures = Vector{Inti.Quadrature{N, T}}()
    # we assume the first mesh is a quad mesh
    push!(quadratures, getDomainQuadrature(meshes[1], q_qorder))
    append!(quadratures, [getDomainQuadrature(mesh, tri_qorder) for mesh in meshes[2:end]])
    return AdaptiveQuadrature(quadratures, q_qorder)
end

function adaptive_volume_potential(; op, source::AdaptiveQuadrature, compression)
    # right now assuming source = target and op = 2D laplacian
    # returns a linear map that evaluates like M * f = ϕ.

    # additionally this needs to be where we precompute everything: the fmm with no charges, N, the various inside/outside operators, etc.
    # this should be an integral operator
    # cannot pregenerate fmm with no charges, so we just make N here!

    # what runs beforehand:
    #  - precomputation of triangle target point near singular corrections
    #  - kdtree creation
    #  - triangle volume potential matrices
    # what runs at runtime:
    #  - fmm for calculation of far-field elements
    #  - fmm for calculation of correction terms
    #  - manual calculation + removal of near-singular far-field element contributions
    quadtree_quadrature = source[1]
    quadtree_mesh = quad_mesh(source)
    target = target_points(source)
    n = length(target)
    tree = kdtree(source)
    order = quad_qorder(source)
    num_points = num_points_per_quad(source)

    deg = Int64(floor(sqrt(num_points)))
    
    if isfile(string("L_map_", order, "_", deg, ".jls"))
        L_map = Serialization.deserialize(string("L_map_", order, "_", deg, ".jls"))
    else
        L_map = getRelativeTargetPoints(order, deg)
    end

    kernel = (x::SVector{2, Float64}, y::SVector{2, Float64}) -> 1/(2pi)*log(norm(x-y))

    target_lengths = [length(quadtree_quadrature)]
    for quadrature in source[2:end]
        push!(target_lengths, length(quadrature)+sum(target_lengths))
    end
    
    sources = stack(Inti.coords.(quadtree_quadrature))
    targets = stack(target[target_lengths[1]+1:end])

    q_coords = reduce(vcat, [Inti.coords.(quadrature) for quadrature in source])
    q_weights = reduce(vcat, [Inti.weight.(quadrature) for quadrature in source])

    nodes, weights = PolynomialBases.gauss_legendre_nodes_and_weights(deg-1)
    V = PolynomialBases.legendre_vandermonde(nodes)
    P = [(2*(i-1)+1)/2 * weights[j]*V[j, i] for i in 1:deg, j in 1:deg ]

    quad_data_map, h_data_map = create_quad_data_map(quadtree_mesh, target, L_map, order)
    q_elems = collect(Inti.elements(quadtree_mesh))

    N = triangle_near_singular_correction_map(quadtree_mesh, q_coords, q_weights, tree, target, kernel, deg, P, n, num_points, target_lengths[1])
    t_map = triangle_contribution_map(op, source, target_lengths, target, compression, n)
    q_map = quad_contribution(q_elems, quad_data_map, h_data_map, L_map, num_points, n)
    f_map = fmm_map(q_weights, target_lengths, targets, n, sources)

    # fmm: quad -> all


    vol_map = f_map + N + q_map - t_map
    # vol_map = f_map + q_map - t_map
    return vol_map
end

function fmm_map(q_weights, target_lengths, targets, n, sources)
    # not much to optimize here
    return LinearMaps.LinearMap{Float64}(n, n) do y, x
        charges = reshape(q_weights[1:target_lengths[1]] .* x[1:target_lengths[1]], 1, :)
        
        fmm_vals = FMM2D.rfmm2d(;
            eps = 1e-14, # will change this later
            sources = sources,
            charges = charges,
            targets = targets,
            pg=1,
            pgt=1,
            nd=1
        )
        potentials = vcat(fmm_vals.pot, fmm_vals.pottarg) ./ (2pi)
        return copyto!(y, potentials)
    end
end

function triangle_near_singular_correction_map(quadtree_mesh, q_coords, q_weights, tree, target, kernel, deg, P, n, num_points, quad_len)
    rows = Vector{Int32}()
    cols = Vector{Int32}()
    vals = Vector{Float64}()
    for (i, elem) in enumerate(Inti.elements(quadtree_mesh))
        elem_q_points = q_coords[(i-1)*num_points+1:i*num_points]
        elem_q_weights = q_weights[(i-1)*num_points+1:i*num_points]
        
        coords = [(x[1], x[2]) for x in Inti.vertices(elem)]
        h = coords[3][1] - coords[1][1]

        center = [SVector((coords[3][1] + coords[1][1])/2, (coords[3][2] + coords[1][2])/2)]

        near_target_points = NearestNeighbors.inrange(tree, center, h*1.5)[1]
        filtered_target_points = []
        # filter based on if target point is in the quads/triangles

        # ERROR HERE
        for point_idx in near_target_points
            point_idx > quad_len || continue
            push!(filtered_target_points, point_idx)
        end
        ~isempty(filtered_target_points) || continue
        # @show length(near_target_points)
        # @show length(filtered_target_points)
        
        b = log(2/h)/(2*pi)
        c = h^2 / (8*pi)

        g_mat = [ norm(p1 - target[p2]) < 1e-12 ? 0.0 : kernel(p1, target[p2]) for p2 in filtered_target_points, (i, p1) in enumerate(elem_q_points)]
        second_correction = g_mat .* transpose(elem_q_weights)
        # second_correction = @MVector zeros(length(filtered_target_points))
        # second_correction!(second_correction, filtered_target_points, elem_q_points, (i-1)*num_points, target, elem_q_weights, f_vals)
        correction = elem_q_weights .* b
        for (j, point_idx) in enumerate(filtered_target_points)
            point = target[point_idx]
            x_dist, y_dist = point[1] - coords[1][1], point[2] - coords[1][2]
            mapped_target_point = [round(-1.0+2/h*x_dist, digits=10)+0.0, round(-1.0+2/h*y_dist, digits=10)+0.0]

            L = MultivariateSingularIntegrals.newtoniansquare(mapped_target_point, deg)
            mat = vec(transpose(P)*L*P) .* c - correction .- second_correction[j, :]

            append!(rows, [point_idx for _ in 1:num_points])
            append!(cols, [k for k in (i-1)*num_points+1:i*num_points])
            append!(vals, mat)
        end

    end
    return LinearMaps.LinearMap(sparse(rows, cols, vals, n, n))
end

function triangle_contribution_map(op, source, target_lengths, target, compression, n)
    # THIS FUNCTION IS OPTIMIZED
    triangle_potentials = Vector{LinearMaps.LinearMap}()
    for (i, quadrature) in enumerate(source[2:end])
        strip_start = target_lengths[i]+1
        if i+1 < length(source)
            strip_end = target_lengths[i+1]
            inside_target_points = target[strip_start:strip_end]
            before_target_points = target[1:strip_start-1]
            after_target_points = target[strip_end+1:end]
        else 
            strip_end = target_lengths[i+1]
            inside_target_points = target[strip_start:end]
            before_target_points = target[1:strip_start-1]
        end
        # @infiltrate
        inside_volume_potential = Inti.volume_potential(; 
            op, 
            target = inside_target_points, 
            source = quadrature,
            compression = compression,
            correction = (method = :dim, maxdist=0.2, target_location=:inside), 
        )
        before_volume_potential = Inti.volume_potential(; 
            op, 
            target = before_target_points, 
            source = quadrature,
            compression = compression,
            correction = (method = :dim, maxdist=0.2, target_location=:outside), 
        )
        if i+1 < length(source)
            after_volume_potential = Inti.volume_potential(; 
                op, 
                target = after_target_points, 
                source = quadrature,
                compression = compression,
                correction = (method = :dim, maxdist=0.2, target_location=:outside), 
            )
            push!(triangle_potentials, vcat(before_volume_potential, inside_volume_potential, after_volume_potential))
        else
            push!(triangle_potentials, vcat(before_volume_potential, inside_volume_potential))
        end
    end
    quad_tri_pot = LinearMap(spzeros(n, target_lengths[1]))
    return hcat(quad_tri_pot, triangle_potentials...)
end

function add_potential_contributions(potentials, near_elements, L_map, f_vals, c, self_idx, num_pts, buffer)
    # loop through nearby elems
    # for quad at index elem_idx, where are the points?
    for (elem_idx, center) in near_elements
        elem_idx != self_idx || continue
        L = L_map[center_to_idx(center)]
        # mat = L * f_vals .* c
        mul!(buffer, L, f_vals)
        pos = (elem_idx-1)*num_pts
        for i in 1:num_pts
            potentials[pos+i] += buffer[i]*c
        end
    end
end

function add_correction_contribution(potentials, L_map, f_vals, c, correction, self_idx, num_pts, buffer)
    # ith element of mat = L_i * f_vals * c
    # with correction: this should be (L_i * f_vals + correction_i * f_vals_i) * c
    # L = L_map[0] + Diagonal(correction)
    # L = L_map[0] + Diagonal(correction)
    L = L_map[0]
    # mat = L * f_vals
    mul!(buffer, L, f_vals)
    for i in 1:num_pts
        buffer[i] += correction[i] * f_vals[i]
    end
    pos = (self_idx-1)*num_pts
    for i in 1:num_pts
        potentials[pos+i] += buffer[i]*c
    end
end

struct CachedQuadData
    h::Float64
    near_target_points::Vector{Tuple{Int64, SVector{2, Float64}}}
end

struct CachedHData
    correction::Vector{Float64}
    c::Float64
end

# max error doesn't change with more stencil quads, at all
# error is within quad->quad fosho
# error is within big quad -> little quad interactions I think? It is highest on points in big quads close to small quads
# potential for these would be screwed up by the little quad, so it is actually the little quad -> big quad

function create_quad_data_map(quadtree_mesh, target, L_map, order)
    quad_data_map = Dict{Int64, CachedQuadData}()
    h_data_map = Dict{Float64, CachedHData}()
    ref_q_weights = Inti.qweights(Inti._qrule_for_reference_shape(Inti.ReferenceSquare(), order)) .* 4.0
    h_list = Set()

    centers = Vector{SVector{2, Float64}}()
    for elem in Inti.elements(quadtree_mesh)
        coords = [(x[1], x[2]) for x in Inti.vertices(elem)]
        center = SVector{2, Float64}((coords[3][1] + coords[1][1])/2, (coords[3][2] + coords[1][2])/2)
        push!(centers, center)
    end
        
    tree = NearestNeighbors.KDTree(centers)
    
    for (i, elem) in enumerate(Inti.elements(quadtree_mesh))
        coords = [(x[1], x[2]) for x in Inti.vertices(elem)]
        tl_coord = coords[1]
        h = coords[3][1] - coords[1][1]
        push!(h_list, h)
        
        center = [SVector((coords[3][1] + coords[1][1])/2, (coords[3][2] + coords[1][2])/2)]
        init_target_points = NearestNeighbors.inrange(tree, center, h*4.0)[1]
        near_target_points = Vector{Tuple{Int64, SVector{2, Float64}}}()
        for point_idx in init_target_points
            point = centers[point_idx]
            x_dist, y_dist = point[1] - tl_coord[1], point[2] - tl_coord[2]
            mapped_target_point = SVector{2, Float64}(round(-1.0+2/h*x_dist, digits=10)+0.0, round(-1.0+2/h*y_dist, digits=10)+0.0)
            
            haskey(L_map, center_to_idx(mapped_target_point)) || continue
            push!(near_target_points, (point_idx, mapped_target_point))
        end
        cqd = CachedQuadData(h, near_target_points)
        quad_data_map[i] = cqd
    end

    # there will be some duplicate h values here due to floating point precision issues. however there will be few and the time
    # taken to round h values will be worse than just storing a few extra items here
    for h in h_list
        correction = log(h/2) .* vec(ref_q_weights)
        c = h^2 / (8*pi)
        chd = CachedHData(correction, c)
        h_data_map[h] = chd
    end
    return quad_data_map, h_data_map
end

function quad_contribution(q_elems, quad_data_map, h_data_map, L_map, num_points, n)
    return LinearMaps.LinearMap{Float64}(n, n) do y, x
        potentials = zeros(n)
        buffer = Vector{Float64}(undef, num_points)
        for i in eachindex(q_elems)
            f_vals = view(x, (i-1)*num_points+1:i*num_points)
            cqd = quad_data_map[i]
            h, near_target_points = cqd.h, cqd.near_target_points
            chd = h_data_map[h]
            correction, c = chd.correction, chd.c
            add_potential_contributions(potentials, near_target_points, L_map, f_vals, c, i, num_points, buffer)
            add_correction_contribution(potentials, L_map, f_vals, c, correction, i, num_points, buffer)
        end
        return copyto!(y, potentials)
    end
end

# TODO
# - fix issues when boundaries are close
# - SPEED UP PLEASE
# - change small triangles system
#    - right now we just cap the size of triangle formed for every boundary to meshsize. While the external boundary should have
#      meshsize-sized triangles, we shouldn't require every boundary to be like this, especially inner boundaries
# - fix issues with boundaries sometimes ignoring quads that are closer than other quads that get cut (prob issue with quad classification)

# https://integralequations.github.io/Inti.jl/stable/tutorials/geo_and_meshes/#Curving-a-given-mesh
