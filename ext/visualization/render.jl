get_center(body::Particle) = body.position
get_center(body::RigidBody) = body.centroid

function initialize_objects(ax, bodies::AbstractVector{<:AbstractBody{2}}, shape::DiskShape; offsets = [SVector(0.0, 0.0)], kwargs...)
    properties = (; kwargs...)
    edgecolor = get(properties, :edgecolor, :black)
    edgewidth = get(properties, :edgewidth, 0.0)
    plot_kwargs = Base.structdiff(properties, (; edgecolor, edgewidth))

    positions = Observable([
        Point2f((get_center(body) .+ offset)...)
        for offset in offsets for body in bodies
    ])
    plot = scatter!(ax, positions;
        marker = :circle,
        markersize = 2 * shape.radius,
        markerspace = :data,
        strokecolor = edgecolor,
        strokewidth = edgewidth,
        plot_kwargs...
    )

    return (observable = positions, plot = plot)
end

function update_objects!(positions::Observable, bodies::AbstractVector{<:AbstractBody{2}}, shape::DiskShape; offsets = [SVector(0.0, 0.0)])
    positions[] = [
        Point2f((get_center(body) .+ offset)...)
        for offset in offsets for body in bodies
    ]
end

function get_polygons(bodies::AbstractVector{<:RigidBody{2}}, shape::PolygonShape; offsets = [SVector(0.0, 0.0)])
    polygons = GeometryBasics.Polygon[]
    for offset in offsets
        for body in bodies
            centroid = body.centroid
            e1 = body.axes[1]
            e2 = body.axes[2]

            polygon_vertices = [
                Point2f(
                    centroid[1] + vertex[1] * e1[1] + vertex[2] * e2[1] + offset[1],
                    centroid[2] + vertex[1] * e1[2] + vertex[2] * e2[2] + offset[2],
                )
                for vertex in shape.vertices
            ]
            push!(polygons, GeometryBasics.Polygon(polygon_vertices))
        end
    end

    return polygons
end

function initialize_objects(ax, bodies::AbstractVector{<:RigidBody{2}}, shape::PolygonShape; offsets = [SVector(0.0, 0.0)], kwargs...)
    properties = (; kwargs...)
    edgecolor = get(properties, :edgecolor, :black)
    edgewidth = get(properties, :edgewidth, 0.0)
    plot_kwargs = Base.structdiff(properties, (; edgecolor, edgewidth))

    polygons = Observable(get_polygons(bodies, shape; offsets))
    plot = poly!(ax, polygons;
        strokecolor = edgecolor,
        strokewidth = edgewidth,
        plot_kwargs...
    )
    
    return (observable = polygons, plot = plot)
end

function update_objects!(polygons::Observable, bodies::AbstractVector{<:RigidBody{2}}, shape::PolygonShape; offsets = [SVector(0.0, 0.0)])
    polygons[] = get_polygons(bodies, shape; offsets)
end

function initialize_objects(ax, bodies::AbstractVector{<:AbstractBody{3}}, shape::SphereShape; offsets = [SVector(0.0, 0.0, 0.0)], kwargs...)
    properties = (; kwargs...)
    plot_kwargs = Base.structdiff(properties, (; edgecolor = nothing, edgewidth = nothing))

    positions = Observable([
        Point3f((get_center(body) .+ offset)...)
        for offset in offsets for body in bodies
    ])
    plot = meshscatter!(ax, positions;
        marker = Sphere(Point3f(0, 0, 0), 1.0f0),
        markersize = shape.radius,
        plot_kwargs...
    )

    return (observable = positions, plot = plot)
end

function update_objects!(positions::Observable, bodies::AbstractVector{<:AbstractBody{3}}, shape::SphereShape; offsets = [SVector(0.0, 0.0, 0.0)])
    positions[] = [
        Point3f((get_center(body) .+ offset)...)
        for offset in offsets for body in bodies
    ]
end

function get_polyhedron_vertices(bodies::AbstractVector{<:RigidBody{3}}, shape::PolyhedronShape; offsets = [SVector(0.0, 0.0, 0.0)])
    vertices = Point3f[]
    for offset in offsets
        for body in bodies
            centroid = body.centroid
            e1 = body.axes[1]
            e2 = body.axes[2]
            e3 = body.axes[3]

            polyhedron_vertices = [
                Point3f(
                    centroid[1] + vertex[1] * e1[1] + vertex[2] * e2[1] + vertex[3] * e3[1] + offset[1],
                    centroid[2] + vertex[1] * e1[2] + vertex[2] * e2[2] + vertex[3] * e3[2] + offset[2],
                    centroid[3] + vertex[1] * e1[3] + vertex[2] * e2[3] + vertex[3] * e3[3] + offset[3],
                )
                for vertex in shape.vertices
            ]
            append!(vertices, polyhedron_vertices)
        end
    end

    return vertices
end

function initialize_objects(ax, bodies::AbstractVector{<:RigidBody{3}}, shape::PolyhedronShape; offsets = [SVector(0.0, 0.0, 0.0)], kwargs...)
    properties = (; kwargs...)
    edgecolor = get(properties, :edgecolor, :black)
    edgewidth = get(properties, :edgewidth, 0.0)
    plot_kwargs = Base.structdiff(properties, (; edgecolor, edgewidth))

    # Construct triangle and edge indices for a single polyhedron
    triangles = NTuple{3, Int64}[]
    edges = Set{Tuple{Int64, Int64}}()
    for face in shape.faces
        for i in 2 : length(face) - 1
            push!(triangles, (face[1], face[i], face[i + 1]))
        end

        for i in eachindex(face)
            a = face[i]
            b = face[mod1(i + 1, length(face))]
            push!(edges, minmax(a, b))
        end
    end
    sorted_edges = sort!(collect(edges))

    # Expand indices across all bodies and periodic images
    num_vertices = length(shape.vertices)
    num_instances = length(bodies) * length(offsets)

    batched_triangles = GeometryBasics.TriangleFace{Int}[]
    batched_edges = Tuple{Int64, Int64}[]
    for instance in 0 : num_instances - 1
        shift = instance * num_vertices

        for (a, b, c) in triangles
            push!(batched_triangles,
                GeometryBasics.TriangleFace{Int}(a + shift, b + shift, c + shift))
        end

        for (a, b) in sorted_edges
            push!(batched_edges, (a + shift, b + shift))
        end
    end

    # Initialize observable vertices
    vertices = Observable(get_polyhedron_vertices(bodies, shape; offsets))

    # Construct batched mesh
    polyhedron_mesh = lift(vertices) do points
        GeometryBasics.Mesh(points, batched_triangles)
    end
    mesh_plot = mesh!(ax, polyhedron_mesh; plot_kwargs...)

    if edgewidth > 0
        # Construct batched edges only when outlines are requested
        edge_points = lift(vertices) do points
            result = Point3f[]

            for (a, b) in batched_edges
                push!(result, points[a], points[b])
            end

            return result
        end
        edge_plot = linesegments!(ax, edge_points; color = edgecolor, linewidth = edgewidth)

        return (observable = vertices, plot = (mesh_plot, edge_plot))
    end

    return (observable = vertices, plot = mesh_plot)
end

function update_objects!(vertices::Observable, bodies::AbstractVector{<:RigidBody{3}}, shape::PolyhedronShape; offsets = [SVector(0.0, 0.0, 0.0)])
    vertices[] = get_polyhedron_vertices(bodies, shape; offsets)
end

# Draw minimum-image bonds, including their representations on both sides of
# a periodic boundary. Segments may extend outside the primary simulation box.
function get_bond_points(
    bonds::AbstractVector{<:Tuple{Particle{dim}, Particle{dim}}},
    box::SVector{dim, Float64};
    offsets = [zero(SVector{dim, Float64})]
) where dim
    points = Point{dim, Float32}[]
    for offset in offsets
        for (p1, p2) in bonds
            r1 = SVector{dim, Float64}(p1.position)
            r2 = SVector{dim, Float64}(p2.position)
            displacement = SVector{dim, Float64}(
                ntuple(i -> wrap_displacement(r2[i] - r1[i], box[i]), dim)
            )

            # The minimum-image bond anchored at the first particle.
            push!(points, Point{dim, Float32}(Tuple(r1 + offset)))
            push!(points, Point{dim, Float32}(Tuple(r1 + displacement + offset)))

            # If the bond crosses a periodic boundary, draw the corresponding
            # segment anchored at the second particle as well.
            if displacement != r2 - r1
                push!(points, Point{dim, Float32}(Tuple(r2 - displacement + offset)))
                push!(points, Point{dim, Float32}(Tuple(r2 + offset)))
            end
        end
    end

    return points
end

# Render bond pairs grouped by their unordered particle types and style.
function initialize_objects(
    ax,
    bonds::AbstractVector{<:Tuple{Particle{dim}, Particle{dim}}},
    bond_info::AbstractDict,
    box::SVector{dim, Float64};
    offsets = [zero(SVector{dim, Float64})]
) where dim
    objects = []
    groups = []
    for (n, (p1, p2)) in enumerate(bonds)
        properties = get(bond_info, (p1.type, p2.type), nothing)
        if isnothing(properties)
            properties = get(bond_info, (p2.type, p1.type), nothing)
        end
        if isnothing(properties)
            continue
        end

        group_index = findfirst(group -> isequal(group.properties, properties), groups)
        if isnothing(group_index)
            push!(groups, (properties = properties, indices = Int[]))
            group_index = length(groups)
        end
        push!(groups[group_index].indices, n)
    end

    for group in groups
        positions = Observable(get_bond_points(bonds[group.indices], box; offsets))
        plot = linesegments!(ax, positions; group.properties...)
        push!(objects, (
            indices = group.indices,
            object = (observable = positions, plot = plot),
            offsets = offsets,
            box = box
        ))
    end

    return objects
end

function update_objects!(objects::AbstractVector, bonds::AbstractVector{<:Tuple{Particle{dim}, Particle{dim}}}) where dim
    for entry in objects
        entry.object.observable[] = get_bond_points(
            bonds[entry.indices], entry.box;
            offsets = entry.offsets
        )
    end
end

# Group bodies into vectors compatible with each shape's rendering methods.
function grouped_bodies(bodies, indices, shape::DiskShape)
    return AbstractBody{2}[bodies[i] for i in indices]
end

function grouped_bodies(bodies, indices, shape::SphereShape)
    return AbstractBody{3}[bodies[i] for i in indices]
end

function grouped_bodies(bodies, indices, shape::PolygonShape)
    return RigidBody{2}[bodies[i] for i in indices]
end

function grouped_bodies(bodies, indices, shape::PolyhedronShape)
    return RigidBody{3}[bodies[i] for i in indices]
end

# Group every supported shape by geometry and plotting properties.
function initialize_objects(ax, bodies::AbstractVector{<:AbstractBody{dim}}, shape_info::AbstractDict; offsets = [zero(SVector{dim, Float64})]) where dim
    objects = []
    groups = []
    for (n, body) in enumerate(bodies)
        properties = get(shape_info, body.type, nothing)
        if isnothing(properties)
            continue
        end

        shape = properties.shape
        kwargs = Base.structdiff(properties, (; shape))

        key = begin
            if shape isa PolyhedronShape
                (typeof(shape), shape.vertices, shape.faces, kwargs)
            elseif shape isa PolygonShape
                (typeof(shape), shape.vertices, kwargs)
            else
                (typeof(shape), shape.radius, kwargs)
            end
        end

        group_index = findfirst(group -> isequal(group.key, key), groups)
        if isnothing(group_index)
            push!(groups, (key = key, indices = Int[], shape = shape, kwargs = kwargs))
            group_index = length(groups)
        end

        push!(groups[group_index].indices, n)
    end

    for group in groups
        object = initialize_objects(
            ax, grouped_bodies(bodies, group.indices, group.shape), group.shape;
            offsets, group.kwargs...
        )
        push!(objects, (indices = group.indices, object = object,
            shape = group.shape, offsets = offsets))
    end

    return objects
end

function update_objects!(objects::AbstractVector, bodies::AbstractVector{<:AbstractBody})
    for entry in objects
        update_objects!(
            entry.object.observable, grouped_bodies(bodies, entry.indices, entry.shape), entry.shape;
            offsets = entry.offsets
        )
    end
end

function get_periodic_offsets(box::SVector{dim, Float64}) where dim
    offsets = SVector{dim, Float64}[]
    for indices in CartesianIndices(ntuple(_ -> -1 : 1, dim))
        if !iszero(indices)
            push!(offsets, SVector{dim, Float64}(ntuple(i -> indices[i] * box[i], dim)))
        end
    end

    return offsets
end

function initialize_periodic_images!(ax, bodies::Vector{<:AbstractBody{dim}}, shape_info, box::SVector{dim, Float64}) where dim
    return initialize_objects(ax, bodies, shape_info; offsets = get_periodic_offsets(box))
end

function render!(trajectories::Trajectories{2}, shape_info::AbstractDict{Symbol, <:NamedTuple}; show_box::Bool = true, bond_info = nothing)
    # 1. Input data and validation
    history = trajectories.history
    if isempty(history)
        error("Cannot render an empty trajectory.")
    end
    box = trajectories.box
    render_bonds = !isnothing(bond_info) && !isnothing(history[1].bonds)

    # 2. Initialize figure, axes, and controls
    fig = Figure()
    ax = Axis(fig[1, 1], aspect = DataAspect(), xgridvisible = false, ygridvisible = false)
    deregister_interaction!(ax, :rectanglezoom)
    ax.panbutton = Mouse.left

    xlims!(ax, 0, box[1])
    ylims!(ax, 0, box[2])

    if show_box
        lines!(
            ax,
            [0, box[1], box[1], 0, 0],
            [0, 0, box[2], box[2], 0],
            color = :black,
            linewidth = 2
        )
    end

    # Controls below the plot
    controls = GridLayout(fig[2, 1])
    controls.tellwidth = false
    colsize!(controls, 1, Relative(0.75))

    frame_slider = Slider(
        controls[1, 1],
        range = 1 : length(history),
        startvalue = 1,
        linewidth = 20,
        height = 35,
        tellwidth = false
    )

    step_label = lift(frame_slider.value) do frame
        step = trajectories.start + (frame - 1) * trajectories.period
        "Step: $step"
    end

    Label(
        controls[1, 1],
        step_label,
        halign = :center,
        valign = :center,
        tellwidth = false,
        tellheight = false,
        fontsize = 14,
        color = :black
    )

    button_controls = GridLayout(controls[2, 1], colgap = 10)
    reset_view = Button(button_controls[1, 1], label = "Reset Camera", height = 30)
    Label(button_controls[1, 2], "Periodic view:")
    periodic_toggle = Toggle(button_controls[1, 3], active = false)

    # 3. Initialize graphical objects
    body_objects = initialize_objects(ax, history[1].bodies, shape_info)
    bond_objects = []
    if render_bonds
        bond_objects = initialize_objects(ax, history[1].bonds, bond_info, box)
    end

    periodic_body_objects = []
    periodic_bond_objects = []

    # 4. Register interactive callbacks
    on(frame_slider.value) do frame
        update_objects!(body_objects, history[frame].bodies)
        update_objects!(periodic_body_objects, history[frame].bodies)
        if render_bonds
            update_objects!(bond_objects, history[frame].bonds)
            update_objects!(periodic_bond_objects, history[frame].bonds)
        end
    end

    on(periodic_toggle.active) do active
        current_limits = ax.finallimits[]

        if active
            frame = frame_slider.value[]
            append!(periodic_body_objects,
                initialize_periodic_images!(ax, history[frame].bodies, shape_info, box))
            if render_bonds
                append!(periodic_bond_objects,
                    initialize_objects(ax, history[frame].bonds, bond_info, box;
                        offsets = get_periodic_offsets(box)))
            end
        else
            for object in (periodic_body_objects..., periodic_bond_objects...)
                if object.object.plot isa Tuple
                    for plot in object.object.plot
                        delete!(ax, plot)
                    end
                else
                    delete!(ax, object.object.plot)
                end
            end
            empty!(periodic_body_objects)
            empty!(periodic_bond_objects)
        end

        xlims!(ax, current_limits.origin[1],
            current_limits.origin[1] + current_limits.widths[1])
        ylims!(ax, current_limits.origin[2],
            current_limits.origin[2] + current_limits.widths[2])
    end

    on(reset_view.clicks) do _
        if periodic_toggle.active[]
            xlims!(ax, -box[1], 2 * box[1])
            ylims!(ax, -box[2], 2 * box[2])
        else
            xlims!(ax, 0, box[1])
            ylims!(ax, 0, box[2])
        end
    end

    # 5. Display
    println("Rendering initial frame...")
    screen = GLMakie.Screen(visible = false)
    display(screen, fig)

    GLMakie.colorbuffer(screen)
    GLMakie.set_screen_visibility!(screen, true)

    wait(screen)
end

function render!(trajectories::Trajectories{3}, shape_info::AbstractDict{Symbol, <:NamedTuple}; show_box::Bool = true, bond_info = nothing)
    # 1. Input data and validation
    history = trajectories.history
    if isempty(history)
        error("Cannot render an empty trajectory.")
    end
    box = trajectories.box
    render_bonds = !isnothing(bond_info) && !isnothing(history[1].bonds)

    # 2. Initialize figure, axes, and controls
    fig = Figure()
    ax = LScene(fig[1, 1], show_axis = false)
    scene = ax.scene
    cam3d!(scene; zoom_shift_lookat = true)

    center = Point3f(box[1] / 2, box[2] / 2, box[3] / 2)
    distance = maximum(box)
    up = Vec3f(0, 0, 1)

    function reset_camera!(periodic)
        scale = periodic ? 3.0 : 1.0
        eye = Point3f(center .+ scale * distance .* Vec3f(1.5, -2.0, 1.2))
        update_cam!(scene, eye, center, up)
    end

    reset_camera!(false)

    if show_box
        # Draw the 12 edges of the simulation box
        for i in 0 : 1, j in 0 : 1
            lines!(scene, [0, box[1]], [i * box[2], i * box[2]], [j * box[3], j * box[3]];
                color = :black, linewidth = 2)
            lines!(scene, [i * box[1], i * box[1]], [0, box[2]], [j * box[3], j * box[3]];
                color = :black, linewidth = 2)
            lines!(scene, [i * box[1], i * box[1]], [j * box[2], j * box[2]], [0, box[3]];
                color = :black, linewidth = 2)
        end
    end

    # Controls below the plot
    controls = GridLayout(fig[2, 1])
    controls.tellwidth = false
    colsize!(controls, 1, Relative(0.75))

    frame_slider = Slider(
        controls[1, 1],
        range = 1 : length(history),
        startvalue = 1,
        linewidth = 20,
        height = 35,
        tellwidth = false
    )

    step_label = lift(frame_slider.value) do frame
        step = trajectories.start + (frame - 1) * trajectories.period
        "Step: $step"
    end

    Label(
        controls[1, 1],
        step_label,
        halign = :center,
        valign = :center,
        tellwidth = false,
        tellheight = false,
        fontsize = 14,
        color = :black
    )

    button_controls = GridLayout(controls[2, 1], colgap = 10)
    reset_view = Button(button_controls[1, 1], label = "Reset Camera", height = 30)
    Label(button_controls[1, 2], "Periodic view:")
    periodic_toggle = Toggle(button_controls[1, 3], active = false)

    # 3. Initialize graphical objects
    body_objects = initialize_objects(scene, history[1].bodies, shape_info)
    bond_objects = []
    if render_bonds
        bond_objects = initialize_objects(scene, history[1].bonds, bond_info, box)
    end

    periodic_body_objects = []
    periodic_bond_objects = []

    # 4. Register interactive callbacks
    on(frame_slider.value) do frame
        update_objects!(body_objects, history[frame].bodies)
        update_objects!(periodic_body_objects, history[frame].bodies)
        if render_bonds
            update_objects!(bond_objects, history[frame].bonds)
            update_objects!(periodic_bond_objects, history[frame].bonds)
        end
    end

    on(periodic_toggle.active) do active
        if active
            frame = frame_slider.value[]
            append!(periodic_body_objects,
                initialize_periodic_images!(scene, history[frame].bodies, shape_info, box))
            if render_bonds
                append!(periodic_bond_objects,
                    initialize_objects(scene, history[frame].bonds, bond_info, box;
                        offsets = get_periodic_offsets(box)))
            end
        else
            for object in (periodic_body_objects..., periodic_bond_objects...)
                if object.object.plot isa Tuple
                    for plot in object.object.plot
                        delete!(scene, plot)
                    end
                else
                    delete!(scene, object.object.plot)
                end
            end
            empty!(periodic_body_objects)
            empty!(periodic_bond_objects)
        end
    end

    on(reset_view.clicks) do _
        reset_camera!(periodic_toggle.active[])
    end

    # 5. Display
    println("Rendering initial frame...")
    screen = GLMakie.Screen(visible = false)
    display(screen, fig)

    GLMakie.colorbuffer(screen)
    GLMakie.set_screen_visibility!(screen, true)

    wait(screen)
end
