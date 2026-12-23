get_center(body::Particle) = body.position
get_center(body::RigidBody) = body.centroid

function initialize_objects(ax, bodies::AbstractVector{<:AbstractBody{2}}, shape::DiskShape;
    offsets = [SVector(0.0, 0.0)], kwargs...)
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

function update_objects!(positions::Observable, bodies::AbstractVector{<:AbstractBody{2}}, shape::DiskShape;
    offsets = [SVector(0.0, 0.0)])
    positions[] = [
        Point2f((get_center(body) .+ offset)...)
        for offset in offsets for body in bodies
    ]
end

function get_polygons(bodies::AbstractVector{<:RigidBody{2}}, shape::PolygonShape;
    offsets = [SVector(0.0, 0.0)])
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

function initialize_objects(ax, bodies::AbstractVector{<:RigidBody{2}}, shape::PolygonShape;
    offsets = [SVector(0.0, 0.0)], kwargs...)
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

function update_objects!(polygons::Observable, bodies::AbstractVector{<:RigidBody{2}}, shape::PolygonShape;
    offsets = [SVector(0.0, 0.0)])
    polygons[] = get_polygons(bodies, shape; offsets)
end

function initialize_objects(ax, bodies::AbstractVector{<:AbstractBody{3}}, shape::SphereShape;
    offsets = [SVector(0.0, 0.0, 0.0)], kwargs...)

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

function update_objects!(positions::Observable, bodies::AbstractVector{<:AbstractBody{3}}, shape::SphereShape;
    offsets = [SVector(0.0, 0.0, 0.0)])
    positions[] = [
        Point3f((get_center(body) .+ offset)...)
        for offset in offsets for body in bodies
    ]
end

function get_polyhedron_vertices(bodies::AbstractVector{<:RigidBody{3}}, shape::PolyhedronShape;
    offsets = [SVector(0.0, 0.0, 0.0)])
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

function initialize_objects(ax, bodies::AbstractVector{<:RigidBody{3}}, shape::PolyhedronShape;
    offsets = [SVector(0.0, 0.0, 0.0)], kwargs...)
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
    # Expand indices across all bodies and periodic images
    num_vertices = length(shape.vertices)
    num_instances = length(bodies) * length(offsets)

    batched_triangles = GeometryBasics.TriangleFace{Int}[]
    batched_edges = Tuple{Int64, Int64}[]

    sorted_edges = sort!(collect(edges))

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

function update_objects!(vertices::Observable, bodies::AbstractVector{<:RigidBody{3}}, shape::PolyhedronShape;
    offsets = [SVector(0.0, 0.0, 0.0)])
    vertices[] = get_polyhedron_vertices(bodies, shape; offsets)
end

# Preserve a concrete element type for dispatch even when the history vector is abstractly typed.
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
function initialize_objects(ax, bodies::AbstractVector{<:AbstractBody{dim}}, shape_info::AbstractDict;
    offsets = [zero(SVector{dim, Float64})]) where dim
    objects = []
    groups = []

    for (n, body) in enumerate(bodies)
        properties = get(shape_info, body.type, nothing)
        isnothing(properties) && continue

        shape = properties.shape
        kwargs = Base.structdiff(properties, (; shape))

        key = if shape isa PolyhedronShape
            (typeof(shape), shape.vertices, shape.faces, kwargs)
        elseif shape isa PolygonShape
            (typeof(shape), shape.vertices, kwargs)
        else
            (typeof(shape), shape.radius, kwargs)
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

function initialize_periodic_images!(ax, bodies::Vector{<:AbstractBody{dim}}, shape_info, box::SVector{dim, Float64}) where dim
    offsets = SVector{dim, Float64}[]
    for indices in CartesianIndices(ntuple(_ -> -1 : 1, dim))
        iszero(indices) && continue
        push!(offsets, SVector{dim, Float64}(ntuple(i -> indices[i] * box[i], dim)))
    end
    return initialize_objects(ax, bodies, shape_info; offsets)
end

function render!(trajectories::Trajectories{2}, shape_info::AbstractDict{Symbol, <:NamedTuple}; show_box::Bool = true)
    history = trajectories.history
    if isempty(history)
        error("Cannot render an empty trajectory.")
    end
    box = trajectories.box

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

    objects = initialize_objects(ax, history[1], shape_info)

    # Controls below the plot
    controls = GridLayout(fig[2, 1])
    controls.tellwidth = false
    colsize!(controls, 1, Relative(0.75))

    frame_slider = Slider(
        controls[1, 1],
        range = 1:length(history),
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
    reset_view = Button(button_controls[1, 1], label = "Reset", width = 80, height = 30)
    Label(button_controls[1, 2], "Periodic view:")
    periodic_toggle = Toggle(button_controls[1, 3], active = false)
    periodic_objects = []

    on(reset_view.clicks) do _
        if periodic_toggle.active[]
            xlims!(ax, -box[1], 2 * box[1])
            ylims!(ax, -box[2], 2 * box[2])
        else
            xlims!(ax, 0, box[1])
            ylims!(ax, 0, box[2])
        end
    end

    on(frame_slider.value) do frame
        update_objects!(objects, history[frame])
        update_objects!(periodic_objects, history[frame])
    end

    on(periodic_toggle.active) do active
        if active
            frame = frame_slider.value[]
            append!(periodic_objects,
                initialize_periodic_images!(ax, history[frame], shape_info, box))
        else
            for object in periodic_objects
                if object.object.plot isa Tuple
                    for plot in object.object.plot
                        delete!(ax, plot)
                    end
                else
                    delete!(ax, object.object.plot)
                end
            end
            empty!(periodic_objects)
        end
    end

    println("Rendering initial frame...")
    screen = GLMakie.Screen(visible = false)
    display(screen, fig)

    GLMakie.colorbuffer(screen)
    GLMakie.set_screen_visibility!(screen, true)

    wait(screen)
end

function render!(trajectories::Trajectories{3}, shape_info::AbstractDict{Symbol, <:NamedTuple}; show_box::Bool = true)
    history = trajectories.history
    if isempty(history)
        error("Cannot render an empty trajectory.")
    end
    box = trajectories.box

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

    objects = initialize_objects(scene, history[1], shape_info)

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
    reset_view = Button(button_controls[1, 1], label = "Reset", width = 80, height = 30)
    Label(button_controls[1, 2], "Periodic view:")
    periodic_toggle = Toggle(button_controls[1, 3], active = false)
    periodic_objects = []

    on(reset_view.clicks) do _
        reset_camera!(periodic_toggle.active[])
    end

    on(frame_slider.value) do frame
        update_objects!(objects, history[frame])
        update_objects!(periodic_objects, history[frame])
    end

    on(periodic_toggle.active) do active
        if active
            frame = frame_slider.value[]
            append!(periodic_objects,
                initialize_periodic_images!(scene, history[frame], shape_info, box))
        else
            for object in periodic_objects
                if object.object.plot isa Tuple
                    for plot in object.object.plot
                        delete!(scene, plot)
                    end
                else
                    delete!(scene, object.object.plot)
                end
            end
            empty!(periodic_objects)
        end
    end

    println("Rendering initial frame...")
    screen = GLMakie.Screen(visible = false)
    display(screen, fig)

    GLMakie.colorbuffer(screen)
    GLMakie.set_screen_visibility!(screen, true)

    wait(screen)
end
