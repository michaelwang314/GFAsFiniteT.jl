function initialize_object(ax, body::Particle{2}, shape::DiskShape; offset = SVector(0.0, 0.0), kwargs...)
    position = Observable(Point2f((body.position .+ offset)...))
    plot = scatter!(ax, position;
        marker = :circle,
        markersize = 2 * shape.radius,
        markerspace = :data,
        kwargs...
    )
    return (observable = position, plot = plot)
end

function update_object!(position::Observable, body::Particle{2}, shape::DiskShape; offset = SVector(0.0, 0.0))
    position[] = Point2f((body.position .+ offset)...)
end

function get_polygon_vertices(body::RigidBody{2}, shape::PolygonShape; offset = SVector(0.0, 0.0))
    centroid = body.centroid
    e1 = body.axes[1]
    e2 = body.axes[2]

    return [
        Point2f(
            centroid[1] + vertex[1] * e1[1] + vertex[2] * e2[1] + offset[1],
            centroid[2] + vertex[1] * e1[2] + vertex[2] * e2[2] + offset[2],
        )
        for vertex in shape.vertices
    ]
end

function initialize_object(ax, body::RigidBody{2}, shape::PolygonShape; offset = SVector(0.0, 0.0), kwargs...)
    polygon_vertices = Observable(get_polygon_vertices(body, shape; offset))
    plot = poly!(ax, polygon_vertices; kwargs...)
    return (observable = polygon_vertices, plot = plot)
end

function update_object!(polygon_vertices::Observable, body::RigidBody{2}, shape::PolygonShape; offset = SVector(0.0, 0.0))
    polygon_vertices[] = get_polygon_vertices(body, shape; offset)
end

function initialize_object(ax, body::Particle{3}, shape::SphereShape; offset = SVector(0.0, 0.0, 0.0), kwargs...)
    position = Observable(Point3f((body.position .+ offset)...))
    plot = meshscatter!(ax, position;
        marker = Sphere(Point3f(0, 0, 0), 1.0f0),
        markersize = shape.radius,
        kwargs...
    )
    return (observable = position, plot = plot)
end

function update_object!(position::Observable, body::Particle{3}, shape::SphereShape; offset = SVector(0.0, 0.0, 0.0))
    position[] = Point3f((body.position .+ offset)...)
end

function get_polyhedron_vertices(body::RigidBody{3}, shape::PolyhedronShape; offset = SVector(0.0, 0.0, 0.0))
    centroid = body.centroid
    e1 = body.axes[1]
    e2 = body.axes[2]
    e3 = body.axes[3]

    return [
        Point3f(
            centroid[1] + vertex[1] * e1[1] + vertex[2] * e2[1] + vertex[3] * e3[1] + offset[1],
            centroid[2] + vertex[1] * e1[2] + vertex[2] * e2[2] + vertex[3] * e3[2] + offset[2],
            centroid[3] + vertex[1] * e1[3] + vertex[2] * e2[3] + vertex[3] * e3[3] + offset[3],
        )
        for vertex in shape.vertices
    ]
end

function triangulate_faces(faces::Vector{Vector{Int64}})
    triangles = NTuple{3, Int64}[]

    for face in faces
        for i in 2 : length(face) - 1
            push!(triangles, (face[1], face[i], face[i + 1]))
        end
    end

    return triangles
end

function get_polyhedron_edges(vertices, faces)
    edges = Set{Tuple{Int64, Int64}}()

    for face in faces
        for i in eachindex(face)
            a = face[i]
            b = face[mod1(i + 1, length(face))]
            push!(edges, minmax(a, b))
        end
    end

    points = Point3f[]
    for (a, b) in sort!(collect(edges))
        push!(points, vertices[a], vertices[b])
    end

    return points
end

function initialize_object(ax, body::RigidBody{3}, shape::PolyhedronShape;
    offset = SVector(0.0, 0.0, 0.0), edgecolor = :black, edgewidth = 1.5, kwargs...)

    vertices = Observable(get_polyhedron_vertices(body, shape; offset))
    triangles = [GeometryBasics.TriangleFace{Int}(t...) for t in triangulate_faces(shape.faces)]

    polyhedron_mesh = lift(vertices) do points
        GeometryBasics.Mesh(points, triangles)
    end
    mesh_plot = mesh!(ax, polyhedron_mesh; kwargs...)

    edge_points = lift(vertices) do points
        get_polyhedron_edges(points, shape.faces)
    end
    edge_plot = linesegments!(ax, edge_points; color = edgecolor, linewidth = edgewidth)

    return (observable = vertices, plot = (mesh_plot, edge_plot))
end

function update_object!(vertices::Observable, body::RigidBody{3}, shape::PolyhedronShape;
    offset = SVector(0.0, 0.0, 0.0))

    vertices[] = get_polyhedron_vertices(body, shape; offset)
end

function initialize_periodic_images!(ax, bodies::Vector{<:AbstractBody{dim}}, shape_info, box::SVector{dim, Float64}) where dim
    periodic_objects = []

    for indices in CartesianIndices(ntuple(_ -> -1 : 1, dim))
        if iszero(indices)
            continue
        end

        offset = SVector{dim, Float64}(ntuple(i -> indices[i] * box[i], dim))

        for (n, body) in enumerate(bodies)
            properties = get(shape_info, body.type, nothing)
            if !isnothing(properties)
                shape = properties.shape
                kwargs = Base.structdiff(properties, NamedTuple{(:shape,)}((shape,)))
                object = initialize_object(ax, body, shape; offset, kwargs...)
                push!(periodic_objects, (index = n, object = object, shape = shape, offset = offset))
            end
        end
    end

    return periodic_objects
end

function render!(
    trajectories::Trajectories{2},
    shape_info::AbstractDict{Symbol, <:NamedTuple};
    show_box::Bool = true
)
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

    objects = []
    for (n, body) in enumerate(history[1])
        properties = get(shape_info, body.type, nothing)
        if !isnothing(properties)
            shape = properties.shape
            kwargs = Base.structdiff(properties, NamedTuple{(:shape,)}((shape,)))
            object = initialize_object(ax, body, shape; kwargs...)
            push!(objects, (index = n, object = object, shape = shape))
        end
    end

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

    reset_view = Button(
        button_controls[1, 1],
        label = "Reset",
        width = 80,
        height = 30
    )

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
        for object in objects
            body = history[frame][object.index]
            update_object!(object.object.observable, body, object.shape)
        end

        for object in periodic_objects
            body = history[frame][object.index]
            update_object!(object.object.observable, body, object.shape; offset = object.offset)
        end
    end

    on(periodic_toggle.active) do active
        if active
            frame = frame_slider.value[]
            append!(periodic_objects, initialize_periodic_images!(ax, history[frame], shape_info, box))

            xlims!(ax, -box[1], 2 * box[1])
            ylims!(ax, -box[2], 2 * box[2])
        else
            for object in periodic_objects
                delete!(ax, object.object.plot)
            end
            empty!(periodic_objects)

            xlims!(ax, 0, box[1])
            ylims!(ax, 0, box[2])
        end
    end

    println("Rendering initial frame...")
    screen = GLMakie.Screen(visible = false)
    display(screen, fig)

    GLMakie.colorbuffer(screen)
    GLMakie.set_screen_visibility!(screen, true)

    wait(screen)
end

function render!(
    trajectories::Trajectories{3},
    shape_info::AbstractDict{Symbol, <:NamedTuple};
    show_box::Bool = true
)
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
            lines!(scene, [0, box[1]], [i * box[2], i * box[2]], [j * box[3], j * box[3]],
                color = :black, linewidth = 2
            )
            lines!(scene, [i * box[1], i * box[1]], [0, box[2]], [j * box[3], j * box[3]],
                color = :black, linewidth = 2
            )
            lines!(scene, [i * box[1], i * box[1]], [j * box[2], j * box[2]], [0, box[3]],
                color = :black, linewidth = 2
            )
        end
    end

    objects = []
    for (n, body) in enumerate(history[1])
        properties = get(shape_info, body.type, nothing)
        if !isnothing(properties)
            shape = properties.shape
            kwargs = Base.structdiff(properties, NamedTuple{(:shape,)}((shape,)))
            object = initialize_object(scene, body, shape; kwargs...)
            push!(objects, (index = n, object = object, shape = shape))
        end
    end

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

    reset_view = Button(
        button_controls[1, 1],
        label = "Reset",
        width = 80,
        height = 30
    )

    Label(button_controls[1, 2], "Periodic view:")
    periodic_toggle = Toggle(button_controls[1, 3], active = false)

    periodic_objects = []

    on(reset_view.clicks) do _
        reset_camera!(periodic_toggle.active[])
    end

    on(frame_slider.value) do frame
        for object in objects
            body = history[frame][object.index]
            update_object!(object.object.observable, body, object.shape)
        end

        for object in periodic_objects
            body = history[frame][object.index]
            update_object!(object.object.observable, body, object.shape; offset = object.offset)
        end
    end

    on(periodic_toggle.active) do active
        if active
            frame = frame_slider.value[]
            append!(periodic_objects, initialize_periodic_images!(scene, history[frame], shape_info, box))

            reset_camera!(true)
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

            reset_camera!(false)
        end
    end

    println("Rendering initial frame...")
    screen = GLMakie.Screen(visible = false)
    display(screen, fig)

    GLMakie.colorbuffer(screen)
    GLMakie.set_screen_visibility!(screen, true)

    wait(screen)
end