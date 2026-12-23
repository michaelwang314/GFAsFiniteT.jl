function initialize_object(ax, body::Particle{2}, shape::DiskShape; kwargs...)
    center = Observable(Point2f(body.position...))
    scatter!(ax, center;
        marker = :circle,
        markersize = 2 * shape.radius,
        markerspace = :data,
        kwargs...
    )
    return center
end

function update_object!(center::Observable, body::Particle{2}, shape::DiskShape)
    center[] = Point2f(body.position...)
end

function get_polygon_vertices(body::RigidBody{2}, shape::PolygonShape)
    centroid = body.centroid
    e1 = body.axes[1]
    e2 = body.axes[2]

    return [
        Point2f(
            centroid[1] + vertex[1] * e1[1] + vertex[2] * e2[1],
            centroid[2] + vertex[1] * e1[2] + vertex[2] * e2[2],
        )
        for vertex in shape.vertices
    ]
end

function initialize_object(ax, body::RigidBody{2}, shape::PolygonShape; kwargs...)
    polygon_vertices = Observable(get_polygon_vertices(body, shape))
    poly!(ax, polygon_vertices; kwargs...)
    return polygon_vertices
end

function update_object!(polygon_vertices::Observable, body::RigidBody{2}, shape::PolygonShape)
    polygon_vertices[] = get_polygon_vertices(body, shape)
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

    reset_view = Button(fig[1, 1, TopLeft()], label = "Reset", width = 70, height = 30)
    on(reset_view.clicks) do _
        xlims!(ax, 0, box[1])
        ylims!(ax, 0, box[2])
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

    controls = GridLayout(fig[2, 1])
    controls.tellwidth = false
    colsize!(controls, 1, Relative(0.75))
    frame_slider = Slider(
        controls[1, 1],
        range = 1:length(history),
        startvalue = 1,
        tellwidth = false,
    )
    step_label = lift(frame_slider.value) do frame
        step = trajectories.start + (frame - 1) * trajectories.period
        "Step: $step"
    end
    Label(controls[2, 1], step_label, halign = :center)

    on(frame_slider.value) do frame
        for object in objects
            body = history[frame][object.index]
            update_object!(object.object, body, object.shape)
        end
    end

    println("Rendering initial frame...")
    screen = GLMakie.Screen(visible = false)
    display(screen, fig)

    GLMakie.colorbuffer(screen)
    GLMakie.set_screen_visibility!(screen, true)

    wait(screen)
end