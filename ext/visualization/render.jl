const EXPORT_PX_PER_UNIT = 2

function choose_export_filename(extension::String)
    filename = NativeFileDialog.save_file(; filterlist = extension)
    if isnothing(filename) || isempty(filename)
        return nothing
    end
    if lowercase(splitext(filename)[2]) != "." * extension
        filename *= "." * extension
    end
    return filename
end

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
        marker = Circle,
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

# Draw simulation box boundaries in 2D and 3D.
function draw_simulation_box!(ax, box::SVector{2, Float64})
    lines!(ax,
        [0, box[1], box[1], 0, 0],
        [0, 0, box[2], box[2], 0];
        color = :black, linewidth = 2)
end

function draw_simulation_box!(scene, box::SVector{3, Float64})
    for i in 0 : 1, j in 0 : 1
        lines!(scene, [0, box[1]], [i * box[2], i * box[2]], [j * box[3], j * box[3]];
            color = :black, linewidth = 2)
        lines!(scene, [i * box[1], i * box[1]], [0, box[2]], [j * box[3], j * box[3]];
            color = :black, linewidth = 2)
        lines!(scene, [i * box[1], i * box[1]], [j * box[2], j * box[2]], [0, box[3]];
            color = :black, linewidth = 2)
    end
end

function create_controls(fig, num_frames, start_step, step_period)
    # Controls below the plot, with extra separation from the simulation view
    controls = GridLayout(fig[2, 1], rowgap = 12)
    controls.tellwidth = false
    rowgap!(fig.layout, 18)

    frame_slider = Slider(
        controls[1, 1],
        range = 1 : num_frames,
        startvalue = 1,
        linewidth = 20,
        height = 35,
        tellwidth = false
    )

    step_label = lift(frame_slider.value) do frame
        step = start_step + (frame - 1) * step_period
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

    # Three outlined groups: view, playback, and export
    control_groups = GridLayout(controls[2, 1], colgap = 12)

    for i in 1 : 3
        Box(control_groups[1, i], color = :transparent,
            strokecolor = :gray70, strokewidth = 1,
            tellwidth = false, tellheight = false)
    end

    view_controls = GridLayout(control_groups[1, 1],
        colgap = 8, alignmode = Outside(10))
    reset_view = Button(view_controls[1, 1], label = "Reset Camera", height = 30)
    Label(view_controls[1, 2], "Periodic view:")
    periodic_toggle = Toggle(view_controls[1, 3], active = false)

    playback_controls = GridLayout(control_groups[1, 2],
        colgap = 8, alignmode = Outside(10))
    play_button = Button(playback_controls[1, 1],
        label = "Play", width = 90, height = 30)
    Label(playback_controls[1, 2], "FPS:")
    fps_input = Textbox(playback_controls[1, 3],
        stored_string = "30", width = 55)

    export_controls = GridLayout(control_groups[1, 3],
        colgap = 8, alignmode = Outside(10))
    save_snapshot = Button(export_controls[1, 1],
        label = "Save Snapshot", height = 30)
    save_movie = Button(export_controls[1, 2],
        label = "Save Movie", width = 130, height = 30)

    movie_progress = Observable{Union{Nothing, Int}}(nothing)

    movie_saving = lift(movie_progress) do progress
        !isnothing(progress)
    end

    progress_width = lift(movie_progress) do progress
        Relative(isnothing(progress) ? 1.0 : max(progress, 1) / 100)
    end

    progress_visible = lift(movie_progress) do progress
        !isnothing(progress) && progress > 0
    end

    progress_label = lift(movie_progress) do progress
        isnothing(progress) ? "" : "Saving: $progress%"
    end

    Box(
        export_controls[1, 2],
        color = :gray90,
        height = 30,
        strokewidth = 0,
        tellwidth = false,
        tellheight = false,
        visible = movie_saving,
        z = -2
    )

    Box(
        export_controls[1, 2],
        color = "#6F9FC6",
        width = progress_width,
        height = 30,
        halign = :left,
        strokewidth = 0,
        tellwidth = false,
        tellheight = false,
        visible = progress_visible,
        z = -1
    )

    Label(
        export_controls[1, 2],
        progress_label,
        halign = :center,
        valign = :center,
        tellwidth = false,
        tellheight = false,
        fontsize = 14,
        color = :black,
        visible = movie_saving
    )

    on(movie_saving) do saving
        save_movie.blockscene.visible[] = !saving
    end

    return (
        frame_slider,
        reset_view,
        periodic_toggle,
        play_button,
        fps_input,
        save_snapshot,
        save_movie,
        movie_progress
    )
end

function render!(trajectories::Trajectories{2}, shape_info::AbstractDict{Symbol, <:NamedTuple}; show_box::Bool = true, bond_info = nothing)
    # 1. Input data and validation
    history = trajectories.history
    if isempty(history)
        error("Cannot render an empty trajectory.")
    end
    box = trajectories.box
    show_bonds = !isnothing(bond_info) && !isnothing(history[1].bonds)

    # 2. Initialize figure, axes, and controls
    fig = Figure(size = (1150, 720))
    ax = Axis(fig[1, 1], aspect = DataAspect(), xgridvisible = false, ygridvisible = false)
    deregister_interaction!(ax, :rectanglezoom)
    ax.panbutton = Mouse.left

    xlims!(ax, 0, box[1])
    ylims!(ax, 0, box[2])

    if show_box
        draw_simulation_box!(ax, box)
    end

    frame_slider, reset_view, periodic_toggle, play_button, fps_input, save_snapshot, save_movie, movie_progress =
        create_controls(fig, length(history), trajectories.start, trajectories.period)

    # 3. Initialize graphical objects
    body_objects = initialize_objects(ax, history[1].bodies, shape_info)
    bond_objects = []
    if show_bonds
        bond_objects = initialize_objects(ax, history[1].bonds, bond_info, box)
    end

    periodic_body_objects = []
    periodic_bond_objects = []

    # 4. Register interactive callbacks
    playing = Ref(false)
    playback_id = Ref(0)
    fps = Ref(30.0)

    on(fps_input.stored_string) do value
        new_fps = tryparse(Float64, value)
        if !isnothing(new_fps) && isfinite(new_fps) && new_fps > 0
            fps[] = new_fps
        else
            @warn "FPS must be a positive finite number."
        end
    end

    on(play_button.clicks) do _
        if playing[]
            playing[] = false
            playback_id[] += 1
            play_button.label[] = "Play"
        else
            playing[] = true
            playback_id[] += 1
            current_id = playback_id[]
            play_button.label[] = "Pause"

            @async begin
                while playing[] && playback_id[] == current_id
                    sleep(1 / fps[])
                    if !playing[] || playback_id[] != current_id
                        break
                    end
                    next_frame = mod1(frame_slider.value[] + 1, length(history))
                    set_close_to!(frame_slider, next_frame)
                end
            end
        end
    end

    on(frame_slider.value) do frame
        update_objects!(body_objects, history[frame].bodies)
        update_objects!(periodic_body_objects, history[frame].bodies)
        if show_bonds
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
            if show_bonds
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

    # Export using a separate figure without the interactive controls.
    exporting = Ref(false)

    function initialize_export(frame)
        export_size = Tuple(round.(Int, widths(ax.scene.viewport[])))
        export_fig = Figure(size = export_size)
        export_ax = Axis(export_fig[1, 1], aspect = DataAspect(),
            xgridvisible = false, ygridvisible = false)

        # Remove axes decorations so the exported image contains only the view.
        hidedecorations!(export_ax)
        hidespines!(export_ax)
        export_fig.layout.alignmode = Outside(0)

        current_limits = ax.finallimits[]
        xlims!(export_ax, current_limits.origin[1],
            current_limits.origin[1] + current_limits.widths[1])
        ylims!(export_ax, current_limits.origin[2],
            current_limits.origin[2] + current_limits.widths[2])

        if show_box
            draw_simulation_box!(export_ax, box)
        end

        export_bodies = initialize_objects(export_ax, history[frame].bodies, shape_info)
        export_bonds = show_bonds ?
            initialize_objects(export_ax, history[frame].bonds, bond_info, box) : []

        export_periodic_bodies = []
        export_periodic_bonds = []
        if periodic_toggle.active[]
            export_periodic_bodies = initialize_periodic_images!(
                export_ax, history[frame].bodies, shape_info, box)
            if show_bonds
                export_periodic_bonds = initialize_objects(
                    export_ax, history[frame].bonds, bond_info, box;
                    offsets = get_periodic_offsets(box))
            end
        end

        function update_export_frame!(next_frame)
            update_objects!(export_bodies, history[next_frame].bodies)
            update_objects!(export_periodic_bodies, history[next_frame].bodies)
            if show_bonds
                update_objects!(export_bonds, history[next_frame].bonds)
                update_objects!(export_periodic_bonds, history[next_frame].bonds)
            end
        end

        return export_fig, update_export_frame!
    end

    on(save_snapshot.clicks) do _
        if exporting[]
            return
        end
        filename = choose_export_filename("png")
        if isnothing(filename)
            return
        end
        exporting[] = true
        @async begin
            try
                frame = frame_slider.value[]
                export_fig, _ = initialize_export(frame)
                save(filename, export_fig; px_per_unit = EXPORT_PX_PER_UNIT)
                println("Saved snapshot: $filename")
            catch err
                @error "Failed to save snapshot" exception = (err, catch_backtrace())
            finally
                exporting[] = false
            end
        end
    end

    on(save_movie.clicks) do _
        if exporting[]
            return
        end
        filename = choose_export_filename("mp4")
        if isnothing(filename)
            return
        end
        exporting[] = true
        playing[] = false
        playback_id[] += 1
        play_button.label[] = "Play"
        @async begin
            try
                movie_progress[] = 0
                yield()

                export_fig, update_export_frame! = initialize_export(1)
                record(export_fig, filename, 1:length(history);
                    framerate = round(Int, fps[]), px_per_unit = EXPORT_PX_PER_UNIT) do frame
                    update_export_frame!(frame)

                    progress = 100 * (frame - 1) ÷ length(history)
                    if progress != movie_progress[]
                        movie_progress[] = progress
                        yield()
                    end
                end
                movie_progress[] = 100
                println("Saved movie: $filename")
                sleep(0.15)
            catch err
                @error "Failed to save movie" exception = (err, catch_backtrace())
            finally
                movie_progress[] = nothing
                exporting[] = false
            end
        end
    end

    # 5. Display
    println("Rendering...")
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
    show_bonds = !isnothing(bond_info) && !isnothing(history[1].bonds)

    # 2. Initialize figure, axes, and controls
    fig = Figure(size = (1150, 720))
    ax = LScene(fig[1, 1], show_axis = false)
    scene = ax.scene
    cam3d!(scene; zoom_shift_lookat = true)

    box_center = Point3f(box[1] / 2, box[2] / 2, box[3] / 2)
    box_extent = maximum(box)
    up = Vec3f(0, 0, 1)

    eye = Point3f(box_center .+ box_extent .* Vec3f(1.5, -2.0, 1.2))
    update_cam!(scene, eye, box_center, up)

    if show_box
        draw_simulation_box!(scene, box)
    end

    frame_slider, reset_view, periodic_toggle, play_button, fps_input, save_snapshot, save_movie, movie_progress =
        create_controls(fig, length(history), trajectories.start, trajectories.period)

    # 3. Initialize graphical objects
    body_objects = initialize_objects(scene, history[1].bodies, shape_info)
    bond_objects = []
    if show_bonds
        bond_objects = initialize_objects(scene, history[1].bonds, bond_info, box)
    end

    periodic_body_objects = []
    periodic_bond_objects = []

    # 4. Register interactive callbacks
    playing = Ref(false)
    playback_id = Ref(0)
    fps = Ref(30.0)

    on(fps_input.stored_string) do value
        new_fps = tryparse(Float64, value)
        if !isnothing(new_fps) && isfinite(new_fps) && new_fps > 0
            fps[] = new_fps
        else
            @warn "FPS must be a positive finite number."
        end
    end

    on(play_button.clicks) do _
        if playing[]
            playing[] = false
            playback_id[] += 1
            play_button.label[] = "Play"
        else
            playing[] = true
            playback_id[] += 1
            current_id = playback_id[]
            play_button.label[] = "Pause"

            @async begin
                while playing[] && playback_id[] == current_id
                    sleep(1 / fps[])
                    if !playing[] || playback_id[] != current_id
                        break
                    end
                    next_frame = mod1(frame_slider.value[] + 1, length(history))
                    set_close_to!(frame_slider, next_frame)
                end
            end
        end
    end

    on(frame_slider.value) do frame
        update_objects!(body_objects, history[frame].bodies)
        update_objects!(periodic_body_objects, history[frame].bodies)
        if show_bonds
            update_objects!(bond_objects, history[frame].bonds)
            update_objects!(periodic_bond_objects, history[frame].bonds)
        end
    end

    on(periodic_toggle.active) do active
        if active
            frame = frame_slider.value[]
            append!(periodic_body_objects,
                initialize_periodic_images!(scene, history[frame].bodies, shape_info, box))
            if show_bonds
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

    # Export using a separate figure without the interactive controls.
    exporting = Ref(false)

    function initialize_export(frame)
        export_size = Tuple(round.(Int, widths(scene.viewport[])))
        export_fig = Figure(size = export_size)

        # Disable automatic centering on the export scene. Otherwise Makie's
        # display/recording initialization can replace the selected camera.
        export_ax = LScene(export_fig[1, 1], show_axis = false,
            scenekw = (center = false,))
        export_scene = export_ax.scene
        cam3d!(export_scene; zoom_shift_lookat = true, center = false)

        # The camera must be copied AFTER the export scene has a valid viewport.
        # Otherwise GLMakie can reset it during the first render.
        source_camera = cameracontrols(scene)
        export_camera = cameracontrols(export_scene)
        export_camera.fov[] = source_camera.fov[]
        export_camera.near[] = source_camera.near[]
        export_camera.far[] = source_camera.far[]

        if show_box
            draw_simulation_box!(export_scene, box)
        end

        export_bodies = initialize_objects(export_scene, history[frame].bodies, shape_info)
        export_bonds = show_bonds ?
            initialize_objects(export_scene, history[frame].bonds, bond_info, box) : []

        export_periodic_bodies = []
        export_periodic_bonds = []
        if periodic_toggle.active[]
            export_periodic_bodies = initialize_periodic_images!(
                export_scene, history[frame].bodies, shape_info, box)
            if show_bonds
                export_periodic_bonds = initialize_objects(
                    export_scene, history[frame].bonds, bond_info, box;
                    offsets = get_periodic_offsets(box))
            end
        end

        function update_export_frame!(next_frame)
            update_objects!(export_bodies, history[next_frame].bodies)
            update_objects!(export_periodic_bodies, history[next_frame].bodies)
            if show_bonds
                update_objects!(export_bonds, history[next_frame].bonds)
                update_objects!(export_periodic_bonds, history[next_frame].bonds)
            end
        end

        # Initialize the export scene before copying the interactive camera.
        # This prevents the initial GLMakie render from resetting the camera.
        export_screen = GLMakie.Screen(visible = false, px_per_unit = EXPORT_PX_PER_UNIT)
        display(export_screen, export_fig)
        GLMakie.colorbuffer(export_screen)

        # Apply the exact interactive camera pose after the initial render.
        update_cam!(export_scene, source_camera.eyeposition[],
            source_camera.lookat[], source_camera.upvector[])
        export_camera.settings.center[] = false

        return export_fig, export_screen, update_export_frame!
    end

    on(save_snapshot.clicks) do _
        if exporting[]
            return
        end
        filename = choose_export_filename("png")
        if isnothing(filename)
            return
        end
        exporting[] = true
        @async begin
            try
                frame = frame_slider.value[]
                _, export_screen, _ = initialize_export(frame)

                # Capture the initialized screen, avoiding a second camera reset.
                save(filename, GLMakie.colorbuffer(export_screen))
                println("Saved snapshot: $filename")
            catch err
                @error "Failed to save snapshot" exception = (err, catch_backtrace())
            finally
                exporting[] = false
            end
        end
    end

    on(save_movie.clicks) do _
        if exporting[]
            return
        end
        filename = choose_export_filename("mp4")
        if isnothing(filename)
            return
        end
        exporting[] = true
        playing[] = false
        playback_id[] += 1
        play_button.label[] = "Play"
        @async begin
            try
                movie_progress[] = 0
                yield()

                export_fig, _, update_export_frame! = initialize_export(1)

                # VideoStream normally calls update_state_before_display!, which
                # recenters 3D scenes. Skip this implicit reset when recording.
                # Makie uses its bundled FFMPEG_jll encoder automatically.
                record(export_fig, filename, eachindex(history);
                    framerate = round(Int, fps[]), update = false,
                    px_per_unit = EXPORT_PX_PER_UNIT) do frame
                    update_export_frame!(frame)

                    progress = 100 * (frame - 1) ÷ length(history)
                    if progress != movie_progress[]
                        movie_progress[] = progress
                        yield()
                    end
                end
                movie_progress[] = 100
                println("Saved movie: $filename")
                sleep(0.15)
            catch err
                @error "Failed to save movie" exception = (err, catch_backtrace())
            finally
                movie_progress[] = nothing
                exporting[] = false
            end
        end
    end

    # 5. Display
    println("Rendering...")
    screen = GLMakie.Screen(visible = false)
    display(screen, fig)

    GLMakie.colorbuffer(screen)

    # Store the initial camera state
    camera = cameracontrols(scene)
    initial_camera = (
        eyeposition = camera.eyeposition[],
        lookat = camera.lookat[],
        upvector = camera.upvector[],
        fov = camera.fov[],
        near = camera.near[],
        far = camera.far[],
    )

    camera.settings.center[] = false

    on(reset_view.clicks) do _
        camera.fov[] = initial_camera.fov
        camera.near[] = initial_camera.near
        camera.far[] = initial_camera.far

        update_cam!(
            scene,
            initial_camera.eyeposition,
            initial_camera.lookat,
            initial_camera.upvector
        )
    end

    GLMakie.set_screen_visibility!(screen, true)

    wait(screen)
end