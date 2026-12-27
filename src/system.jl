mutable struct SimulationClock
    step::Int64
    simulation_time::Float64
    dt::Union{Nothing, Float64}
    total_steps::Union{Nothing, Int64}

    wall_start_time::Union{Nothing, Float64}
    run_start_step::Union{Nothing, Int64}
    last_reported_time::Union{Nothing, Float64}
    last_reported_step::Union{Nothing, Int64}
end

function SimulationClock()
    return SimulationClock(0, 0.0, nothing, nothing, nothing, nothing, nothing, nothing)
end

function report_progress!(clock::SimulationClock)
    current_time = time()
    interval_time = current_time - clock.last_reported_time
    elapsed = current_time - clock.wall_start_time
    completed = clock.step - clock.run_start_step
    total = clock.total_steps - clock.run_start_step
    rate = (clock.step - clock.last_reported_step) / interval_time
    remaining = (clock.total_steps - clock.step) / rate

    println(
        hr_min_sec(elapsed), " | ",
        completed, "/", total, " (", round(completed / total * 100, digits = 1), "%) | ",
        round(rate, digits = 1), " steps/s | ",
        hr_min_sec(remaining)
    )

    clock.last_reported_time = current_time
    clock.last_reported_step = clock.step
end

mutable struct System{dim}
    bodies::Vector{AbstractBody{dim}}
    neighbor_lists::Vector{AbstractNeighborList{dim}}
    interactions::Vector{AbstractInteraction{dim}}
    external_forces::Vector{AbstractExternalForce{dim}}
    integrators::Vector{AbstractIntegrator{dim}}

    callbacks::Vector{Callback}

    clock::SimulationClock

    box::SVector{dim,Float64}
end

function System(box::Union{AbstractVector{<:Real}, Tuple{Vararg{Real}}})
    dim = length(box)

    return System{dim}(
        AbstractBody{dim}[],
        AbstractNeighborList{dim}[],
        AbstractInteraction{dim}[],
        AbstractExternalForce{dim}[],
        AbstractIntegrator{dim}[],
        Callback[],
        SimulationClock(),
        SVector{dim,Float64}(box),
    )
end

function add_component!(system::System{dim}, body::AbstractBody{dim}) where dim
    push!(system.bodies, body)
end

function add_component!(system::System{dim}, neighbor_list::AbstractNeighborList{dim}) where dim
    if neighbor_list.box != system.box
        throw(ArgumentError("Neighbor list box does not match system box"))
    end

    push!(system.neighbor_lists, neighbor_list)
end

function add_component!(system::System{dim}, interaction::AbstractInteraction{dim}) where dim
    push!(system.interactions, interaction)
end

function add_component!(system::System{dim}, external_force::AbstractExternalForce{dim}) where dim
    push!(system.external_forces, external_force)
end

function add_component!(system::System{dim}, integrator::AbstractIntegrator{dim}) where dim
    if integrator.box != system.box
        throw(ArgumentError("Integrator box does not match system box"))
    end

    if isnothing(system.clock.dt)
        system.clock.dt = integrator.dt
    elseif integrator.dt != system.clock.dt
        throw(ArgumentError("Integrator dt does not match system dt"))
    end

    push!(system.integrators, integrator)
end

function add_component!(system::System, callback::Callback)
    push!(system.callbacks, callback)
end

function add_component!(system::System, components::AbstractVector)
    for component in components
        add_component!(system, component)
    end
end

function add_components!(system::System, components...)
    for component in components
        add_component!(system, component)
    end
end

mutable struct Trajectories{dim, BodyType <: AbstractBody{dim}}
    tracked_bodies::Vector{BodyType}
    tracked_bonds::Union{Nothing, Vector{Tuple{Particle{dim}, Particle{dim}}}}

    history::Vector{NamedTuple{
        (:bodies, :bonds),
        Tuple{
            Vector{BodyType},
            Union{Nothing, Vector{Tuple{Particle{dim}, Particle{dim}}}}
        }
    }}

    start::Int64
    period::Int64
    box::SVector{dim, Float64}
end

function Trajectories(
    tracked_bodies::Vector{BodyType},
    period::Int64,
    box::Union{AbstractVector{<:Real}, Tuple{Vararg{Real}}};
    tracked_bonds::Union{Nothing, FixedBondList{dim}, Vector{Tuple{Particle{dim}, Particle{dim}}}} = nothing,
    start::Int64 = 1
) where {dim, BodyType <: AbstractBody{dim}}
    if length(box) != dim
        throw(DimensionMismatch("Box dimension $(length(box)) does not match body dimension $dim."))
    end

    if !isnothing(tracked_bonds)
        tracked_bonds = get_unique_bond_pairs(tracked_bonds)
    end

    Snapshot = NamedTuple{(:bodies, :bonds),
        Tuple{
            Vector{BodyType}, 
            Union{Nothing, Vector{Tuple{Particle{dim}, Particle{dim}}}}
        }
    }
    history = Snapshot[]

    return Trajectories{dim, BodyType}(
        tracked_bodies,
        tracked_bonds,
        history,
        start,
        period,
        SVector{dim, Float64}(box)
    )
end

function run_simulation!(
    system::System{dim}, num_steps::Int64;
    trajectories::Union{
        Trajectories{dim},
        AbstractVector{<:Trajectories{dim}},
        Tuple{Vararg{Trajectories{dim}}},
        Nothing
    } = nothing,
    message_interval::Union{Float64, Nothing} = 10.0
) where dim
    if isnothing(trajectories)
        trajectories = ()
    elseif trajectories isa Trajectories
        trajectories = (trajectories,)
    end
    
    clock = system.clock
    clock.total_steps = clock.step + num_steps
    if !isnothing(message_interval)
        current_time = time()
        
        clock.wall_start_time = current_time
        clock.run_start_step = clock.step
        clock.last_reported_time = current_time
        clock.last_reported_step = clock.step
    end

    for callback in system.callbacks
        if callback.start == 0 && clock.step == 0
            callback.func(callback.input..., callback.output)
        end
    end
    
    for trajectory in trajectories
        if trajectory.start == 0 && clock.step == 0
            push!(trajectory.history, 
                deepcopy((bodies = trajectory.tracked_bodies, bonds = trajectory.tracked_bonds))
            )
        end
    end

    for _ = 1 : num_steps        
        for interaction in system.interactions
            compute_forces!(interaction)
        end

        for external_force in system.external_forces
            compute_forces!(external_force) 
        end

        for integrator in system.integrators
            update_bodies!(integrator)
        end

        for neighbor_list in system.neighbor_lists
            update_neighbor_list!(neighbor_list)
        end

        clock.step += 1
        clock.simulation_time = clock.step * clock.dt

        for callback in system.callbacks
            if clock.step >= callback.start && (clock.step - callback.start) % callback.period == 0
                callback.func(callback.input..., callback.output)
            end
        end

        for trajectory in trajectories
            if clock.step >= trajectory.start && (clock.step - trajectory.start) % trajectory.period == 0
                push!(trajectory.history, 
                    deepcopy((bodies = trajectory.tracked_bodies, bonds = trajectory.tracked_bonds))
                )
            end
        end

        if !isnothing(message_interval)
            if time() - clock.last_reported_time >= message_interval || clock.step == clock.total_steps
                report_progress!(clock)
            end
        end
    end
    if !isnothing(message_interval)
        println("Average steps/s: ", round(num_steps / (time() - clock.wall_start_time), digits = 1))
    end
end