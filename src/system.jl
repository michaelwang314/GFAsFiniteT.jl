mutable struct System{dim}
    bodies::Vector{AbstractBody{dim}}
    neighbor_lists::Vector{AbstractNeighborList{dim}}
    interactions::Vector{AbstractInteraction{dim}}
    external_forces::Vector{AbstractExternalForce{dim}}
    active_forces::Vector{AbstractActiveForce{dim}}
    integrators::Vector{AbstractIntegrator{dim}}

    callbacks::Any

    dt::Union{Nothing,Float64}
    step::Int64
    time::Float64

    box::SVector{dim,Float64}
end

function System(box::Union{AbstractVector{<:Real}, Tuple{Vararg{Real}}})
    dim = length(box)

    return System{dim}(
        AbstractBody{dim}[],
        AbstractNeighborList{dim}[],
        AbstractInteraction{dim}[],
        AbstractExternalForce{dim}[],
        AbstractActiveForce{dim}[],
        AbstractIntegrator{dim}[],
        nothing,
        nothing,
        0,
        0.0,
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

function add_component!(system::System{dim}, active_force::AbstractActiveForce{dim}) where dim
    push!(system.active_forces, active_force)
end

function add_component!(system::System{dim}, integrator::AbstractIntegrator{dim}) where dim
    if integrator.box != system.box
        throw(ArgumentError("Integrator box does not match system box"))
    end

    if isnothing(system.dt)
        system.dt = integrator.dt
    elseif integrator.dt != system.dt
        throw(ArgumentError("Integrator dt does not match system dt"))
    end

    push!(system.integrators, integrator)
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

mutable struct Trajectories
    history::Vector{Vector{<:AbstractBody}}

    start::Int64
    period::Int64
end

function Trajectories(period::Int64; start::Int64 = 1)
    return Trajectories(Vector{<:AbstractBody}[], start, period)
end

function run_simulation!(system::System, num_steps::Int64; trajectories::Union{Trajectories, Nothing} = nothing, message_interval::Union{Float64, Nothing} = 10.0)
    prev_step = 0
    time_elapsed = 0.0
    interval_start = time()
    for step = 1 : num_steps        
        for interaction in system.interactions
            compute_forces!(interaction)
        end

        for external_force in system.external_forces
            compute_forces!(external_force) 
        end

        for active_force in system.active_forces
            compute_forces!(active_force)
        end

        for integrator in system.integrators
            update_bodies!(integrator)
        end

        for neighbor_list in system.neighbor_lists
            update_neighbor_list!(neighbor_list)
        end

        system.step += 1
        system.time = system.step * system.dt

        if !isnothing(trajectories) && system.step >= trajectories.start && system.step % trajectories.period == 0
            push!(trajectories.history, deepcopy(system.bodies))
        end

        if !isnothing(message_interval)
            interval_time = time() - interval_start
            if interval_time > message_interval || step == num_steps
                time_elapsed += interval_time
                rate = (step - prev_step) / interval_time
                println(hr_min_sec(time_elapsed), " | ",
                        step, "/", num_steps, " (", round(step / num_steps * 100, digits = 1), "%) | ",
                        round(rate, digits = 1), " steps/s | ",
                        hr_min_sec((num_steps - step) / rate))
                prev_step = step
                interval_start = time()
            end
        end
    end
    println("Average steps/s: ", round(num_steps / time_elapsed, digits = 1))
end