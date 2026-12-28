abstract type AbstractInteraction{dim} end

###########################################################################################################################################
# Lennard-Jones
###########################################################################################################################################
struct LennardJonesParameters
    ϵ::Float64
    σ::Float64
    r_cut::Float64
end

struct LennardJones{dim, NeighborListType <: AbstractNeighborList{dim}} <: AbstractInteraction{dim}
    parameters::Dict{Tuple{Symbol, Symbol}, LennardJonesParameters}

    neighbor_list::NeighborListType

    multithreaded::Bool
end

function LennardJones(parameters::Vector{Tuple{Symbol, Symbol, LennardJonesParameters}}, neighbor_list::NeighborListType; multithreaded::Bool = false) where {dim, NeighborListType <: AbstractNeighborList{dim}}
    symmetrized_parameters = Dict{Tuple{Symbol, Symbol}, LennardJonesParameters}()
    for (type1, type2, params) in parameters
        symmetrized_parameters[type1, type2] = symmetrized_parameters[type2, type1] = params
    end

    if neighbor_list isa FixedBondList
        for (particle, neighbors) in neighbor_list.bonds
            for neighbor in neighbors
                if !haskey(symmetrized_parameters, (particle.type, neighbor.type))
                    throw(ArgumentError("Missing interaction parameters for bond between $(particle.type) and $(neighbor.type)"))
                end
            end
        end
    end

    return LennardJones{dim, NeighborListType}(symmetrized_parameters, neighbor_list, multithreaded)
end

function LennardJones(parameters::LennardJonesParameters, bond_list::FixedBondList{dim}; multithreaded::Bool = false) where dim
    symmetrized_parameters = Dict{Tuple{Symbol, Symbol}, LennardJonesParameters}()

    for (particle, neighbors) in bond_list.bonds
        for neighbor in neighbors
            symmetrized_parameters[particle.type, neighbor.type] = parameters
        end
    end

    return LennardJones{dim, FixedBondList{dim}}(symmetrized_parameters, bond_list, multithreaded)
end

function compute_forces!(lennard_jones::LennardJones{dim, CellList{dim}}) where dim
    neighbor_list = lennard_jones.neighbor_list
    particles = neighbor_list.particles
    box = neighbor_list.box
    cell_sizes = neighbor_list.cell_sizes
    cell_counts = neighbor_list.cell_counts
    start_index = neighbor_list.start_index
    next_index = neighbor_list.next_index
    parameters = lennard_jones.parameters

    cell_offsets = CartesianIndices(ntuple(_ -> -1 : 1, dim))

    @use_threads lennard_jones.multithreaded for particle in particles
        position = SVector{dim, Float64}(particle.position)
        cell = floor.(Int64, wrap.(position, box) ./ cell_sizes)
        force = zero(SVector{dim, Float64})

        for offset in cell_offsets
            offset_cell_indices = wrap.(cell + SVector{dim, Int64}(Tuple(offset)), cell_counts) .+ 1
            index = start_index[offset_cell_indices...]
            while index > 0
                neighbor = particles[index]
                if particle !== neighbor && !same_rigid_body(particle, neighbor)
                    params = get(parameters, (particle.type, neighbor.type), nothing)
                    if params !== nothing
                        Δr = wrap_displacement.(position - SVector{dim, Float64}(neighbor.position), box)
                        Δr² = dot(Δr, Δr)
                        if 0.0 < Δr² < params.r_cut^2
                            val = (params.σ^2 / Δr²)^3
                            coef = params.ϵ * (48.0 * val - 24.0) * val / Δr²

                            force += coef * Δr
                        end
                    end
                end
                index = next_index[index]
            end
        end
        particle.force .+= force
    end
end

function compute_forces!(lennard_jones::LennardJones{dim, FixedBondList{dim}}) where dim
    bond_list = lennard_jones.neighbor_list
    box = bond_list.box
    parameters = lennard_jones.parameters

    @use_threads lennard_jones.multithreaded for (particle, neighbors) in bond_list.bonds
        position = SVector{dim, Float64}(particle.position)
        force = zero(SVector{dim, Float64})
        for neighbor in neighbors
            params = parameters[particle.type, neighbor.type]
            Δr = wrap_displacement.(position - SVector{dim, Float64}(neighbor.position), box)
            Δr² = dot(Δr, Δr)
            if 0.0 < Δr² < params.r_cut^2
                val = (params.σ^2 / Δr²)^3
                coef = params.ϵ * (48.0 * val - 24.0) * val / Δr²

                force += coef * Δr
            end
        end
        particle.force .+= force
    end
end

###########################################################################################################################################
# Morse
###########################################################################################################################################
struct MorseParameters
    D0::Float64
    α::Float64
    r0::Float64
    r_cut::Float64
end

struct Morse{dim, NeighborListType <: AbstractNeighborList{dim}} <: AbstractInteraction{dim}
    parameters::Dict{Tuple{Symbol, Symbol}, MorseParameters}

    neighbor_list::NeighborListType

    multithreaded::Bool
end

function Morse(parameters::Vector{Tuple{Symbol, Symbol, MorseParameters}}, neighbor_list::NeighborListType; multithreaded::Bool = false) where {dim, NeighborListType <: AbstractNeighborList{dim}}
    symmetrized_parameters = Dict{Tuple{Symbol, Symbol}, MorseParameters}()
    for (type1, type2, params) in parameters
        symmetrized_parameters[type1, type2] = symmetrized_parameters[type2, type1] = params
    end

    if neighbor_list isa FixedBondList
        for (particle, neighbors) in neighbor_list.bonds
            for neighbor in neighbors
                if !haskey(symmetrized_parameters, (particle.type, neighbor.type))
                    throw(ArgumentError("Missing interaction parameters for bond between $(particle.type) and $(neighbor.type)"))
                end
            end
        end
    end

    return Morse{dim, NeighborListType}(symmetrized_parameters, neighbor_list, multithreaded)
end

function Morse(parameters::MorseParameters, bond_list::FixedBondList{dim}; multithreaded::Bool = false) where dim
    symmetrized_parameters = Dict{Tuple{Symbol, Symbol}, MorseParameters}()

    for (particle, neighbors) in bond_list.bonds
        for neighbor in neighbors
            symmetrized_parameters[particle.type, neighbor.type] = parameters
        end
    end

    return Morse{dim, FixedBondList{dim}}(symmetrized_parameters, bond_list, multithreaded)
end

function compute_forces!(morse::Morse{dim, CellList{dim}}) where dim
    neighbor_list = morse.neighbor_list
    particles = neighbor_list.particles
    box = neighbor_list.box
    cell_sizes = neighbor_list.cell_sizes
    cell_counts = neighbor_list.cell_counts
    start_index = neighbor_list.start_index
    next_index = neighbor_list.next_index
    parameters = morse.parameters

    cell_offsets = CartesianIndices(ntuple(_ -> -1 : 1, dim))

    @use_threads morse.multithreaded for particle in particles
        position = SVector{dim, Float64}(particle.position)
        cell = floor.(Int64, wrap.(position, box) ./ cell_sizes)
        force = zero(SVector{dim, Float64})

        for offset in cell_offsets
            cell_indices = wrap.(cell + SVector{dim, Int64}(Tuple(offset)), cell_counts) .+ 1
            index = start_index[cell_indices...]
            while index > 0
                neighbor = particles[index]
                if particle !== neighbor && !same_rigid_body(particle, neighbor)
                    params = get(parameters, (particle.type, neighbor.type), nothing)
                    if params !== nothing
                        Δr = wrap_displacement.(position - SVector{dim, Float64}(neighbor.position), box)
                        Δr² = dot(Δr, Δr)
                        if 0.0 < Δr² < params.r_cut^2
                            r = sqrt(Δr²)
                            val = exp(-params.α * (r - params.r0))
                            coef = 2 * params.α * params.D0 * val * (val - 1.0) / r

                            force += coef * Δr
                        end
                    end
                end
                index = next_index[index]
            end
        end
        particle.force .+= force
    end
end

function compute_forces!(morse::Morse{dim, FixedBondList{dim}}) where dim
    bond_list = morse.neighbor_list
    box = bond_list.box
    parameters = morse.parameters

    @use_threads morse.multithreaded for (particle, neighbors) in bond_list.bonds
        position = SVector{dim, Float64}(particle.position)
        force = zero(SVector{dim, Float64})
        for neighbor in neighbors
            params = parameters[particle.type, neighbor.type]
            Δr = wrap_displacement.(position - SVector{dim, Float64}(neighbor.position), box)
            Δr² = dot(Δr, Δr)
            if 0.0 < Δr² < params.r_cut^2
                r = sqrt(Δr²)
                val = exp(-params.α * (r - params.r0))
                coef = 2 * params.α * params.D0 * val * (val - 1.0) / r

                force += coef * Δr
            end
        end
        particle.force .+= force
    end
end

###########################################################################################################################################
# Harmonic Bond
###########################################################################################################################################
struct HarmonicBondParameters
    k::Float64
    r0::Float64
end

struct HarmonicBond{dim} <: AbstractInteraction{dim}
    parameters::Dict{Tuple{Symbol, Symbol}, HarmonicBondParameters}

    bond_list::FixedBondList{dim}

    multithreaded::Bool
end

function HarmonicBond(parameters::Vector{Tuple{Symbol, Symbol, HarmonicBondParameters}}, bond_list::FixedBondList{dim}; multithreaded::Bool = false) where dim
    symmetrized_parameters = Dict{Tuple{Symbol, Symbol}, HarmonicBondParameters}()
    for (type1, type2, params) in parameters
        symmetrized_parameters[type1, type2] = symmetrized_parameters[type2, type1] = params
    end

    for (particle, neighbors) in bond_list.bonds
        for neighbor in neighbors
            if !haskey(symmetrized_parameters, (particle.type, neighbor.type))
                throw(ArgumentError("Missing interaction parameters for bond between $(particle.type) and $(neighbor.type)"))
            end
        end
    end

    return HarmonicBond{dim}(symmetrized_parameters, bond_list, multithreaded)
end

function HarmonicBond(parameters::HarmonicBondParameters, bond_list::FixedBondList{dim}; multithreaded::Bool = false) where dim
    symmetrized_parameters = Dict{Tuple{Symbol, Symbol}, HarmonicBondParameters}()

    for (particle, neighbors) in bond_list.bonds
        for neighbor in neighbors
            symmetrized_parameters[particle.type, neighbor.type] = parameters
        end
    end

    return HarmonicBond{dim}(symmetrized_parameters, bond_list, multithreaded)
end

function compute_forces!(harmonic_bond::HarmonicBond{dim}) where dim
    bond_list = harmonic_bond.bond_list
    box = bond_list.box
    parameters = harmonic_bond.parameters

    @use_threads harmonic_bond.multithreaded for (particle, neighbors) in bond_list.bonds
        position = SVector{dim, Float64}(particle.position)
        force = zero(SVector{dim, Float64})
        for neighbor in neighbors
            params = parameters[particle.type, neighbor.type]
            Δr = wrap_displacement.(position - SVector{dim, Float64}(neighbor.position), box)

            if params.r0 == 0
                force -= params.k * Δr
            else
                Δr² = dot(Δr, Δr)
                if Δr² > 0.0
                    force -= params.k * (1 - params.r0 / sqrt(Δr²)) * Δr
                end
            end
        end
        particle.force .+= force
    end
end