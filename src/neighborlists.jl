abstract type AbstractNeighborList{dim} end

###########################################################################################################################################
# 
###########################################################################################################################################
struct FixedBondList{dim} <: AbstractNeighborList{dim}
    bonds::Vector{Tuple{Particle{dim}, Vector{Particle{dim}}}}

    box::SVector{dim, Float64}
end

function FixedBondList(pairs::AbstractVector, box::Union{AbstractVector{<:Real}, Tuple{Vararg{Real}}})
    if isempty(pairs)
        throw(ArgumentError("Bond list cannot be empty."))
    end
    dim = length(first(pairs)[1].position)
    if length(box) != dim
        throw(DimensionMismatch("Box dimension $(length(box)) does not match particle dimension $dim."))
    end

    bonds = Tuple{Particle{dim}, Vector{Particle{dim}}}[]
    for (p1, neighbors) in pairs
        for p2 in (neighbors isa Particle ? (neighbors,) : neighbors)
            if p1 === p2 
                throw(ArgumentError("A particle cannot be bonded to itself."))
            end

            for (particle, neighbor) in ((p1, p2), (p2, p1))
                index = findfirst(entry -> entry[1] === particle, bonds)

                if isnothing(index)
                    push!(bonds, (particle, Particle{dim}[neighbor]))
                elseif !any(p -> p === neighbor, bonds[index][2])
                    push!(bonds[index][2], neighbor)
                end
            end
        end
    end

    return FixedBondList{dim}(bonds, SVector{dim, Float64}(box))
end

function get_unique_bond_pairs(bonds::Vector{Tuple{Particle{dim}, Particle{dim}}}) where dim
    bond_pairs = Tuple{Particle{dim}, Particle{dim}}[]
    for (p1, p2) in bonds
        if !any((q1 === p1 && q2 === p2) || (q1 === p2 && q2 === p1) for (q1, q2) in bond_pairs)
            push!(bond_pairs, (p1, p2))
        end
    end

    return bond_pairs
end

function get_unique_bond_pairs(bond_list::FixedBondList{dim}) where dim
    bond_pairs = Tuple{Particle{dim}, Particle{dim}}[]
    for (particle, neighbors) in bond_list.bonds
        for neighbor in neighbors
            push!(bond_pairs, (particle, neighbor))
        end
    end

    return get_unique_bond_pairs(bond_pairs)
end


###########################################################################################################################################
# 
###########################################################################################################################################

mutable struct CellList{dim} <: AbstractNeighborList{dim}
    particles::Vector{Particle{dim}}
    start_index::Array{Int64, dim}
    next_index::Vector{Int64}

    cell_counts::SVector{dim, Int64}
    cell_sizes::SVector{dim, Float64}
    box::SVector{dim, Float64}

    update_interval::Int64
    update_counter::Int64
end

function CellList(particles::Vector{Particle{dim}}, approx_cell_size::Float64, box::Union{AbstractVector{<:Real}, Tuple{Vararg{Real}}}; 
                  update_interval::Int64 = 1, approx_padding::Float64 = 0.0) where dim
    if length(box) != dim
        throw(ArgumentError("box dimension $(length(box)) does not match particle dimension $(dim)"))
    end
    
    box = SVector{dim, Float64}(box)
    cell_counts = floor.(Int64, box ./ (approx_cell_size + approx_padding))
    cell_sizes = box ./ cell_counts
    start_index = zeros(Int64, Tuple(cell_counts))
    next_index = zeros(Int64, length(particles))
    
    for (n, particle) in enumerate(particles)
        cell_indices = floor.(Int64, wrap.(particle.position, box) ./ cell_sizes) .+ 1

        next_index[n] = start_index[cell_indices...]
        start_index[cell_indices...] = n
    end

    return CellList{dim}(particles, start_index, next_index, cell_counts, cell_sizes, box, update_interval, 0), minimum(cell_sizes) - approx_cell_size
end

function update_neighbor_list!(cell_list::CellList)
    if (cell_list.update_counter += 1) == cell_list.update_interval
        fill!(cell_list.start_index, 0)

        particles = cell_list.particles
        box = cell_list.box
        cell_sizes = cell_list.cell_sizes
        next_index = cell_list.next_index
        start_index = cell_list.start_index
        for (n, particle) in enumerate(particles)
            cell_indices = floor.(Int64, wrap.(particle.position, box) ./ cell_sizes) .+ 1

            next_index[n] = start_index[cell_indices...]
            start_index[cell_indices...] = n
        end
        cell_list.update_counter = 0
    end
end