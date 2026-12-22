abstract type AbstractActiveForce{dim} end

struct ActiveBrownianParticleForce{dim} <: AbstractActiveForce{dim}
    particles::Vector{Particle{dim}}
    forces::Vector{MVector{dim, Float64}}

    D_rots::Vector{Float64}
end