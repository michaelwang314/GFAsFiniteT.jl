abstract type AbstractExternalForce{dim} end

struct ConstantForce{dim} <: AbstractExternalForce{dim}
    force::SVector{dim, Float64}

    particles::Vector{Particle{dim}}

    multithreaded::Bool
end

function ConstantForce(force::AbstractVector, particles::Vector{Particle{dim}}; multithreaded::Bool = false) where dim
    force = SVector{dim, Float64}(force)

    return ConstantForce{dim}(force, particles, multithreaded)
end

function compute_forces!(constant_force::ConstantForce)
    force = constant_force.force
    @use_threads constant_force.multithreaded for particle in constant_force.particles
        particle.force .+= force
    end
end

struct HarmonicTrap{dim} <: AbstractExternalForce{dim}
    k::Float64
    r0::SVector{dim, Float64}

    particles::Vector{Particle{dim}}
    
    multithreaded::Bool
end

function HarmonicTrap(k::Float64, r0::AbstractVector, particles::Vector{Particle{dim}}; multithreaded::Bool = false) where dim
    r0 = SVector{dim, Float64}(r0)

    return HarmonicBond{dim}(k, r0, particles, multithreaded)
end

function compute_forces!(harmonic_trap::HarmonicTrap{dim}) where dim
    k = harmonic_trap.k
    r0 = harmonic_trap.r0
    @use_threads harmonic_trap.multithreaded for particle in harmonic_trap.particles
        particle.force .-= k .* (SVector{dim, Float64}(particle.position) .- r0)
    end
end