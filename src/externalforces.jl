abstract type AbstractExternalForce{dim} end

###########################################################################################################################################
# 
###########################################################################################################################################

struct ConstantForce{dim} <: AbstractExternalForce{dim}
    force::SVector{dim, Float64}

    particles::Vector{Particle{dim}}

    multithreaded::Bool
end

function compute_forces!(constant_force::ConstantForce)
    force = constant_force.force
    @use_threads constant_force.multithreaded for particle in constant_force.particles
        particle.force .+= force
    end
end

###########################################################################################################################################
# 
###########################################################################################################################################

struct HarmonicTrap{dim} <: AbstractExternalForce{dim}
    k::Float64
    r0::SVector{dim, Int64}

    particles::Vector{Particle{dim}}
    
    multithreaded::Bool
end

function compute_forces!(harmonic_trap::HarmonicTrap)

end