abstract type AbstractIntegrator{dim} end

###########################################################################################################################################
# 
###########################################################################################################################################

struct Brownian{dim, BodyType <: AbstractBody{dim}} <: AbstractIntegrator{dim}
    bodies::Vector{BodyType}
   
    kT::Float64
    dt::Float64

    box::SVector{dim, Float64}

    multithreaded::Bool
end

function Brownian(bodies::Vector{BodyType}, kT::Float64, dt::Float64, box::Union{AbstractVector{<:Real}, Tuple{Vararg{Real}}}; multithreaded::Bool = false) where {dim, BodyType <: AbstractBody{dim}}
    if length(box) != dim
        throw(ArgumentError("box dimension $(length(box)) does not match body dimension $(dim)"))
    end
    box = SVector{dim, Float64}(box)

    return Brownian{dim, BodyType}(bodies, kT, dt, box, multithreaded)
end

function update_bodies!(brownian::Brownian)
    @use_threads brownian.multithreaded for body in brownian.bodies
        update_body!(body, brownian.kT, brownian.dt, brownian.box)
    end
end

function update_body!(particle::Particle{dim}, kT::Float64, dt::Float64, box::SVector{dim, Float64}) where dim
    dt_γ = dt / particle.γ
    noise_amplitude = sqrt(2 * kT * dt_γ)

    Δr = dt_γ .* SVector{dim, Float64}(particle.force) .+ noise_amplitude .* randn(SVector{dim, Float64})
    translate!(particle, Δr)
    wrap!(particle.position, box)

    fill!(particle.force, 0.0)
end

function update_body!(rigid_body::RigidBody{2}, kT::Float64, dt::Float64, box::SVector{2, Float64})
    f_total = zero(SVector{2, Float64})
    τ_total = 0.0
    centroid = SVector{2, Float64}(rigid_body.centroid)

    # Compute total force and torque
    for particle in rigid_body.particles
        noise_amplitude = sqrt(2 * kT * particle.γ / dt)
        f = SVector{2, Float64}(particle.force) + noise_amplitude * SVector(randn(), randn())
        r = SVector{2, Float64}(particle.position) - centroid

        f_total += f
        τ_total += r[1] * f[2] - r[2] * f[1]

        fill!(particle.force, 0.0)
    end

    # Compute angular velocity
    ω = rigid_body.μ_rot[3] * τ_total

    # Translate and rotate
    translate!(rigid_body, (dt / rigid_body.γ_trans) * f_total)
    rotate!(rigid_body, dt * ω)

    # Apply periodic boundary conditions
    centroid = SVector{2, Float64}(rigid_body.centroid)
    Δr = wrap.(centroid, box) - centroid
    if !iszero(Δr)
        translate!(rigid_body, Δr)
    end
end

function update_body!(rigid_body::RigidBody{3}, kT::Float64, dt::Float64, box::SVector{3, Float64})
    f_total = zero(SVector{3, Float64})
    τ_total = zero(SVector{3, Float64})
    centroid = SVector{3, Float64}(rigid_body.centroid)

    # Compute total force and torque
    for particle in rigid_body.particles
        noise_amplitude = sqrt(2 * kT * particle.γ / dt)
        f = SVector{3, Float64}(particle.force) + noise_amplitude * SVector(randn(), randn(), randn())
        r = SVector{3, Float64}(particle.position) - centroid

        f_total += f
        τ_total += cross(r, f)

        fill!(particle.force, 0.0)
    end

    # Compute angular velocity
    ω = zero(SVector{3, Float64})
    for i in 1 : 3
        axis = SVector{3, Float64}(rigid_body.axes[i])
        ω += rigid_body.μ_rot[i] * dot(τ_total, axis) * axis
    end
    ω_mag = norm(ω)

    # Translate and rotate
    translate!(rigid_body, (dt / rigid_body.γ_trans) * f_total)
    if ω_mag > 0.0
        rotate!(rigid_body, ω / ω_mag, dt * ω_mag)
    end

    # Apply periodic boundary conditions
    centroid = SVector{3, Float64}(rigid_body.centroid)
    Δr = wrap.(centroid, box) - centroid
    if !iszero(Δr)
        translate!(rigid_body, Δr)
    end
end