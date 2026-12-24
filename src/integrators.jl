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
        throw(DimensionMismatch("box dimension $(length(box)) does not match body dimension $dim"))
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
    Δr = dt_γ .* SVector{dim, Float64}(particle.force)

    if kT > 0.0
        noise_amplitude = sqrt(2 * kT * dt_γ)
        Δr += noise_amplitude .* randn(SVector{dim, Float64})
    end

    translate_body!(particle, Δr)
    wrap!(particle.position, box)

    fill!(particle.force, 0.0)
end

function update_body!(rigid_body::RigidBody{2}, kT::Float64, dt::Float64, box::SVector{2, Float64})
    f_total = zero(SVector{2, Float64})
    τ_total = 0.0
    centroid = SVector{2, Float64}(rigid_body.centroid)

    for particle in rigid_body.particles
        f = SVector{2, Float64}(particle.force)
        r = SVector{2, Float64}(particle.position) - centroid

        f_total += f
        τ_total += r[1] * f[2] - r[2] * f[1]

        fill!(particle.force, 0.0)
    end

    dt_trans = dt / rigid_body.γ_trans
    Δr = dt_trans * f_total

    dt_rot = dt * rigid_body.μ_rot[3]
    Δθ = dt_rot * τ_total

    if kT > 0.0
        Δr += sqrt(2 * kT * dt_trans) * SVector(randn(), randn())
        Δθ += sqrt(2 * kT * dt_rot) * randn()
    end

    translate_body!(rigid_body, Δr)
    rotate_body!(rigid_body, Δθ)

    centroid = SVector{2, Float64}(rigid_body.centroid)
    Δwrap = wrap.(centroid, box) - centroid
    if !iszero(Δwrap)
        translate_body!(rigid_body, Δwrap)
    end
end


function update_body!(rigid_body::RigidBody{3}, kT::Float64, dt::Float64, box::SVector{3, Float64})
    f_total = zero(SVector{3, Float64})
    τ_total = zero(SVector{3, Float64})
    centroid = SVector{3, Float64}(rigid_body.centroid)

    for particle in rigid_body.particles
        f = SVector{3, Float64}(particle.force)
        r = SVector{3, Float64}(particle.position) - centroid

        f_total += f
        τ_total += cross(r, f)

        fill!(particle.force, 0.0)
    end

    dt_trans = dt / rigid_body.γ_trans
    Δr = dt_trans * f_total

    if kT > 0.0
        Δr += sqrt(2 * kT * dt_trans) * SVector(randn(), randn(), randn())
    end

    Δθ = zero(SVector{3, Float64})
    for i in 1:3
        axis = SVector{3, Float64}(rigid_body.axes[i])
        dt_rot = dt * rigid_body.μ_rot[i]

        Δθ_i = dt_rot * dot(τ_total, axis)
        if kT > 0.0
            Δθ_i += sqrt(2 * kT * dt_rot) * randn()
        end

        Δθ += Δθ_i * axis
    end
    θ = norm(Δθ)

    translate_body!(rigid_body, Δr)
    if θ > 0.0
        rotate_body!(rigid_body, Δθ / θ, θ)
    end

    centroid = SVector{3, Float64}(rigid_body.centroid)
    Δwrap = wrap.(centroid, box) - centroid
    if !iszero(Δwrap)
        translate_body!(rigid_body, Δwrap)
    end
end
