abstract type AbstractBody{dim} end

###########################################################################################################################################
# Particle
###########################################################################################################################################
mutable struct Particle{dim} <: AbstractBody{dim}
    position::MVector{dim, Float64}
    force::MVector{dim, Float64}

    γ::Float64
    type::Symbol
    body_id::Union{Symbol, Nothing}
end

function Particle(position::AbstractVector{Float64}, type::Symbol; γ::Float64 = 1.0)
    dim = length(position)

    return Particle{dim}(position, zeros(dim), γ, type, nothing)
end

@inline function translate_body!(body::Particle{dim}, Δr::SVector{dim, Float64}) where dim
    body.position .+= Δr
end

function translate_body!(body::Particle{dim}, Δr::AbstractVector{<:Real}) where dim
    translate_body!(body, SVector{dim, Float64}(Δr))
end

###########################################################################################################################################
# Rigid body
###########################################################################################################################################
mutable struct RigidBody{dim} <: AbstractBody{dim}
    particles::Vector{Particle{dim}}
    centroid::MVector{dim, Float64}

    γ_trans::Float64
    γ_rot::SVector{3, Float64}
    μ_rot::SVector{3, Float64}
    axes::SVector{3, MVector{3, Float64}}

    type::Symbol
    body_id::Symbol
end

function RigidBody(particles::Vector{Particle{dim}}, type::Symbol; body_id::Symbol = gensym(:body)) where dim
    centroid = zeros(dim)
    γ_trans = 0.0
    for particle in particles
        γ_trans += particle.γ
        centroid .+= particle.position * particle.γ
        particle.body_id = body_id
    end
    centroid ./= γ_trans

    moment_of_friction = zeros(dim, dim)
    for particle in particles
        position = particle.position - centroid
        moment_of_friction .+= particle.γ * (dot(position, position) * I - position * transpose(position))
    end
    γ_rot, eigenvectors = eigen(Symmetric(moment_of_friction))

    if dim == 2
        γ_rot = SVector(γ_rot[1], γ_rot[2], sum(γ_rot))
        axes = SVector(
            MVector(eigenvectors[1, 1], eigenvectors[2, 1], 0.0),
            MVector(eigenvectors[1, 2], eigenvectors[2, 2], 0.0),
            MVector(0.0, 0.0, 1.0)
        )
    elseif dim == 3
        γ_rot = SVector{3, Float64}(γ_rot)
        axes = SVector(
            MVector{3, Float64}(eigenvectors[:, 1]),
            MVector{3, Float64}(eigenvectors[:, 2]),
            MVector{3, Float64}(eigenvectors[:, 3])
        )
    else
        throw(ArgumentError("Only 2D and 3D are supported for now"))
    end
    tolerance = 1e-12 * maximum(γ_rot)
    μ_rot = map(γ -> γ > tolerance ? 1 / γ : 0.0, γ_rot)

    return RigidBody{dim}(particles, centroid, γ_trans, γ_rot, μ_rot, axes, type, body_id)
end

function duplicate(body::RigidBody; body_id::Symbol = gensym(:body))
    new_body = deepcopy(body)
    set_body_id!(new_body; body_id = body_id)

    return new_body
end

function set_body_id!(body::RigidBody; body_id::Symbol = gensym(:body))
    body.body_id = body_id
    for particle in body.particles
        particle.body_id = body_id
    end
end

@inline function translate_body!(body::RigidBody{dim}, Δr::SVector{dim, Float64}) where dim
    body.centroid .+= Δr
    for particle in body.particles
        translate_body!(particle, Δr)
    end
end

function translate_body!(body::RigidBody{dim}, Δr::AbstractVector{<:Real}) where dim
    translate_body!(body, SVector{dim, Float64}(Δr))
end

@inline function rotate_body!(body::RigidBody{2}, θ::Float64)
    s, c = sincos(θ)

    R = @SMatrix [
        c -s
        s  c
    ]

    centroid = SVector{2, Float64}(body.centroid)
    for particle in body.particles
        r = SVector{2, Float64}(particle.position) - centroid
        particle.position .= centroid + R * r
    end

    for i in 1 : 2
        axis = body.axes[i]
        ax, ay, _ = axis
        axis[1] = c * ax - s * ay
        axis[2] = s * ax + c * ay
    end
end

@inline function rotate_body!(body::RigidBody{3}, rotation_axis::SVector{3, Float64}, θ::Float64)
    s, c = sincos(θ)
    u = rotation_axis
    ux, uy, uz = u

    K = @SMatrix [
         0.0  -uz    uy
         uz    0.0  -ux
        -uy    ux    0.0
    ]
    # Rodrigues' rotation formula
    R = c * I + (1 - c) * (u * transpose(u)) + s * K

    centroid = SVector{3, Float64}(body.centroid)
    for particle in body.particles
        r = SVector{3, Float64}(particle.position) - centroid
        particle.position .= centroid + R * r
    end

    for axis in body.axes
        axis .= R * SVector{3, Float64}(axis)
    end
end

function rotate_body!(body::RigidBody{3}, rotation_axis::AbstractVector{<:Real}, θ::Float64)
    rotate_body!(body, SVector{3, Float64}(rotation_axis), θ)
end

@inline function same_rigid_body(p1::Particle, p2::Particle)
    return p1.body_id !== nothing && p1.body_id === p2.body_id
end

# Get all particles from a single body
get_particles(body::Particle) = [body]
get_particles(body::RigidBody) = body.particles

# Get all particles from a collection of bodies
function get_particles(bodies::AbstractVector{<:AbstractBody{dim}}) where dim
    particles = Particle{dim}[]

    for body in bodies
        append!(particles, get_particles(body))
    end

    return particles
end

# Filter particles by one or more types
function get_particles(body_or_bodies, type::Symbol)
    return filter(p -> p.type == type, get_particles(body_or_bodies))
end

function get_particles(body_or_bodies, types::AbstractVector{Symbol})
    return filter(p -> p.type in types, get_particles(body_or_bodies))
end

# Get exactly one matching particle
function get_particle(body::AbstractBody, type::Symbol)
    particles = get_particles(body, type)

    if isempty(particles)
        throw(ArgumentError("No particle of type $type found"))
    elseif length(particles) > 1
        throw(ArgumentError("Multiple particles of type $type found"))
    end

    return only(particles)
end