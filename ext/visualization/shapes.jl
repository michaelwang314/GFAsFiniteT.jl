abstract type AbstractShape end

struct DiskShape <: AbstractShape
    radius::Float64
end

struct SphereShape <: AbstractShape
    radius::Float64
end

struct PolygonShape <: AbstractShape
    vertices::Vector{SVector{2, Float64}}
end

function PolygonShape(vertices::AbstractVector)
    vertices = SVector{2, Float64}.(vertices)
    return PolygonShape(vertices)
end

function PolygonShape(vertices::AbstractVector, axes)
    e1 = SVector{2, Float64}(axes[1][1], axes[1][2])
    e2 = SVector{2, Float64}(axes[2][1], axes[2][2])
    vertices = [SVector(dot(vertex, e1), dot(vertex, e2)) for vertex in vertices]
    return PolygonShape(vertices)
end

struct PolyhedronShape <: AbstractShape
    vertices::Vector{SVector{3, Float64}}
    faces::Vector{Vector{Int64}}
end

function PolyhedronShape(vertices::AbstractVector, faces::AbstractVector)
    vertices = SVector{3, Float64}.(vertices)
    faces = Vector{Int64}.(faces)

    return PolyhedronShape(vertices, faces)
end

function PolyhedronShape(vertices::AbstractVector, faces::AbstractVector, axes)
    e1 = SVector{3, Float64}(axes[1])
    e2 = SVector{3, Float64}(axes[2])
    e3 = SVector{3, Float64}(axes[3])

    vertices = [SVector(dot(vertex, e1), dot(vertex, e2), dot(vertex, e3)) for vertex in vertices]

    return PolyhedronShape(vertices, faces)
end

function shape_entries(types::AbstractVector{Symbol}, shape::AbstractShape; kwargs...)
    properties = (; shape, kwargs...)
    return Dict(type => properties for type in types)
end

function shape_entries(type::Symbol, shape::AbstractShape; kwargs...)
    return shape_entries([type], shape; kwargs...)
end

function bond_entries(pairs::Vector{Tuple{Symbol, Symbol}}; kwargs...)
    properties = (; kwargs...)
    return Dict(pair => properties for pair in pairs)
end

function bond_entries(pair::Tuple{Symbol, Symbol}; kwargs...)
    return bond_entries([pair]; kwargs...)
end