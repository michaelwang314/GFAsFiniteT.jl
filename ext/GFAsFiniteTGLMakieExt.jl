module GFAsFiniteTGLMakieExt
    using GFAsFiniteT
    using StaticArrays
    using LinearAlgebra
    using GLMakie
    using GeometryBasics

    export render!

    include("visualization/shapes.jl")
    include("visualization/render.jl")
end