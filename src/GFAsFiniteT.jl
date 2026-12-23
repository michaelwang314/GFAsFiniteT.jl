module GFAsFiniteT
    using StaticArrays
    using Serialization
    using LinearAlgebra
    using JLD2

    export AbstractBody, 
           Particle, RigidBody, 
           translate!, rotate!, duplicate, get_particles, get_particle, same_rigid_body

    export AbstractNeighborList, 
           CellList, FixedBondList, 
           update_neighbor_list!

    export AbstractInteraction, 
           LennardJonesParameters, LennardJones, 
           MorseParameters, Morse, 
           HarmonicBondParameters, HarmonicBond, 
           compute_forces!

    export AbstractExternalForce, 
           ConstantForce

    export AbstractActiveForce

    export AbstractIntegrator, 
           Brownian, 
           update_bodies!, update_body!

    export System, Trajectories, 
           add_components!, run_simulation!

    export wrap, wrap!, wrap_displacement, hr_min_sec
    export use_threads

    include("utils.jl")
    include("bodies.jl")
    include("neighborlists.jl")
    include("interactions.jl")
    include("externalforces.jl")
    include("activeforces.jl")
    include("integrators.jl")
    include("system.jl")

    export renderer
    function renderer()
        ext = Base.get_extension(@__MODULE__, :GFAsFiniteTGLMakieExt)
        if isnothing(ext)
            error("GFAsFiniteTGLMakieExt is not loaded. Run `import GLMakie` first.")
        end
        return ext
    end
end
