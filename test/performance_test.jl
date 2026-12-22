using GFAsFiniteT
using Profile
using BenchmarkTools

using GFAsFiniteT

function initialize_system(;
    ktwist = 0.0,
    k = 1000.0,
    r0 = 0.0,
    dt = 0.00005,
    L = 5.0,
    kT = 1.0,
)
    # Initialize parameters
    a = 1.0
    w = sqrt(2 * ktwist / k)
    box = [L, L]

    system = System(box)

    # Initialize subunits
    temp_subunit = RigidBody([
        Particle([a / 2, w / 2], :eu),
        Particle([a / 2, -w / 2], :ed),
        Particle([-w / 2, a / 2], :nl),
        Particle([w / 2, a / 2], :nr),
        Particle([-a / 2, w / 2], :wu),
        Particle([-a / 2, -w / 2], :wd),
        Particle([-w / 2, -a / 2], :sl),
        Particle([w / 2, -a / 2], :sr),
        Particle([0.0, 0.0], :c),
    ])

    spacing = a + r0
    offset = (L - spacing) / 2

    subunits = [
        begin
            new_subunit = duplicate(temp_subunit)
            translate!(
                new_subunit,
                [offset + (i - 1) * spacing, offset + (j - 1) * spacing],
            )
            new_subunit
        end
        for i in 1:2, j in 1:2
    ]

    bodies = subunits[:]
    excluders = get_particles(bodies, :c)

    # Initialize harmonic bonds (both directions)
    bonds = []

    for j in 1:2
        for (type1, type2) in [(:eu, :wu), (:ed, :wd)]
            p1 = get_particle(subunits[1, j], type1)
            p2 = get_particle(subunits[2, j], type2)

            push!(bonds, (p1, p2), (p2, p1))
        end
    end

    for i in 1:2
        for (type1, type2) in [(:nl, :sl), (:nr, :sr)]
            p1 = get_particle(subunits[i, 1], type1)
            p2 = get_particle(subunits[i, 2], type2)

            push!(bonds, (p1, p2), (p2, p1))
        end
    end

    bond_list = FixedBondList(bonds, box)
    hb_params = HarmonicBondParameters(k, r0)

    hb = HarmonicBond(
        [
            (:eu, :wu, hb_params),
            (:ed, :wd, hb_params),
            (:nl, :sl, hb_params),
            (:nr, :sr, hb_params),
        ],
        bond_list,
    )

    # Initialize Lennard-Jones interaction
    σ = a / sqrt(2) * 2^(-1 / 6)
    cell_list, _ = CellList(excluders, σ, box)

    lj_params = LennardJonesParameters(1.0, σ, 2^(1 / 6) * σ)

    lj = LennardJones(
        [
            (:c, :c, lj_params),
        ],
        cell_list,
    )

    # Initialize Brownian integrator
    brownian = Brownian(bodies, kT, dt, box)

    # Add components
    add_components!(system, bodies, hb, lj, cell_list, brownian)

    return system
end

system = initialize_system()

# Compile the relevant methods
run_simulation!(system, 1_000)

# Overall runtime
@time run_simulation!(system, 100_000)

# Memory allocations
bytes = @allocated run_simulation!(system, 100_000)
println("Bytes per step: ", bytes / 100_000)

# CPU profiling
Profile.clear()
@profile run_simulation!(system, 10_000_000)
Profile.print(format = :flat, sortedby = :count)