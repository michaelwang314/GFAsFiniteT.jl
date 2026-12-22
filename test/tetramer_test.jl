using GFAsFiniteT
using ArgParse

function parse_cmd()
    s = ArgParseSettings()
    @add_arg_table s begin
        "--shape"
            arg_type = String
            default = "square"
            range_tester = shape -> shape in ("square", "triangle")
        "--ktwist"
            arg_type = Float64
            default = 0.0
        "--k"
            arg_type = Float64
            default = 1000.0
        "--r0"
            arg_type = Float64
            default = 0.0
        "--dt"
            arg_type = Float64
            default = 0.00005
        "--num_steps"
            arg_type = Int64
            default = 200_000_000
        "--output"
            arg_type = String
            default = "TEST_OUTPUTS/"
        "--histogram_interval"
            arg_type = Int64
            default = 10
    end
    return parse_args(s)
end

function run!()
    # Initialize parameters
    parsed_args = parse_cmd()
    shape = parsed_args["shape"]

    ktwist = parsed_args["ktwist"]
    k = parsed_args["k"]
    w = sqrt(2 * ktwist / k)
    r0 = parsed_args["r0"]
    a = 1.0

    L = 5.0
    box = [L, L]

    kT = 1.0

    dt = parsed_args["dt"]
    num_steps = parsed_args["num_steps"]
    
    histogram_interval = parsed_args["histogram_interval"]
    output = parsed_args["histogram_interval"]

    # Initialize system
    system = System(box)

    # Initialize subunits
    temp_subunit = RigidBody([
        Particle([a / 2, w / 2], :eu), Particle([a / 2, -w / 2], :ed), 
        Particle([-w / 2, a / 2], :nl), Particle([w / 2, a / 2], :nr),
        Particle([-a / 2, w / 2], :wu), Particle([-a / 2, -w / 2], :wd),
        Particle([-w / 2, -a / 2], :sl), Particle([w / 2, -a / 2], :sr),
        Particle([0.0, 0.0], :c),
    ])

    spacing = a + r0
    offset = (L - spacing) / 2
    subunits = [
        begin
            new_subunit = duplicate(temp_subunit)
            translate!(new_subunit, [offset + (i - 1) * spacing, offset + (j - 1) * spacing])
            new_subunit
        end
        for i = 1 : 2, j = 1 : 2
    ]

    bodies = subunits[:]
    excluders = get_particles(bodies, :c)

    # Initialize interactions
    bonds = []
    push!(bonds, (get_particle(subunits[1, 1], :eu), get_particle(subunits[2, 1], :wu)))
    push!(bonds, (get_particle(subunits[1, 1], :ed), get_particle(subunits[2, 1], :wd)))

    push!(bonds, (get_particle(subunits[1, 2], :eu), get_particle(subunits[2, 2], :wu)))
    push!(bonds, (get_particle(subunits[1, 2], :ed), get_particle(subunits[2, 2], :wd)))

    push!(bonds, (get_particle(subunits[1, 1], :nl), get_particle(subunits[1, 2], :sl)))
    push!(bonds, (get_particle(subunits[1, 1], :nr), get_particle(subunits[1, 2], :sr)))

    push!(bonds, (get_particle(subunits[2, 1], :nl), get_particle(subunits[2, 2], :sl)))
    push!(bonds, (get_particle(subunits[2, 1], :nr), get_particle(subunits[2, 2], :sr)))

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

    σ = a / sqrt(2) * 2^(-1 / 6)
    cell_list, _ = CellList(excluders, σ, box)
    lj_params = LennardJonesParameters(1.0, σ, 2^(1 / 6) * σ)
    lj = LennardJones(
        [
            (:c, :c, lj_params),
        ],
        cell_list,
    )

    # Initialize integrator
    brownian = Brownian(bodies, kT, dt, box)

    # Add components to system
    add_components!(system, [bodies, [hb, lj], cell_list, brownian])

    # Set save interval
    trajectories = Trajectories(100; start = num_steps - 100 * 100)

    # Run simulation
    run_simulation!(system, num_steps; trajectories = trajectories)
end
run!()