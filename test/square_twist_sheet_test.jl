using GFAsFiniteT
using ArgParse

using GLMakie
const Graphics = renderer()

function parse_cmd()
    s = ArgParseSettings()
    @add_arg_table s begin
        "--M"
            arg_type = Int64
            default = 5
        "--N"
            arg_type = Int64
            default = 5
        "--lj_method"
            arg_type = String
            default = "celllist"
            range_tester = method -> method in ("celllist", "fixed")
        "--ktwist"
            arg_type = Float64
            default = 0.0
        "--kbend"
            arg_type = Float64
            default = 200.0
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
            default = 10_000_000
        "--output"
            arg_type = String
            default = "test/TEST_OUTPUTS/"
    end
    return parse_args(s)
end

function run!()
    # Initialize parameters
    parsed_args = parse_cmd()
    lj_method = parsed_args["lj_method"]

    M, N = parsed_args["M"], parsed_args["N"]
    ktwist = parsed_args["ktwist"]
    kbend = parsed_args["kbend"]
    k = parsed_args["k"]
    w = sqrt(2 * ktwist / k)
    t = sqrt(2 * kbend / k)
    r0 = parsed_args["r0"]
    a = 1.0

    Lx, Ly, Lz = 2.0 * M * a, 2.0 * N * a, 10.0 * a
    box = [Lx, Ly, Lz]

    kT = 1.0

    dt = parsed_args["dt"]
    num_steps = parsed_args["num_steps"]
    
    output = parsed_args["output"]
    mkpath(output)

    # Initialize system
    system = System(box)

    # Initialize subunits
    model_subunit = RigidBody(
        [
            Particle([a / 2, 0.0, t / 2], :et), 
            Particle([0.0, a / 2, t / 2], :nt), 
            Particle([-a / 2, 0.0, t / 2], :wt), 
            Particle([0.0, -a / 2, t / 2], :st),
            Particle([a / 2, 0.0, -t / 2], :eb), 
            Particle([0.0, a / 2, -t / 2], :nb), 
            Particle([-a / 2, 0.0, -t / 2], :wb), 
            Particle([0.0, -a / 2, -t / 2], :sb),
            Particle([a / 2, w / 2, 0.0], :eu), 
            Particle([a / 2, -w / 2, 0.0], :ed),
            Particle([-w / 2, a / 2, 0.0], :nl),
            Particle([w / 2, a / 2, 0.0], :nr),
            Particle([-a / 2, w / 2, 0.0], :wu), 
            Particle([-a / 2, -w / 2, 0.0], :wd),
            Particle([-w / 2, -a / 2, 0.0], :sl),
            Particle([w / 2, -a / 2, 0.0], :sr),
            Particle([0.0, 0.0, 0.0], :c),
        ], 
        :cuboid,
    )

    spacing = a + r0
    offset_x = (Lx - (M - 1) * spacing) / 2
    offset_y = (Ly - (N - 1) * spacing) / 2
    offset_z = Lz / 2
    subunits = [
        begin
            new_subunit = duplicate(model_subunit)
            translate_body!(new_subunit, [offset_x + (i - 1) * spacing, offset_y + (j - 1) * spacing, offset_z])
            new_subunit
        end
        for i = 1 : M, j = 1 : N
    ]

    rigid_bodies = subunits[:]
    all_particles = get_particles(rigid_bodies)
    all_bodies = [rigid_bodies; all_particles]
    excluders = get_particles(rigid_bodies, :c)

    # Initialize interactions
    hb_bonds = []
    for i = 1 : M - 1, j = 1 : N
        push!(hb_bonds, (get_particle(subunits[i, j], :et), get_particle(subunits[i + 1, j], :wt)))
        push!(hb_bonds, (get_particle(subunits[i, j], :eb), get_particle(subunits[i + 1, j], :wb)))
        push!(hb_bonds, (get_particle(subunits[i, j], :eu), get_particle(subunits[i + 1, j], :wu)))
        push!(hb_bonds, (get_particle(subunits[i, j], :ed), get_particle(subunits[i + 1, j], :wd)))
    end
    for i = 1 : M, j = 1 : M - 1
        push!(hb_bonds, (get_particle(subunits[i, j], :nt), get_particle(subunits[i, j + 1], :st)))
        push!(hb_bonds, (get_particle(subunits[i, j], :nb), get_particle(subunits[i, j + 1], :sb)))
        push!(hb_bonds, (get_particle(subunits[i, j], :nl), get_particle(subunits[i, j + 1], :sl)))
        push!(hb_bonds, (get_particle(subunits[i, j], :nr), get_particle(subunits[i, j + 1], :sr)))
    end

    hb_bond_list = FixedBondList(hb_bonds, box)
    hb_params = HarmonicBondParameters(k, r0)
    hb = HarmonicBond(
        [
            (:et, :wt, hb_params), 
            (:eb, :wb, hb_params),
            (:eu, :wu, hb_params), 
            (:ed, :wd, hb_params),
            (:nt, :st, hb_params), 
            (:nb, :sb, hb_params),
            (:nl, :sl, hb_params), 
            (:nr, :sr, hb_params),
        ], 
        hb_bond_list;
        multithreaded = true
    )
    # Equivalently: hb = HarmonicBond(hb_params, hb_bond_list; multithreaded = true)

    if lj_method == "celllist"
        σ = a / sqrt(2) * 2^(-1 / 6)
        r_cut = 2^(1 / 6) * σ
        cell_list, _ = CellList(excluders, r_cut, box)
        lj_params = LennardJonesParameters(1.0, σ, 2^(1 / 6) * σ)
        lj = LennardJones(
            [
                (:c, :c, lj_params),
            ],
            cell_list;
            multithreaded = true
        )
    elseif lj_method == "fixed"
        lj_bonds = []
        for i = 1 : M - 1, j = 1 : N
            push!(lj_bonds, (get_particle(subunits[i, j], :c), get_particle(subunits[i + 1, j], :c)))
        end
        for i = 1 : M, j = 1 : N - 1
            push!(lj_bonds, (get_particle(subunits[i, j], :c), get_particle(subunits[i, j + 1], :c)))
        end

        σ = a / sqrt(2) * 2^(-1 / 6)
        lj_bond_list = FixedBondList(lj_bonds, box)
        lj_params = LennardJonesParameters(1.0, σ, 2^(1 / 6) * σ)
        lj = LennardJones(
            [
                (:c, :c, lj_params),
            ],
            lj_bond_list;
            multithreaded = true
        )
    end

    # Initialize integrator
    brownian = Brownian(rigid_bodies, kT, dt, box; multithreaded = true)

    # Add components to system
    if lj_method == "celllist"
        add_components!(system, [rigid_bodies, [hb, lj], cell_list, brownian])
    elseif lj_method == "fixed"
        add_components!(system, [rigid_bodies, [hb, lj], brownian])
    end

    # Set save interval
    trajectories = Trajectories(all_bodies, 10000, box; 
        tracked_bonds = get_unique_bond_pairs(hb_bond_list), start = num_steps - 10000 * 300
    )

    # Run simulation
    run_simulation!(system, num_steps; trajectories = trajectories)

    # Render cuboids only
    shape_info = Graphics.shape_entries(
        :cuboid,
        Graphics.PolyhedronShape(
            [
                [a / 2, 0.0, t / 2], [0.0, a / 2, t / 2], [-a / 2, 0.0, t / 2], [0.0, -a / 2, t / 2],
                [a / 2, 0.0, -t / 2], [0.0, a / 2, -t / 2], [-a / 2, 0.0, -t / 2], [0.0, -a / 2, -t / 2],
            ],
            [
                [1, 2, 3, 4],
                [8, 7, 6, 5],
                [1, 5, 6, 2],
                [2, 6, 7, 3],
                [3, 7, 8, 4],
                [4, 8, 5, 1],
            ],
            model_subunit.axes,
        );
        color = "#6F9FC6",
        edgecolor = :black,
        edgewidth = 1.5,
    )
    Graphics.render!(trajectories, shape_info; show_box = false)

    #save_data(output * "square_twist_sheet_system_test.jld2"; overwrite = true, system = system, trajectories = trajectories)
    #save_data(output * "square_twist_sheet_trajectory_test.jld2"; overwrite = true, trajectories = trajectories, shape_info = shape_info)
end
run!()