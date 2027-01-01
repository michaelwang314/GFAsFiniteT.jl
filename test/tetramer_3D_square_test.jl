using GFAsFiniteT
using ArgParse
using LinearAlgebra

using GLMakie
const Graphics = renderer()

function parse_cmd()
    s = ArgParseSettings()
    @add_arg_table s begin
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
        "--histogram_interval"
            arg_type = Int64
            default = 10
    end
    return parse_args(s)
end

function compute_angle_histogram!(subunits::Matrix{RigidBody{3}}, bin_size::Float64, output::Vector{Float64})
    e00 = (
        subunits[1, 1].particles[2].position + subunits[1, 1].particles[6].position -
        subunits[1, 1].particles[1].position - subunits[1, 1].particles[5].position
    ) / 2
    e10 = (
        subunits[2, 1].particles[2].position + subunits[2, 1].particles[6].position -
        subunits[2, 1].particles[3].position - subunits[2, 1].particles[7].position
    ) / 2
    e01 = (
        subunits[1, 2].particles[1].position + subunits[1, 2].particles[5].position -
        subunits[1, 2].particles[4].position - subunits[1, 2].particles[8].position
    ) / 2

    norm00 = norm(e00)
    cos10 = dot(e10, e00) / (norm(e10) * norm00)
    cos01 = -dot(e01, e00) / (norm(e01) * norm00)

    if cos10 > cos01
        if e10[1] * e00[2] - e10[2] * e00[1] >= 0
            θ = acos(clamp(cos10, -1.0, 1.0))
            θ = min(θ, pi - θ)
            output[trunc(Int64, θ / bin_size) + 1] += 1
        end
    else
        if e00[2] * e01[1] - e00[1] * e01[2] >= 0
            θ = acos(clamp(cos01, -1.0, 1.0))
            θ = min(θ, pi - θ)
            output[trunc(Int64, θ / bin_size) + 1] += 1
        end
    end
end

function run!()
    # Initialize parameters
    parsed_args = parse_cmd()
    lj_method = parsed_args["lj_method"]

    ktwist = parsed_args["ktwist"]
    kbend = parsed_args["kbend"]
    k = parsed_args["k"]
    w = sqrt(2 * ktwist / k)
    t = sqrt(2 * kbend / k)
    r0 = parsed_args["r0"]
    a = 1.0

    L = 5.0
    box = [L, L, L]

    kT = 1.0

    dt = parsed_args["dt"]
    num_steps = parsed_args["num_steps"]
    
    histogram_interval = parsed_args["histogram_interval"]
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
    offset_xy = (L - spacing) / 2
    offset_z = L / 2
    subunits = [
        begin
            new_subunit = duplicate(model_subunit)
            translate_body!(new_subunit, [offset_xy + (i - 1) * spacing, offset_xy + (j - 1) * spacing, offset_z])
            new_subunit
        end
        for i = 1 : 2, j = 1 : 2
    ]

    rigid_bodies = subunits[:]
    all_particles = get_particles(rigid_bodies)
    all_bodies = [rigid_bodies; all_particles]
    excluders = get_particles(rigid_bodies, :c)

    # Initialize interactions
    hb_bonds = []
    for j = 1 : 2
        push!(hb_bonds, (get_particle(subunits[1, j], :et), get_particle(subunits[2, j], :wt)))
        push!(hb_bonds, (get_particle(subunits[1, j], :eb), get_particle(subunits[2, j], :wb)))
        push!(hb_bonds, (get_particle(subunits[1, j], :eu), get_particle(subunits[2, j], :wu)))
        push!(hb_bonds, (get_particle(subunits[1, j], :ed), get_particle(subunits[2, j], :wd)))
    end
    for i = 1 : 2
        push!(hb_bonds, (get_particle(subunits[i, 1], :nt), get_particle(subunits[i, 2], :st)))
        push!(hb_bonds, (get_particle(subunits[i, 1], :nb), get_particle(subunits[i, 2], :sb)))
        push!(hb_bonds, (get_particle(subunits[i, 1], :nl), get_particle(subunits[i, 2], :sl)))
        push!(hb_bonds, (get_particle(subunits[i, 1], :nr), get_particle(subunits[i, 2], :sr)))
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
        hb_bond_list,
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
            cell_list,
        )
    elseif lj_method == "fixed"
        lj_bonds = []
        push!(lj_bonds, (get_particle(subunits[1, 1], :c), get_particle(subunits[2, 1], :c)))
        push!(lj_bonds, (get_particle(subunits[1, 2], :c), get_particle(subunits[2, 2], :c)))
        push!(lj_bonds, (get_particle(subunits[1, 1], :c), get_particle(subunits[1, 2], :c)))
        push!(lj_bonds, (get_particle(subunits[2, 1], :c), get_particle(subunits[2, 2], :c)))

        σ = a / sqrt(2) * 2^(-1 / 6)
        lj_bond_list = FixedBondList(lj_bonds, box)
        lj_params = LennardJonesParameters(1.0, σ, 2^(1 / 6) * σ)
        lj = LennardJones(
            [
                (:c, :c, lj_params),
            ],
            lj_bond_list,
        )
    end

    # Initialize integrator
    brownian = Brownian(rigid_bodies, kT, dt, box)

    # Initialize callback
    num_bins = 100
    angle_calculation = Callback(compute_angle_histogram!, (subunits, pi / (2 * num_bins)), zeros(Float64, num_bins + 1), histogram_interval)

    # Add components to system
    if lj_method == "celllist"
        add_components!(system, [rigid_bodies, [hb, lj], cell_list, brownian, angle_calculation])
    elseif lj_method == "fixed"
        add_components!(system, [rigid_bodies, [hb, lj], brownian, angle_calculation])
    end

    # Set save interval
    trajectories = Trajectories(all_bodies, 1000, box; tracked_bonds = get_unique_bond_pairs(hb_bond_list), start = num_steps - 1000 * 100)

    # Run simulation
    run_simulation!(system, num_steps; trajectories = trajectories)

    # Plot angle distribution
    println("Computing and display angle distribution...")
    angle_histogram = angle_calculation.output
    angle_histogram /= (sum(angle_histogram) * pi / (2 * num_bins))
    
    fig = Figure()
    ax = Axis(fig[1, 1], xlabel = "angle", ylabel = "probability")

    scatter!(ax, pi / (2 * (num_bins + 1)) * [i - 1 for i = 1 : length(angle_histogram)], angle_histogram, markersize = 10, color = :blue)

    screen = GLMakie.Screen(visible = false)
    display(screen, fig)

    GLMakie.colorbuffer(screen)
    GLMakie.set_screen_visibility!(screen, true)

    wait(screen)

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
    Graphics.render!(trajectories, shape_info)

    # Render everything
    shape_info = merge(
        Graphics.shape_entries(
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
        ),
        Graphics.shape_entries(
            [:et, :nt, :wt, :st],
            Graphics.SphereShape(0.05);
            color = :red,
        ),
        Graphics.shape_entries(
            [:eb, :nb, :wb, :sb],
            Graphics.SphereShape(0.05);
            color = :blue,
        ),
        Graphics.shape_entries(
            [:eu, :ed, :nl, :nr, :wu, :wd, :sl, :sr],
            Graphics.SphereShape(0.05);
            color = :green,
        )
    )
    bond_info = merge(
        Graphics.bond_entries(
            [(:et, :wt), (:nt, :st)];
            color = :red,
            linewidth = 2,
        ),
        Graphics.bond_entries(
            [(:eb, :wb), (:nb, :sb)];
            color = :blue,
            linewidth = 2,
        ),
        Graphics.bond_entries(
            [(:eu, :wu), (:ed, :ed), (:nl, :sl), (:nr, :sr)];
            color = :green,
            linewidth = 2,
        ),
    )
    Graphics.render!(trajectories, shape_info; bond_info = bond_info)

    # Save, load, run again, and render
    println("Saving, loading, running, and rendering...")
    save_data(output * "tetramer_system_3D_test.jld2"; overwrite = true, system = system, trajectories = trajectories)
    data = load_data(output * "tetramer_system_3D_test.jld2")
    system = data["system"]
    trajectories = data["trajectories"]
    run_simulation!(system, 100000; trajectories = trajectories)
    println("Run start step: $(system.clock.run_start_step)")
    println("Current step: $(system.clock.step)")
    println("Total steps: $(system.clock.total_steps)")
    println("Simulation time: $(system.clock.simulation_time)")

    save_data(output * "tetramer_trajectory_3D_test.jld2"; overwrite = true, trajectories = trajectories, shape_info = shape_info, bond_info = bond_info)

    data = load_data(output * "tetramer_trajectory_3D_test.jld2")
    trajectories = data["trajectories"]
    shape_info = data["shape_info"]
    bond_info = data["bond_info"]
    Graphics.render!(trajectories, shape_info; bond_info = bond_info)
end
run!()