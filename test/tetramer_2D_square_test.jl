using GFAsFiniteT
using LinearAlgebra
using ArgParse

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

function compute_angle_histogram!(subunits::Matrix{RigidBody{2}}, bin_size::Float64, output::Vector{Float64})
    e00 = (
        subunits[1, 1].particles[3].position + subunits[1, 1].particles[4].position -
        subunits[1, 1].particles[1].position - subunits[1, 1].particles[2].position
    ) / 2
    e10 = (
        subunits[2, 1].particles[3].position + subunits[2, 1].particles[4].position -
        subunits[2, 1].particles[5].position - subunits[2, 1].particles[6].position
    ) / 2
    e01 = (
        subunits[1, 2].particles[1].position + subunits[1, 2].particles[2].position -
        subunits[1, 2].particles[7].position - subunits[1, 2].particles[8].position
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
    output = parsed_args["output"]
    mkpath(output)

    # Initialize system
    system = System(box)

    # Initialize subunits
    model_subunit = RigidBody(
        [
            Particle([a / 2, w / 2], :eu), Particle([a / 2, -w / 2], :ed), 
            Particle([-w / 2, a / 2], :nl), Particle([w / 2, a / 2], :nr),
            Particle([-a / 2, w / 2], :wu), Particle([-a / 2, -w / 2], :wd),
            Particle([-w / 2, -a / 2], :sl), Particle([w / 2, -a / 2], :sr),
            Particle([0.0, 0.0], :c),
        ], 
        :square,
    )

    spacing = a + r0
    offset = (L - spacing) / 2
    subunits = [
        begin
            new_subunit = duplicate(model_subunit)
            translate_body!(new_subunit, [offset + (i - 1) * spacing, offset + (j - 1) * spacing])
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
        push!(hb_bonds, (get_particle(subunits[1, j], :eu), get_particle(subunits[2, j], :wu)))
        push!(hb_bonds, (get_particle(subunits[1, j], :ed), get_particle(subunits[2, j], :wd)))
    end
    for i = 1 : 2
        push!(hb_bonds, (get_particle(subunits[i, 1], :nl), get_particle(subunits[i, 2], :sl)))
        push!(hb_bonds, (get_particle(subunits[i, 1], :nr), get_particle(subunits[i, 2], :sr)))
    end

    hb_bond_list = FixedBondList(hb_bonds, box)
    hb_params = HarmonicBondParameters(k, r0)
    hb = HarmonicBond(
        [
            (:eu, :wu, hb_params), 
            (:ed, :wd, hb_params),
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

    # Render squares only
    shape_info = Graphics.shape_entries(
        :square,
        Graphics.PolygonShape(
            [
                [a / 2, 0.0],
                [0.0, a / 2],
                [-a / 2, 0.0],
                [0.0, -a / 2],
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
            :square,
            Graphics.PolygonShape(
                [
                    [a / 2, 0.0],
                    [0.0, a / 2],
                    [-a / 2, 0.0],
                    [0.0, -a / 2],
                ],
                model_subunit.axes,
            );
            color = "#6F9FC6",
            edgecolor = :black,
            edgewidth = 1.5,
        ),
        Graphics.shape_entries(
            [:eu, :ed, :nl, :nr, :wu, :wd, :sl, :sr],
            Graphics.DiskShape(0.05);
            color = :red,
            edgecolor = :black,
            edgewidth = 1.5,
        ),
        Graphics.shape_entries(
            :c,
            Graphics.DiskShape(a / (2 * sqrt(2)));
            color = :gray,
            edgecolor = :black,
            edgewidth = 1.5,
        ),
    )
    bond_info = Graphics.bond_entries(
        [
            (:eu, :wu),
            (:ed, :wd),
            (:nl, :sl),
            (:nr, :sr),
        ];
        color = :red,
        linewidth = 2,
    )
    Graphics.render!(trajectories, shape_info; bond_info = bond_info)

    # Save, load, and render
    println("Saving, loading, and rendering...")
    save_data(output * "tetramer_system_2D_test.jld2"; overwrite = true, system = system, trajectories = trajectories)
    data = load_data(output * "tetramer_system_2D_test.jld2")
    system = data["system"]
    trajectories = data["trajectories"]
    run_simulation!(system, 100000; trajectories = trajectories)
    println("Run start step: $(system.clock.run_start_step)")
    println("Current step: $(system.clock.step)")
    println("Total steps: $(system.clock.total_steps)")
    println("Simulation time: $(system.clock.simulation_time)")

    save_data(output * "tetramer_trajectory_2D_test.jld2"; overwrite = true, trajectories = trajectories, shape_info = shape_info, bond_info = bond_info)

    data = load_data(output * "tetramer_trajectory_2D_test.jld2")
    trajectories = data["trajectories"]
    shape_info = data["shape_info"]
    bond_info = data["bond_info"]
    Graphics.render!(trajectories, shape_info; bond_info = bond_info)
end
run!()