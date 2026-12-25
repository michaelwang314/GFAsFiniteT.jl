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
            default = 250.0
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
    kbend = parsed_args["kbend"]
    k = parsed_args["k"]
    w = sqrt(2 * ktwist / k)
    t = sqrt(kbend / k)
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
            Particle([a / 2, w / 2, t / 2], :eut), Particle([a / 2, -w / 2, t / 2], :edt), 
            Particle([-w / 2, a / 2, t / 2], :nlt), Particle([w / 2, a / 2, t / 2], :nrt),
            Particle([-a / 2, w / 2, t / 2], :wut), Particle([-a / 2, -w / 2, t / 2], :wdt),
            Particle([-w / 2, -a / 2, t / 2], :slt), Particle([w / 2, -a / 2, t / 2], :srt),
            Particle([a / 2, w / 2, -t / 2], :eub), Particle([a / 2, -w / 2, -t / 2], :edb), 
            Particle([-w / 2, a / 2, -t / 2], :nlb), Particle([w / 2, a / 2, -t / 2], :nrb),
            Particle([-a / 2, w / 2, -t / 2], :wub), Particle([-a / 2, -w / 2, -t / 2], :wdb),
            Particle([-w / 2, -a / 2, -t / 2], :slb), Particle([w / 2, -a / 2, -t / 2], :srb),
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

    bodies = subunits[:]
    excluders = get_particles(bodies, :c)

    # Initialize interactions
    hb_bonds = []
    for j = 1 : 2
        for (type1, type2) in [(:eut, :wut), (:edt, :wdt), (:eub, :wub), (:edb, :wdb)]
            p1 = get_particle(subunits[1, j], type1)
            p2 = get_particle(subunits[2, j], type2)

            push!(hb_bonds, (p1, p2), (p2, p1))
        end
    end

    for i = 1 : 2
        for (type1, type2) in [(:nlt, :slt), (:nrt, :srt), (:nlb, :slb), (:nrb, :srb)]
            p1 = get_particle(subunits[i, 1], type1)
            p2 = get_particle(subunits[i, 2], type2)

            push!(hb_bonds, (p1, p2), (p2, p1))
        end
    end

    hb_bond_list = FixedBondList(hb_bonds, box)
    hb_params = HarmonicBondParameters(k, r0)
    hb = HarmonicBond(
        [
            (:eut, :wut, hb_params), 
            (:edt, :wdt, hb_params),
            (:nlt, :slt, hb_params), 
            (:nrt, :srt, hb_params),
            (:eub, :wub, hb_params), 
            (:edb, :wdb, hb_params),
            (:nlb, :slb, hb_params), 
            (:nrb, :srb, hb_params),
        ], 
        hb_bond_list,
    )

    if lj_method == "celllist"
        σ = a / sqrt(2) * 2^(-1 / 6)
        cell_list, _ = CellList(excluders, σ, box)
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
        push!(lj_bonds, (get_particle(subunits[2, 1], :c), get_particle(subunits[1, 1], :c)))
        push!(lj_bonds, (get_particle(subunits[1, 2], :c), get_particle(subunits[2, 2], :c)))
        push!(lj_bonds, (get_particle(subunits[2, 2], :c), get_particle(subunits[1, 2], :c)))
        
        push!(lj_bonds, (get_particle(subunits[1, 1], :c), get_particle(subunits[1, 2], :c)))
        push!(lj_bonds, (get_particle(subunits[1, 2], :c), get_particle(subunits[1, 1], :c)))
        push!(lj_bonds, (get_particle(subunits[2, 1], :c), get_particle(subunits[2, 2], :c)))
        push!(lj_bonds, (get_particle(subunits[2, 2], :c), get_particle(subunits[2, 1], :c)))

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
    brownian = Brownian(bodies, kT, dt, box)

    # Initialize callback
    num_bins = 100
    angle_calculation = Callback(compute_angle_histogram!, (subunits, pi / (2 * num_bins)), zeros(Float64, num_bins + 1), histogram_interval)

    # Add components to system
    if lj_method == "celllist"
        add_components!(system, [bodies, [hb, lj], cell_list, brownian, angle_calculation])
    elseif lj_method == "fixed"
        add_components!(system, [bodies, [hb, lj], brownian, angle_calculation])
    end

    # Set save interval
    body_trajectories = Trajectories(bodies, 1000, box; tracked_bonds = get_unique_bond_pairs(hb_bond_list), start = num_steps - 1000 * 100)
    particle_trajectories = Trajectories(get_particles(bodies), 1000, box; tracked_bonds = get_unique_bond_pairs(hb_bond_list), start = num_steps - 1000 * 100)

    # Run simulation
    run_simulation!(system, num_steps; trajectories = [body_trajectories, particle_trajectories])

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

    # Render rigid bodies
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
    bond_info = merge(
        Graphics.bond_entries(
            [
                (:eut, :wut),
                (:edt, :wdt),
                (:nlt, :slt),
                (:nrt, :srt),
            ];
            color = :red,
            linewidth = 2,
        ),
        Graphics.bond_entries(
            [
                (:eub, :wub),
                (:edb, :wdb),
                (:nlb, :slb),
                (:nrb, :srb),
            ];
            color = :blue,
            linewidth = 2,
        ),
    )
    Graphics.render!(body_trajectories, shape_info; bond_info = bond_info)

    # Render all particles
    shape_info = merge(
        Graphics.shape_entries(
            [:eut, :edt, :nlt, :nrt, :wut, :wdt, :slt, :srt, :eub, :edb, :nlb, :nrb, :wub, :wdb, :slb, :srb],
            Graphics.SphereShape(0.05);
            color = :green,
        ),
        Graphics.shape_entries(
            :c,
            Graphics.SphereShape(a / (2 * sqrt(2)));
            color = :gray,
        ),
    )
    bond_info = merge(
        Graphics.bond_entries(
            [
                (:eut, :wut),
                (:edt, :wdt),
                (:nlt, :slt),
                (:nrt, :srt),
            ];
            color = :red,
            linewidth = 2,
        ),
        Graphics.bond_entries(
            [
                (:eub, :wub),
                (:edb, :wdb),
                (:nlb, :slb),
                (:nrb, :srb),
            ];
            color = :blue,
            linewidth = 2,
        ),
    )
    Graphics.render!(particle_trajectories, shape_info; bond_info = bond_info)

    # Render rigid bodies as spheres
    shape_info = Graphics.shape_entries(
        :cuboid,
        Graphics.SphereShape(a / 2);
        color = "#6F9FC6",
    )
    bond_info = merge(
        Graphics.bond_entries(
            [
                (:eut, :wut),
                (:edt, :wdt),
                (:nlt, :slt),
                (:nrt, :srt),
            ];
            color = :red,
            linewidth = 2,
        ),
        Graphics.bond_entries(
            [
                (:eub, :wub),
                (:edb, :wdb),
                (:nlb, :slb),
                (:nrb, :srb),
            ];
            color = :blue,
            linewidth = 2,
        ),
    )
    Graphics.render!(body_trajectories, shape_info; bond_info = bond_info)

    # Save, load, and render
    println("Saving, loading, and rendering...")
    save_data(output * "test_system_3D.jld2"; overwrite = false, system = system, trajectories = body_trajectories)
    data = load_data(output * "test_system_3D.jld2")
    system = data["system"]
    body_trajectories = data["trajectories"]
    run_simulation!(system, 100000; trajectories = body_trajectories)
    println("Run start step: $(system.clock.run_start_step)")
    println("Current step: $(system.clock.step)")
    println("Total steps: $(system.clock.total_steps)")
    println("Simulation time: $(system.clock.simulation_time)")

    save_data(output * "test_trajectories_3D.jld2"; overwrite = false, trajectories = body_trajectories)
    save_data(output * "test_shape_info_3D.jld2"; overwrite = false, shape_info = shape_info)
    save_data(output * "test_bond_info_3D.jld2"; overwrite = false, bond_info = bond_info)
    save_data(output * "test_data_3D.jld2"; overwrite = false, trajectories = body_trajectories, shape_info = shape_info, bond_info = bond_info)

    data = load_data(output * "test_data_3D.jld2")
    body_trajectories = data["trajectories"]
    shape_info = data["shape_info"]
    bond_info = data["bond_info"]
    Graphics.render!(body_trajectories, shape_info; bond_info = bond_info)
end
run!()