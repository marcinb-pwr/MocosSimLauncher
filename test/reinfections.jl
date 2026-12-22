@testset "episode reports preserve a trajectory prefix" begin
  mktempdir() do directory
    cfg = minimal_config(write_test_population(joinpath(directory, "population.jld2")))
    params = Launcher.read_params(cfg, MersenneTwister(7))
    state = MocosSim.SimState(3)
    cb = Launcher.DetectionCallback(3, 100, MocosSim.TimePoint(30); dump_episodes=true)
    function emit!(event)
      state.time = MocosSim.time(event)
      if MocosSim.istransmission(event)
        MocosSim.registerinfection!(state, event)
      end
      cb(event, state, params)
    end
    function report(callback=cb)
      result = Dict{String,Any}()
      Launcher.save_daily_trajectories(result, state, params, callback)
      result
    end
    infect(t, id, strain) = MocosSim.Event(Val(MocosSim.OutsideInfectionEvent), t, id, strain)
    detect(t, id) = MocosSim.Event(Val(MocosSim.DetectionEvent), t, id, MocosSim.FromTracingDetection)
    asymptomatic = MocosSim.Progression(MocosSim.Asymptomatic, 1, missing, missing, 5, missing)
    state.progressions[1] = asymptomatic
    emit!(infect(0, 1, MocosSim.DeltaStrain))
    emit!(detect(1, 1))
    state.progressions[2] = MocosSim.Progression(MocosSim.Severe, 1, 2, 3, 8, missing)
    emit!(MocosSim.Event(Val(MocosSim.TransmissionEvent), 1.5, 2, 1,
                         MocosSim.HouseholdContact, MocosSim.DeltaStrain))
    emit!(detect(2, 2))
    state.progressions[1] = MocosSim.Progression()
    state.progressions[2] = MocosSim.Progression()
    short_cb = Launcher.DetectionCallback(3, 100, MocosSim.TimePoint(10))
    append!(short_cb.days, cb.days)
    prefix = report(short_cb)
    @test prefix["daily_detections"][2] == 1
    @test prefix["daily_student_detections"][2] == 1
    @test prefix["daily_hospitalizations"][5] == prefix["daily_hospital_releases"][10] == 1
    @test sum(prefix["daily_symptomatic_infections"]) == 1

    # An undetected second infection must never inherit an earlier detection.
    state.progressions[1] = asymptomatic
    emit!(infect(12, 1, MocosSim.OmicronStrain))
    @test ismissing(cb.detection_times[1])
    @test cb.detection_types[1] == UInt8(MocosSim.NoDetection)
    @test sum(report()["daily_variant_detections_omicron"]) == 0
    @test sum(report()["daily_variant_detections_delta"]) == 2

    # A new detection, including a same-strain reinfection, adds a new record.
    state.progressions[2] = MocosSim.Progression(MocosSim.Critical, 1, 2, 4, missing, 9)
    emit!(infect(14.25, 2, MocosSim.OmicronStrain))
    emit!(detect(16, 2))
    state.progressions[1] = asymptomatic
    emit!(infect(22, 1, MocosSim.OmicronStrain))
    emit!(detect(23, 1))
    # A callback at exactly t=30 stops the loop. It is not part of days 1:30.
    state.progressions[3] = asymptomatic
    @test !emit!(infect(30, 3, MocosSim.OmicronStrain))
    result = report()
    @test Set(keys(prefix)) == Set(keys(result))
    @test all(length(result[k]) == 30 && result[k][1:10] == prefix[k] for k in keys(prefix))
    @test sum(result["daily_infections"]) == 5
    @test sum(result["daily_reinfections"]) == 3
    @test sum(result["daily_first_infections"]) == 2
    @test result["daily_first_infections"] + result["daily_reinfections"] == result["daily_infections"]
    @test sum(result["daily_variant_reinfections_omicron"]) == 3
    @test sum(result["daily_variant_infections_delta"]) == 2
    @test sum(result["daily_variant_detections_omicron"]) == 2
    @test sum(result["daily_age_15_34_detections"]) == 2
    @test result["daily_variant_deaths_omicron"][24] == 1
    @test result["daily_variant_hospital_releases_omicron"][24] == 1
    @test result["daily_age_total_detections"] == result["daily_detections"]
    @test result["daily_age_total_deaths"] == result["daily_deaths"]
    @test result["daily_householdcontact"] + result["daily_outsidecontact"] == result["daily_infections"]
    @test sum(result["daily_student_detections"]) == 2
    for (name, age_key, _) in Launcher.DAILY_KEYS
      @test result["daily_$name"] == sum(result["daily_age_$(label)_$(age_key)"] for label in Launcher.AGE_LABELS)
      @test result["daily_$name"] == sum(v for (k,v) in result if startswith(k, "daily_variant_$(name)_"))
    end
    summary = Launcher.Summary("unused", 1)
    Launcher.pushtrajectory!(summary, 1, ReentrantLock(), state, params, cb)
    @test summary.peak_daily_detections[1] == maximum(result["daily_detections"])
    @test summary.peak_daily_infections[1] == maximum(result["daily_infections"])
    @test summary.num_infections[1] == sum(result["daily_infections"])
    @test summary.last_infections[1] == 22

    path = joinpath(directory, "run")
    Launcher.pushtrajectory!(Launcher.RunDump(path), 1, ReentrantLock(), state, params, cb)
    jldopen(path * "_1.jld2", "r") do f
      episodes = f["1/episodes"]
      @test episodes["infections"] == [0, 1.5, 12, 14.25, 22]
      @test isequal(episodes["detections"], [1, 2, NaN, 16, 23])
      @test episodes["subject_ids"] == [1, 2, 1, 2, 1]
      @test episodes["strain_kinds"] == UInt8[3, 3, 4, 4, 4]
      @test episodes["deaths"][4] == 23.25
    end
    checkpoint = joinpath(directory, "checkpoint.jld2")
    Launcher.save_checkpoint(checkpoint, state, cb, Launcher.TrajectoryContext())
    _, restored, _, _, _ = Launcher.load_resume_state(checkpoint)
    @test report(restored) == result
    @test isequal(restored.episodes.detections, cb.episodes.detections)
    Launcher.reset!(cb)
    @test isempty(cb.days)
    @test isempty(cb.episodes.detections)
    @test all(iszero, report()["daily_detections"])
  end
end

@testset "CLI reports agree across horizons and a resumed state" begin
  mktempdir() do directory
    cfg = minimal_config(write_test_population(joinpath(directory, "population.jld2")))
    cfg["checkpoint_time"] = 0.0
    cfg["params_seed"] = 78
    cfg["mild_detection_prob"] = 1.0
    cfg["mild_detection_delay"] = 0.2
    push!(cfg["imported_cases"], Dict("function"=>"InstantOutsideCases",
      "params"=>Dict("import_time"=>25.0, "num_infections"=>1, "strain"=>"Omicron")))
    checkpoint = joinpath(directory, "mid.jld2")
    function run(name, days, args...)
      cfg["stop_simulation_time"] = days
      config = joinpath(directory, name * ".json")
      write(config, JSON.json(cfg))
      daily = joinpath(directory, name * ".jld2")
      Launcher.launch([config, "--output-daily", daily, args...])
      jldopen(daily, "r") do f
        group = f["1"]
        Dict(k=>group[k] for k in keys(group))
      end
    end
    short = run("short", 15, "--output-checkpoint", checkpoint)
    long = run("long", 45)
    resumed = run("resumed", 45, "--resume-from-checkpoint", checkpoint)
    @test all(length(x)==45 for x in values(long))
    @test all(short[k] == long[k][1:15] for k in keys(long))
    @test long == resumed
    @test sum(long["daily_variant_detections_omicron"][1:25]) == 0
    @test sum(long["daily_detections"]) > 0
  end
end
