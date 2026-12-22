struct RunDump <: Output
  path_prefix::String
  RunDump(path_prefix::AbstractString) = new(path_prefix)
end
RunDump(path_prefix::AbstractString, ::Integer) = RunDump(path_prefix)

function save_episode_dump(group, state, cb)
  dump = cb.episodes
  isnothing(dump) && error("Missing episode history for run dump")
  infections = state.forest.infections
  length(infections) == length(dump.progressions) || error("Infection history and episode dump differ")
  horizon = length(reported_days(state, cb))
  n = something(findlast(e -> MocosSim.time(e) < horizon, infections), 0)
  events = @view infections[1:n]
  group["subject_ids"] = MocosSim.subject.(events)
  group["source_ids"] = MocosSim.source.(events)
  group["contact_kinds"] = UInt8.(MocosSim.contactkind.(events))
  group["strain_kinds"] = UInt8.(MocosSim.strainkind.(events))
  group["infections"] = Float64.(MocosSim.time.(events))
  observed(t) = ismissing(t) || t >= horizon ? NaN : Float64(t)
  group["detections"] = Float64[observed(dump.detections[i]) for i in 1:n]
  group["detection_types"] = UInt8[isnan(observed(dump.detections[i])) ? 0 : dump.kinds[i] for i in 1:n]
  for (key, field) in (("deaths", :death_time), ("hospitalizations", :severe_symptoms_time),
                       ("recovery_times", :recovery_time), ("incubation_times", :incubation_time))
    group[key] = Float64[observed(Float64(MocosSim.time(events[i])) +
                                  getproperty(dump.progressions[i], field)) for i in 1:n]
  end
end

function pushtrajectory!(d::RunDump, trajectory_id::Integer, writelock::Base.AbstractLock, state::MocosSim.SimState, params::MocosSim.SimParams, callback::DetectionCallback)
  try lock(writelock)
    f = jldopen(d.path_prefix*"_$trajectory_id.jld2", "w", compress=true)
    try
      dict = JLD2.Group(f, string(trajectory_id))
      save_episode_dump(JLD2.Group(dict, "episodes"), state, callback)
      num_individuals = MocosSim.numindividuals(state)
      infection_times = Vector{OptTimePoint}(missing, num_individuals)
      detection_times = Vector{OptTimePoint}(missing, num_individuals)
      death_times = Vector{OptTimePoint}(missing, num_individuals)
      hosp_times = Vector{OptTimePoint}(missing, num_individuals)
      recovery_times = Vector{OptTimePoint}(missing, num_individuals)
      incubation_times = Vector{OptTimePoint}(missing, num_individuals)

      # Prepare an array to store the contact kind as strings
      contact_kinds = Vector{String}(undef, num_individuals)
      strain_kinds = Vector{String}(undef, num_individuals)

      source_ids = Vector{Union{Missing, UInt32}}(missing, num_individuals)

      hospitalization_progressions = getproperty.(state.progressions, :severe_symptoms_time)
      death_progressions = getproperty.(state.progressions, :death_time)
      recovery_progressions = getproperty.(state.progressions, :recovery_time)
      incubation_progressions = getproperty.(state.progressions, :incubation_time)
      for i in 1:num_individuals
        event = MocosSim.backwardinfection(state, i)
        kind = contactkind(event)
        infection_times[i] = ifelse(kind == MocosSim.NoContact, missing, time(event))
        detection_times[i] = callback.detection_times[i]
        death_times[i] = infection_times[i] + death_progressions[i]
        hosp_times[i] = infection_times[i] + hospitalization_progressions[i]
        recovery_times[i] = infection_times[i] + recovery_progressions[i]
        incubation_times[i] = infection_times[i] + incubation_progressions[i]
        # Convert enum to string
        contact_kinds[i] = string(kind)
        strain_kind = MocosSim.strainkind(event)
        strain_kinds[i] = string(strain_kind)

        source_ids[i] = ifelse(MocosSim.NoContact == kind || MocosSim.OutsideContact == kind, missing, MocosSim.source(event))
      end
      dict["detections"] = detection_times
      dict["infections"] = infection_times
      dict["deaths"] = death_times
      dict["hospitalizations"] = hosp_times
      dict["recovery_times"] = recovery_times
      dict["incubation_times"] = incubation_times
      dict["contact_kinds"] = contact_kinds
      dict["strain_kinds"] = strain_kinds
      dict["source_ids"] = source_ids
    finally
      close(f)
    end
  finally
    unlock(writelock)
  end
  nothing
end
