struct Summary <: Output
  filename::String
  last_infections::Vector{Float32}
  num_infections::Vector{UInt32}
  peak_daily_infections::Vector{UInt32}
  peak_daily_detections::Vector{UInt32}
  Summary(filename::AbstractString, num_trajectories::Integer) = new(
    filename,
    fill(NaN32, num_trajectories),
    zeros(UInt32, num_trajectories),
    zeros(UInt32, num_trajectories),
    zeros(UInt32, num_trajectories))
end

function pushtrajectory!(s::Summary, trajectory_id::Integer, ::Base.AbstractLock, state::MocosSim.SimState, ::MocosSim.SimParams, cb::DetectionCallback)
  days = reported_days(state, cb)
  infections = state.forest.infections
  last_id = findlast(e -> MocosSim.time(e) < length(days), infections)
  s.last_infections[trajectory_id] = isnothing(last_id) ? 0 : MocosSim.time(infections[last_id])
  s.num_infections[trajectory_id] = sum(d -> day_total(d, INFECTIONS), days; init=0)
  s.peak_daily_infections[trajectory_id] = maximum(d -> day_total(d, INFECTIONS), days; init=0)
  s.peak_daily_detections[trajectory_id] = maximum(d -> day_total(d, DETECTIONS), days; init=0)
  nothing
end

function aftertrajectories(s::Summary, ::MocosSim.SimParams)
  file = jldopen(s.filename, "w")
  try
    file["num_infections"] = s.num_infections
    file["last_infections"] = s.last_infections
    file["peak_daily_detections"] = s.peak_daily_detections
    file["peak_daily_infections"] = s.peak_daily_infections
  finally
    close(file)
  end
  nothing
end
