using StatsBase
using JLD2

function daily!(f, counts::AbstractVector{T} where T<:Integer, arr)
  fill!(counts, 0)
  max_day = length(counts)
  for a in arr
    t = f(a)
    if ismissing(t) || !isfinite(t)
      continue
    end
    day = floor(Int, t) + 1
    if day <= max_day
      counts[day] += 1
    end
  end
  counts
end

daily!(counts, arr) = daily!(identity, counts, arr)
daily(f::Function, times) = daily!(f, fill(0, ceil(Int, maximum(f, times))), times)
daily(times, max_time=ceil(Int, maximum(times))) = daily!(fill(0, max_time), times)

struct DailyTrajectories <: Output
  file::JLD2.JLDFile
end

DailyTrajectories(fname::AbstractString) = DailyTrajectories(JLD2.jldopen(fname, "w+", compress=true))
DailyTrajectories(fname::AbstractString, ::Integer) = DailyTrajectories(fname)

function pushtrajectory!(d::DailyTrajectories, trajectory_id::Integer, writelock::Base.AbstractLock, state::MocosSim.SimState, params::MocosSim.SimParams, cb::DetectionCallback)
  try
    lock(writelock)
    trajectory_group = JLD2.Group(d.file, string(trajectory_id))
    save_daily_trajectories(trajectory_group, state, params, cb)
  finally
    unlock(writelock)
  end
  nothing
end

aftertrajectories(d::DailyTrajectories, ::MocosSim.SimParams) = close(d.file)

# The launcher stops *after* executing the first event at or beyond the
# horizon. Never include that event in a report for the preceding days.
function reported_days(state, cb)
  untimed = cb.time_limit == typemax(MocosSim.TimePoint)
  finished = isempty(state.queue) && MocosSim.numinfected(state.stats) < cb.max_num_infected
  n = if finished
    untimed ? length(cb.days) : floor(Int, cb.time_limit)
  else
    floor(Int, min(MocosSim.time(state), cb.time_limit))
  end
  while length(cb.days) < n
    push!(cb.days, DayCounts())
  end
  @view cb.days[1:n]
end

day_total(d, metric) = sum(@view d.age[:, metric])

# Output, RKI age key and historical threshold key, respectively.
const DAILY_KEYS = (
  ("infections", "infections", "infections"),
  ("detections", "detections", "detections"),
  ("deaths", "deaths", "death"),
  ("hospitalizations", "hospitalization_admissions", "hospitalization_admissions"),
  ("hospital_releases", "hospitalization_releases", "hospitalization_releases"),
  ("reinfections", "reinfections", nothing),
)

function save_daily_trajectories(dict, state::MocosSim.SimState, ::MocosSim.SimParams, cb::DetectionCallback)
  days = reported_days(state, cb)
  for (metric, (name, age_key, legacy)) in enumerate(DAILY_KEYS)
    totals = Int[day_total(d, metric) for d in days]
    all(sum(@view(d.variant[:, metric])) == total for (d, total) in zip(days, totals)) ||
      error("Daily variant and age totals differ for $name")
    dict["daily_$name"] = totals
    if metric in (DETECTIONS, DEATHS)
      dict["daily_age_total_$name"] = totals
    end
    for (group, label) in enumerate(AGE_LABELS)
      values = Int[d.age[group, metric] for d in days]
      dict["daily_age_$(label)_$(age_key)"] = values
      if !isnothing(legacy)
        dict["daily_$(legacy)_$(AGE_BOUNDS[group])"] = values
      end
    end
    for strain in STRAINS
      variant = lowercase(replace(string(strain), "Strain" => ""))
      dict["daily_variant_$(name)_$(variant)"] = Int[d.variant[Int(strain), metric] for d in days]
    end
  end
  dict["daily_first_infections"] = Int[day_total(d, INFECTIONS) - day_total(d, REINFECTIONS) for d in days]
  dict["daily_symptomatic_infections"] = Int[d.symptomatic for d in days]
  dict["daily_student_detections"] = Int[d.students for d in days]
  for kind in CONTACTS
    dict["daily_" * lowercase(string(kind))] = Int[d.contact[Int(kind)] for d in days]
  end
  nothing
end
