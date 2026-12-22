# Aggregate only. Each trajectory owns its episode times and counters.
mutable struct TimingMetric
  n::Int
  total::Float64
  bins::Dict{Int,Int}
end
TimingMetric() = TimingMetric(0, 0., Dict{Int,Int}())
const TimingGroup = Dict{String,TimingMetric}
const TimingGroups = Dict{Tuple{Bool,Int},TimingGroup}

function timing_add!(group, key, value)
  isfinite(value) || return
  m = get!(TimingMetric, group, key)
  m.n += 1
  m.total += value
  day = floor(Int, value)
  m.bins[day] = get(m.bins, day, 0) + 1
end

function timing_pair!(g, a, b, infected, infectious, symptoms, seen)
  gi = infected[b] - infected[a]
  timing_add!(g, "gi", gi)
  timing_add!(g, "latent_source", infectious[a] - infected[a])
  timing_add!(g, "latent_target", infectious[b] - infected[b])
  timing_add!(g, "inc_source", symptoms[a] - infected[a])
  timing_add!(g, "inc_target", symptoms[b] - infected[b])
  if !seen[a]
    timing_add!(g, "inc_unique", symptoms[a] - infected[a])
    seen[a] = true
  end
  if isfinite(symptoms[a])
    timing_add!(g, "pre", 100.0 * (infected[b] < symptoms[a]))
    if isfinite(symptoms[b])
      si = symptoms[b] - symptoms[a]
      timing_add!(g, "si", si)
      timing_add!(g, "negative", 100.0 * (si < 0))
      timing_add!(g, "gi_matched", gi)
      timing_add!(g, "inc_a_matched", symptoms[a] - infected[a])
      timing_add!(g, "inc_b_matched", symptoms[b] - infected[b])
    end
  end
end

function timing_rows(groups)
  [Dict("home"=>home, "size"=>size, "metric"=>key, "n"=>m.n,
        "sum"=>m.total, "mean"=>m.total/m.n, "bins"=>m.bins)
   for ((home,size),group) in groups for (key,m) in group]
end

# Mirror MocosSim.simulate! only in diagnostic mode. The normal callback
# cannot observe rejected events. Never sample from the simulation RNG.
function transmission_run!(state, params, callback, seed, limit)
  groups = TimingGroups()
  infected, infectious, symptoms = Float64[], Float64[], Float64[]
  links = Tuple{UInt32,UInt32,Bool,Int}[]
  forest = state.forest
  last_time = 0.0
  while !isempty(state.queue)
    e = pop!(state.queue)
    k = MocosSim.kind(e)
    t = Float64(MocosSim.time(e))
    last_time = t
    pair = k == MocosSim.TransmissionEvent && t < limit
    if pair
      source = MocosSim.source(e)
      a = MocosSim.recentinfectionof(forest, source)
      home = MocosSim.contactkind(e) == MocosSim.HouseholdContact
      size = length(MocosSim.householdof(params, source))
      timing_add!(get!(TimingGroup, groups, (home,size)), "planned", t - infected[a])
    end
    MocosSim.execute!(state, params, e) || continue
    if t < limit
      if MocosSim.istransmission(k)
        push!(infected, t)
        push!(infectious, NaN)
        push!(symptoms, NaN)
        @assert length(forest.infections) == length(infected)
        pair && push!(links, (a, UInt32(length(infected)), home, size))
      elseif k in (MocosSim.BecomeInfectiousEvent, MocosSim.MildSymptomsEvent, MocosSim.SevereSymptomsEvent)
        i = MocosSim.recentinfectionof(forest, MocosSim.subject(e))
        if k == MocosSim.BecomeInfectiousEvent
          infectious[i] = t
        elseif isnan(symptoms[i])
          symptoms[i] = t
        end
      end
    end
    callback(e, state, params) || break
  end
  seen = (falses(length(infected)), falses(length(infected)))
  for (a,b,home,size) in links
    timing_pair!(groups[(home,size)], a, b, infected, infectious, symptoms, seen[1+home])
  end
  Dict("schema"=>"mocos-timing-1", "seed"=>seed, "limit"=>limit,
       "last_event"=>last_time, "rows"=>timing_rows(groups))
end
