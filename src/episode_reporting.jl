# Events at t in [d-1, d) belong to day d. Each trajectory owns its counters.
# The two breakdowns always receive the same increment, even for asymptomatic
# infections detected by screening. Column indices are internal to the report.
const AGE_BOUNDS = [0, 5, 15, 35, 60, 80]
const AGE_LABELS = ("00_04", "05_14", "15_34", "35_59", "60_79", "80_plus")
const STRAINS = filter(!=(MocosSim.NullStrain), instances(MocosSim.StrainKind))
const CONTACTS = filter(!=(MocosSim.NoContact), instances(MocosSim.ContactKind))
const INFECTIONS, DETECTIONS, DEATHS, ADMISSIONS, RELEASES, REINFECTIONS = 1:6

mutable struct DayCounts
  age::Matrix{Int}
  variant::Matrix{Int}
  contact::Vector{Int}
  symptomatic::Int
  students::Int
end
DayCounts() = DayCounts(zeros(Int, length(AGE_LABELS), 6), zeros(Int, length(STRAINS), 6),
                        zeros(Int, length(CONTACTS)), 0, 0)

function record!(days::Vector{DayCounts}, t, age, strain, metric)
  day = floor(Int, t) + 1
  day >= 1 || throw(ArgumentError("Negative event time in daily report"))
  strain != MocosSim.NullStrain || throw(ArgumentError("Event has no infection episode at t=$t"))
  while length(days) < day
    push!(days, DayCounts())
  end
  bucket = days[day]
  bucket.age[age, metric] += 1
  bucket.variant[Int(strain), metric] += 1
  bucket
end

function record_infection!(days, event, params, progression, repeated)
  id = MocosSim.subject(event)
  age = MocosSim.agegroup(AGE_BOUNDS, params.ages[id])
  strain = MocosSim.strainkind(event)
  t = MocosSim.time(event)
  bucket = record!(days, t, age, strain, INFECTIONS)
  bucket.contact[Int(MocosSim.contactkind(event))] += 1
  bucket.symptomatic += progression.severity in (MocosSim.Mild, MocosSim.Severe, MocosSim.Critical)
  repeated && record!(days, t, age, strain, REINFECTIONS)

  # The model samples these offsets at infection and clears them at recovery.
  # Preserve the launcher's projected outcome definition. Do not count a second
  # time on GoHospitalEvent or DeathEvent. Clip only on export, after resume.
  if !ismissing(progression.death_time)
    record!(days, Float64(t) + progression.death_time, age, strain, DEATHS)
  end
  if !ismissing(progression.severe_symptoms_time)
    record!(days, Float64(t) + progression.severe_symptoms_time, age, strain, ADMISSIONS)
    finish = coalesce(progression.recovery_time, progression.death_time)
    ismissing(finish) || record!(days, Float64(t) + finish, age, strain, RELEASES)
  end
  nothing
end

function record_detection!(days, event, state, params)
  id = MocosSim.subject(event)
  infection = MocosSim.recentbackwardinfection(state, id)
  age = MocosSim.agegroup(AGE_BOUNDS, params.ages[id])
  bucket = record!(days, MocosSim.time(event), age, MocosSim.strainkind(infection), DETECTIONS)
  bucket.students += params.attending_schools[id]
  nothing
end

# Only the explicitly requested per-person dump needs a row per episode.
# The indexes are the append-only indexes of state.forest.infections.
struct EpisodeDump
  progressions::Vector{MocosSim.Progression}
  detections::Vector{OptTimePoint}
  kinds::Vector{UInt8}
end
EpisodeDump() = EpisodeDump(MocosSim.Progression[], OptTimePoint[], UInt8[])

function reset!(dump::EpisodeDump)
  empty!(dump.progressions)
  empty!(dump.detections)
  empty!(dump.kinds)
end
