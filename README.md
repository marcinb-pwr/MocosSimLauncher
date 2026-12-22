# MocosSimLauncher

A CLI launcher for MocosSim simulation

[![Build Status](https://app.travis-ci.com/MOCOS-COVID19/MocosSimLauncher.svg?branch=master)](https://app.travis-ci.com/MOCOS-COVID19/MocosSimLauncher)

## Hospitalization by age

The launcher passes `initial_conditions.hospitalization_multiplier_by_age`
to MocosSim. This example tests a 36% reduction for people under 60. Merge
the fields into the existing `initial_conditions` object, keeping the
immunization settings and other scenario data.

```json
{
  "initial_conditions": {
    "hospitalization_multiplier": 1.0,
    "death_multiplier": 1.0,
    "hospitalization_multiplier_by_age": {
      "00_14": 0.64,
      "15_34": 0.64,
      "35_59": 0.64,
      "60_79": 1.0,
      "80_plus": 1.0
    }
  }
}
```

TOML configurations use the table
`[initial_conditions.hospitalization_multiplier_by_age]` with the same keys.
Values multiply the global hospitalization multiplier. The default for every
omitted group is 1.0. The output still reports ages 0–4 and 5–14 separately.
Hospitalization risk affects severe and critical outcomes, so compare both
admissions and deaths. Start a fresh trajectory when changing these factors
to include the effect on earlier infections.

## Daily reporting with reinfections

Version 0.4.0 declares `episodes-v1` in Project.toml. The launcher updates a
separate set of daily counters for every trajectory. Day 1 covers times in
[0, 1). A run through day H excludes events at or after time H. Extending an
otherwise identical run must preserve every daily series through H.

* `daily_infections` counts all successful infections, including imports and
  reinfections. Its value equals `daily_first_infections + daily_reinfections`
  every day. The sum of first infections counts distinct people ever infected.
  The sum of reinfections counts episodes. One person can have several.
* `daily_detections` counts each detection the simulator actually executes,
  including screening of asymptomatic people. Attribution uses the person's
  most recent registered infection **at the time of detection**. An infection
  later in the simulation cannot change that assignment. The model decides
  whether a queued test executes. Its detection event has no specimen identifier.
* The launcher records clinical outcomes from the progression sampled for each
  infection before recovery can clear the progression. Deaths, admissions and
  releases use the same projected dates as earlier versions. A fatal hospital
  stay ends on the date of death. A projected death and a DeathEvent never
  contribute twice.
* `daily_age_<band>_infections` includes asymptomatic infections. The RKI age
  bands and the historical threshold keys remain available. All six daily
  totals have age and variant breakdowns, including
  `daily_variant_detections_omicron` and `daily_variant_reinfections_omicron`.
  The summary uses the same days and event counts. Each completed trajectory
  passed to additional outputs still has the original transmission forest.

Normal daily output needs only the new daily counters in memory. It does not
write person records or full simulation states. For a detailed analysis,
request `--output-run-dump-prefix run`. The group `1/episodes` in `run_1.jld2`
has one row per reported infection in chronological order. It includes subject
and source IDs, contact and strain codes, and absolute event times. Missing or
later times are NaN. The numeric codes match MocosSim enums. The existing
person-level fields are last-episode snapshots. Use the episode group for
longitudinal analysis. Enable the dump when creating a simulation checkpoint
if you need it after resuming.

Start fresh after upgrading. A legacy state or an old daily output cannot
recover all previously discarded episodes. Keep the original inputs and
seeds for a paired replay. Do not copy an old daily writer over this checkout.

Run the regression tests with Julia 1.7.0 from the launcher directory.

```sh
julia --startup-file=no --project=. test/runtests.jl
```

### Transmission timing audit

Add `--output-transmission-prefix timing` to a fresh launch. Each trajectory
writes `timing_ID.json` for MocosSimVisualizations/scripts/transmission_report.jl.
Use stop_simulation_time = 240 for [0,240). Runs start at zero even if a scoring
window starts later. Resume is rejected because earlier attempts are unavailable.
The optional observer mirrors the pinned engine event loop without RNG calls.
It uses memory proportional to infections and realized links. Existing daily
series and old episode dumps cannot recover rejected attempts.

Each row contains a channel, source household size, metric, denominator n,
sum, mean and floor-day bins [d,d+1). Planned GI includes all dequeued
TransmissionEvents before the limit, including rejected ones. Events still
queued at termination are excluded. The source is its latest infection episode
at dispatch. Imports have no incoming link. Realized GI counts accepted links.
Latencies use observed infectiousness events. Incubation uses the first observed
mild or severe onset. Missing endpoints are excluded per metric without imputation.
Pre uses observed source onset and negative SI requires both onsets (percent).
Unique source incubation counts each transmitting episode once per channel.
Matched GI and both matched incubation means use the SI subset. Early termination
and censoring can bias these summaries. Check last_event against limit.

### Incubation by variant

Set `initial_conditions.incubation_period_ratio` in JSON or TOML. For example,
the following neutral configuration explicitly sets Omicron and leaves all
other strains at their default of 1.0.

```toml
[initial_conditions.incubation_period_ratio]
Omicron = 1.0
```

Use Original (Chinese), Alpha (British), Delta or Omicron. Names are case
sensitive. A four-element array follows that same order. Ratios must be
positive finite numbers. The old unused `incubation_ratio` key stays ignored.
Each factor multiplies both infection-to-first-symptom time and latency for
the episode's strain. Later intervals relative to onset stay fixed. These
are dimensionless factors, not durations in days. See MocosSim PR #6.
