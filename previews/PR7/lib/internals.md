# Internal Documentation

Documentation for `ReportingDelays`'s internal interface.

## Contents
- [Internal Documentation](internals#Internal-Documentation)
    - [Contents](internals#contents)
    - [Index](internals#index)
    - [Internal API](internals#Internal-API)

## Index
- [`ReportingDelays._are_chances`](#ReportingDelays._are_chances)
- [`ReportingDelays._chance`](#ReportingDelays._chance)
- [`ReportingDelays._chances`](#ReportingDelays._chances)
- [`ReportingDelays._check_reported`](#ReportingDelays._check_reported)
- [`ReportingDelays._convolution`](#ReportingDelays._convolution)
- [`ReportingDelays._days`](#ReportingDelays._days)
- [`ReportingDelays._last_release`](#ReportingDelays._last_release)
- [`ReportingDelays._masses`](#ReportingDelays._masses)
- [`ReportingDelays._opened`](#ReportingDelays._opened)
- [`ReportingDelays._published`](#ReportingDelays._published)
- [`ReportingDelays._releases`](#ReportingDelays._releases)
- [`ReportingDelays._with_week`](#ReportingDelays._with_week)

## Internal API

ReportingDelays._are_chances

```julia
_are_chances(p) -> Any

```

Whether `p` holds chances: none below zero, and a sum of at most one. They are checked by value, as a ForwardDiff number that equals a limit is compared by its derivative.

ReportingDelays._chance

```julia
_chance(p, d, t) -> Any

```

The chance of a report in row `d` for a case on day `t`, zero past the end of a delay shorter than the others.

ReportingDelays._chances

```julia
_chances(delay, days, max_delay) -> Any

```

The chances of a delay for cases on `days`: a vector where the days share a delay, and a column for each day where they do not.

ReportingDelays._check_reported

```julia
_check_reported(p, days)

```

Throw an error if no case on some day is reported, as with no chance left the shape of that day's delay is gone.

ReportingDelays._convolution

```julia
_convolution(
    p::AbstractVector
) -> Convolution{K, ComposableRecurrences.Direct} where K<:(AbstractVector)

```

Chances that every day shares, or a column of them for each day.

ReportingDelays._days

```julia
_days(
    delay::ReportingDelays.DelayByDay
) -> AbstractVector{Dates.Date}

```

The dates of the cases: a delay by day has its own.

ReportingDelays._last_release

```julia
_last_release(releases, s) -> Any

```

The release that publishes a report made at position `s`, or the last one.

ReportingDelays._masses

```julia
_masses(delay, max_delay) -> Any

```

The chance of a report on each day after the case, day 0 first. What lies past the longest delay is left out and not made up for elsewhere, and `delay_lags` keeps it small.

ReportingDelays._opened

```julia
_opened(releases) -> Any

```

For each position, the first report date its release publishes, and zero where there is no release.

ReportingDelays._published

```julia
_published(p, opened, d, t) -> Any

```

The chance that a case on day `t` is published `d - 1` days later: that of a report on any date since the release before.

ReportingDelays._releases

```julia
_releases(open::Integer, first_day, last_report) -> Any

```

The position of each open day a report can come out on.

ReportingDelays._with_week

```julia
_with_week(p::AbstractVector, effect, days) -> Any

```

The chances of a delay with an effect for each day of the week. Where the days share a delay, it only differs by the day of the week, so the first seven days are worked out and repeated.
