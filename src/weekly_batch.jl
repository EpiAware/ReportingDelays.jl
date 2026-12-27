@doc raw"""
Hold every report until the next release, such as counts published each Thursday.

A report made on a release date is published that day, and any other waits for the next release.
With ``r_{i-1}`` and ``r_i`` two releases in a row, an event on day ``t`` is published on ``r_i`` with the chance

```math
\sum_{s = r_{i-1} + 1}^{r_i} p_{t,\, s - t},
```

where ``p_{t,d}`` is the chance that it is reported ``d`` days later, and on no other date.

Patterns stack in the order things happen, so add effects on when reports are made, such as [`weekday_effect`](@ref), before this one.

# Arguments
- `delay`: the delay from the event to its report, as [`report_date_effect`](@ref) takes it, or the result of another pattern.

# Keyword Arguments
- `released`: when reports are published, either a day of the week, such as `Thursday` from Dates, or the release dates in order.
  Give the dates when a week is skipped or a release is moved, as for a holiday.
  Releases do not have to be a week apart.
- `days`: the dates of the events, every day in order.
  A delay that already has a pattern keeps its own.
- `max_delay`: the longest delay in days from event to report, as for [`report_date_effect`](@ref).
  The wait for the release comes on top.

# Returns
A [`ReportingDelays.DelayByDay`](@ref), with a chance of zero on every date without a release.

With a day of the week, releases go on after the last of `days`, so every report is published in the end.
[`expected`](@ref) stops at the last day, so it leaves out reports published later.
With a list of dates, a report made after the last of them is never published, and the chances for that event sum to less than one.
List later releases too if you need them.

# Examples

Events on a Monday to a Thursday, released on Thursdays.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 8);

julia> delay = weekly_batch([0.5, 0.3, 0.2]; released = Thursday, days);

julia> delay.chances[1:4, :]
4×4 Matrix{Float64}:
 0.0  0.0  0.0  0.5
 0.0  0.0  0.8  0.0
 0.0  1.0  0.0  0.0
 1.0  0.0  0.0  0.0
```

The rest are published a week later, 8 days after a Wednesday event and 7 after a Thursday one.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 8);

julia> delay = weekly_batch([0.5, 0.3, 0.2]; released = Thursday, days);

julia> delay.chances[8:9, :]
2×4 Matrix{Float64}:
 0.0  0.0  0.0  0.5
 0.0  0.0  0.2  0.0
```

For the expected total of each release alone, ComposableRecurrences sums the reports between releases, with `ends` the positions of the release dates in `days`.

```jldoctest
julia> using ReportingDelays, Dates, ComposableRecurrences

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 18);

julia> cases = fill(100, 14);

julia> ends = findall(dayofweek.(days) .== Thursday);

julia> totals = ComposableRecurrences.window_sums(
           expected([0.5, 0.3, 0.2], cases), ends);

julia> totals ≈ expected(
           weekly_batch([0.5, 0.3, 0.2]; released = Thursday, days), cases)[ends]
true
```

# See also
- [`weekday_effect`](@ref): fewer reports on some days, and not none.
- [`expected`](@ref): the reports expected on each day.
"""
function weekly_batch(delay; released, days, max_delay = nothing)
    return _weekly_batch(delay, released, _check_days(days), max_delay)
end
function weekly_batch(delay::DelayByDay; released, days = delay.days)
    return _weekly_batch(delay, released, days, nothing)
end

function _weekly_batch(delay, released, days, max_delay)
    p = _day_masses(delay, max_delay, days)
    # Positions of dates count from the first day.
    last_report = length(days) + size(p, 1) - 1
    releases = _releases(released, first(days), last_report)
    opened = _opened(releases)
    # A release publishes the reports made since the one before it.
    longest = maximum(
        t -> _last_release(releases, t + size(p, 1) - 1) - t + 1,
        eachindex(days)
    )
    rows = max(longest, 1)
    chances = [
        _published(p, opened, d, t) for d in 1:rows, t in eachindex(days)
    ]
    args = (delay, (; released = _release_name(released)))
    return DelayByDay(weekly_batch, args, days, chances)
end

# A day of the week prints as its name.
_release_name(released::Integer) = Symbol(dayname(released))
_release_name(released) = released

# The chance that an event on day `t` is published `d - 1` days later: that of a
# report on any date since the release before.
function _published(p, opened, d, t)
    s = t + d - 1
    # A sum on every date, so that ReverseDiff gives every chance one type.
    total = zero(eltype(p)) + zero(eltype(p))
    s <= length(opened) && opened[s] > 0 || return total
    for from in max(1, opened[s] - t + 1):min(d, size(p, 1))
        total += _at(p, from, t)
    end
    return total
end

# The position of each release a report can be published on.
function _releases(released::Integer, first_day, last_report)
    1 <= released <= 7 || throw(
        ArgumentError(
            "a day of the week runs from 1, Monday, to 7, Sunday; got " *
                "$released"
        )
    )
    first_release = 1 + mod(released - dayofweek(first_day), 7)
    return first_release:7:(last_report + 6)
end
function _releases(released::AbstractVector{Date}, first_day, last_report)
    issorted(released; lt = <=) || throw(
        ArgumentError("give the release dates in order, each date once")
    )
    positions = [(date - first_day).value + 1 for date in released]
    releases = filter(>=(1), positions)
    isempty(releases) && throw(
        ArgumentError(
            "none of the release dates is on or after the first day, " *
                "$first_day, so nothing is published"
        )
    )
    return releases
end
function _releases(released, first_day, last_report)
    throw(
        ArgumentError(
            "`released` is a day of the week, such as Thursday from Dates, " *
                "or a vector of release dates; got $(repr(released))"
        )
    )
end

# For each position, the first report date its release publishes, and zero where
# there is no release.
function _opened(releases)
    opened = zeros(Int, last(releases))
    from = 1
    for release in releases
        opened[release] = from
        from = release + 1
    end
    return opened
end

# The release that publishes a report made at position `s`, or the last one.
function _last_release(releases, s)
    i = searchsortedfirst(releases, s)
    return releases[min(i, length(releases))]
end
