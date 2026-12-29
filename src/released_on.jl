@doc raw"""
Hold every report until the next open day, such as counts published each Thursday or an office that closes at weekends.

Reports only come out on the days in `open`.
A report made on one of them comes out that day, and any other waits for the next.
With ``r_{i-1}`` and ``r_i`` two open days in a row, a case on day ``t`` comes out on ``r_i`` with the chance

```math
\sum_{s = r_{i-1} + 1}^{r_i} p_{t,\, s - t},
```

where ``p_{t,d}`` is the chance that it is reported ``d`` days later, and on no other date.

Patterns stack in the order things happen, so add effects on when reports are made, such as [`weekday_effect`](@ref), before this one.

# Arguments
- `delay`: the delay from the case to its report, as [`report_date_effect`](@ref) takes it, or the result of another pattern.
- `open`: when reports come out, either a day of the week, such as `Thursday` from Dates, or a vector of dates in order.
  The dates can be any distance apart.

# Keyword Arguments
- `days`: the dates of the cases, every day in order.
  A delay that already has a pattern keeps its own.
- `max_delay`: the longest delay in days from case to report, as for [`report_date_effect`](@ref).
  The wait for an open day comes on top.

# Returns
A [`ReportingDelays.DelayByDay`](@ref), with a chance of zero on every date that is not open.

With a day of the week, open days go on after the last of `days`, so every report comes out in the end.
`Convolution(delay)(cases)` stops at the last day, so it leaves out reports that come out later.
With a vector of dates, a report made after the last of them is lost.
It is not shared out over the open days, so the chances for that case sum to less than one.
List later dates too if you need them.

# Examples

An office is closed at weekends and on Monday 12 January, so a report made on Saturday 10 January waits until the Tuesday.

```jldoctest
julia> using ReportingDelays, Dates, Distributions

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 16);

julia> open = filter(d -> dayofweek(d) <= 5 && d != Date(2026, 1, 12), days);

julia> delay = released_on([0.5, 0.3, 0.2], open; days);

julia> friday = delay_on(delay, Date(2026, 1, 9));

julia> pdf.(friday, 0:4)
5-element Vector{Float64}:
 0.5
 0.0
 0.0
 0.0
 0.5
```

Cases on a Monday to a Thursday, released on Thursdays.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 8);

julia> delay = released_on([0.5, 0.3, 0.2], Thursday; days);

julia> delay.chances[1:4, :]
4×4 Matrix{Float64}:
 0.0  0.0  0.0  0.5
 0.0  0.0  0.8  0.0
 0.0  1.0  0.0  0.0
 1.0  0.0  0.0  0.0
```

The rest come out a week later, 8 days after a case on the Wednesday and 7 after one on the Thursday.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 8);

julia> delay = released_on([0.5, 0.3, 0.2], Thursday; days);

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
           Convolution([0.5, 0.3, 0.2])(cases), ends);

julia> totals ≈ Convolution(released_on([0.5, 0.3, 0.2], Thursday; days))(cases)[ends]
true
```

# See also
- [`weekday_effect`](@ref): fewer reports on some days, and not none.
- [`changed_on`](@ref): another delay from a date.
- `Convolution(delay)(cases)`: the reports to expect on each day.
"""
function released_on(
        delay, open; days = _days(delay), max_delay = nothing
    )
    p = _chances(delay, days, max_delay)
    # Positions of dates count from the first day.
    last_report = length(days) + size(p, 1) - 1
    releases = _releases(open, first(days), last_report)
    opened = _opened(releases)
    rows = maximum(eachindex(days)) do t
        return _last_release(releases, t + size(p, 1) - 1) - t + 1
    end
    return _delay_by_day(
        days, _all_published(p, opened, max(rows, 1), length(days))
    )
end

# A plain loop in a function of its own, as Enzyme takes twice as long to go
# back through a comprehension.
function _all_published(p, opened, rows, n)
    T = typeof(zero(eltype(p)) + zero(eltype(p)))
    chances = Matrix{T}(undef, rows, n)
    for t in 1:n, d in 1:rows
        chances[d, t] = _published(p, opened, d, t)
    end
    return chances
end

@doc raw"""
The chance that a case on day `t` is published `d - 1` days later: that of a report on any date since the release before.
"""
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

@doc raw"""
The position of each open day a report can come out on.
"""
function _releases(open::Integer, first_day, last_report)
    1 <= open <= 7 || throw(
        ArgumentError(
            "a day of the week runs from 1, Monday, to 7, Sunday; got " *
                "$open"
        )
    )
    first_release = 1 + mod(open - dayofweek(first_day), 7)
    return first_release:7:(last_report + 6)
end
function _releases(open::AbstractVector{Date}, first_day, last_report)
    issorted(open; lt = <=) || throw(
        ArgumentError("give the open dates in order, each date once")
    )
    positions = [(date - first_day).value + 1 for date in open]
    releases = filter(>=(1), positions)
    isempty(releases) && throw(
        ArgumentError(
            "none of the open dates is on or after the first day, " *
                "$first_day, so nothing comes out"
        )
    )
    return releases
end
function _releases(open, first_day, last_report)
    throw(
        ArgumentError(
            "the open days are a day of the week, such as Thursday from " *
                "Dates, or a vector of dates; got $(repr(open))"
        )
    )
end

@doc raw"""
For each position, the first report date its release publishes, and zero where there is no release.
"""
function _opened(releases)
    opened = zeros(Int, last(releases))
    from = 1
    for release in releases
        opened[release] = from
        from = release + 1
    end
    return opened
end

@doc raw"""
The release that publishes a report made at position `s`, or the last one.
"""
function _last_release(releases, s)
    i = searchsortedfirst(releases, s)
    return releases[min(i, length(releases))]
end
