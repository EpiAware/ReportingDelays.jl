@doc raw"""
Use one delay for events before a date and another from that date on, such as when testing got faster.

The change goes by the date of the event, not of the report.
An event the day before the change keeps the old delay, even if it is reported after the change.
For a change in how likely reports are on given dates, whenever the event was, use [`report_date_effect`](@ref).

For expected reports alone this is ComposableRecurrences' `TimeVarying` with change points; here the change is given by its date, and effects can be added to the result.

# Arguments
- `before`: the delay before the first change, as [`report_date_effect`](@ref) takes it, or the result of an effect for the same `days`.
- `changes`: one or more `date => delay` pairs in date order, each delay used for events from its date until the next.

# Keyword Arguments
- `days`: the dates of the events, every day in order.
- `max_delay`: the longest delay in days, as for [`report_date_effect`](@ref), used for every delay given as a distribution.
  By default each has its own.

# Returns
A [`ReportingDelays.DelayByDay`](@ref), as long as the longest of the delays.

# Examples

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 8);

julia> delay = changed_on([0.2, 0.5, 0.3], Date(2026, 1, 7) => [0.6, 0.4]; days);

julia> delay.chances
3×4 Matrix{Float64}:
 0.2  0.2  0.6  0.6
 0.5  0.5  0.4  0.4
 0.3  0.3  0.0  0.0
```

# See also
- [`weekday_effect`](@ref), [`report_date_effect`](@ref): effects to add to the result.
- [`expected`](@ref): the reports expected on each day.
"""
function changed_on(
        before, change::Pair{Date}, changes::Pair{Date}...;
        days, max_delay = nothing
    )
    _check_days(days)
    all_changes = (change, changes...)
    dates = map(first, all_changes)
    issorted(dates; lt = <=) || throw(
        ArgumentError(
            "give the changes in date order, each date once; got " *
                join(dates, ", ")
        )
    )
    ps = map((before, map(last, all_changes)...)) do delay
        _changing_masses(delay, max_delay, days)
    end
    rows = maximum(p -> size(p, 1), ps)
    # The days each delay is for: from its own date until the next.
    starts = (first(days), dates...)
    stops = (map(date -> date - Day(1), dates)..., last(days))
    blocks = map(ps, starts, stops) do p, start, stop
        columns = findall(day -> start <= day <= stop, days)
        [_chance(p, d, t) for d in 1:rows, t in columns]
    end
    chances = hcat(blocks...)
    return DelayByDay(changed_on, (before, all_changes...), days, chances)
end

function changed_on(before, changes...; days, max_delay = nothing)
    throw(
        ArgumentError(
            "give each change as `date => delay`, such as " *
                "`Date(2026, 1, 12) => LogNormal(0.7, 0.5)`"
        )
    )
end

_changing_masses(delay, max_delay, days) = _masses(delay, max_delay)
# A vector has its own length.
_changing_masses(p::AbstractVector, max_delay, days) = _masses(p, nothing)
function _changing_masses(delay::DelayByDay, max_delay, days)
    _check_same_days(delay, days)
    return delay.chances
end

# The chance of a report in row `d` for the event on day `t`, zero past the end
# of a delay shorter than the others.
_chance(p, d, t) = d <= size(p, 1) ? _at(p, d, t) : zero(eltype(p))
_at(p::AbstractVector, d, t) = p[d]
_at(p::AbstractMatrix, d, t) = p[d, t]
