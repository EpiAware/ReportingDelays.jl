@doc raw"""
Change how likely an event is to be reported on each date, such as fewer reports on a public holiday.

The effects act on the hazard of the delay, which is the chance that an event not reported yet is reported on a given day.
With ``h_d`` the hazard ``d`` days after the event and ``\beta_s`` the effect of date ``s``, an event on day ``t`` has

```math
\operatorname{logit}(h^{*}_{t,d}) = \operatorname{logit}(h_d) + \beta_{t+d}.
```

A negative effect puts reports off to later days, a positive one brings them forward, and zero changes nothing.
An effect of `-Inf` stops reports on that date.
The same number of events is reported in the end, as those still to be reported on the last day of the delay are reported then.
Events that are never reported stay that way.
This is the model of [epinowcast](https://package.epinowcast.org/), worked out by `ModifiedDistributions.apply_hazard_effects`.

An event and its report are taken to be known to the day, with the event equally likely at any time in its day.
A report on the day of the event has a delay of 0.

# Arguments
- `delay`: the delay before the effects: a distribution in days, a vector of the chance of a report on each day from day 0, or the result of another effect.
  A vector sums to less than one when some events are never reported.
- `effects`: a function that takes a date and returns its effect, or a vector with an effect for each date, from the first of `days` to the longest delay after the last one.

# Keyword Arguments
- `days`: the dates of the events, every day in order.
  A delay that already has effects keeps its own.
- `max_delay`: the longest delay in days.
  It is an error if it leaves out more than 0.1% of the delay; what it does leave out is lost, so those events are not reported.
  By default it is the longest the distribution allows, or the day by which 99.9% of events are reported.
  Give it when the parameters of the delay are estimated, so that the number of days does not change with them.

# Returns
A [`ReportingDelays.DelayByDay`](@ref).

# Examples

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 12, 23):Day(1):Date(2026, 12, 26);

julia> christmas(date) = date == Date(2026, 12, 25) ? -Inf : 0.0;

julia> delay = report_date_effect([0.5, 0.3, 0.2], christmas; days);

julia> delay.chances
3×4 Matrix{Float64}:
 0.5  0.5  0.0  0.5
 0.3  0.0  0.6  0.3
 0.2  0.5  0.4  0.2
```

# See also
- [`weekday_effect`](@ref): the same effect every week.
- [`expected`](@ref): the reports expected on each day.
"""
function report_date_effect(delay, effects; days, max_delay = nothing)
    p = _masses(delay, max_delay)
    chances = _with_effects(p, effects, _check_days(days))
    return DelayByDay(report_date_effect, (delay, effects), days, chances)
end
function report_date_effect(delay::DelayByDay, effects; days = delay.days)
    _check_same_days(delay, days)
    chances = _with_effects(delay.chances, effects, delay.days)
    return DelayByDay(report_date_effect, (delay, effects), delay.days, chances)
end

@doc raw"""
Change how likely an event is to be reported on each day of the week, such as fewer reports at weekends.

This is [`report_date_effect`](@ref) with an effect that repeats every week, on the same scale: each effect is added to the logit of the chance that an event not reported yet is reported on that day.

# Arguments
- `delay`: the delay before the effects, as [`report_date_effect`](@ref) takes it.
- `effects`: seven effects, Monday first.

# Keyword Arguments
- `days`, `max_delay`: as for [`report_date_effect`](@ref).

# Returns
A [`ReportingDelays.DelayByDay`](@ref).

# Examples

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 9):Day(1):Date(2026, 1, 11);  # Friday to Sunday

julia> delay = weekday_effect([0.5, 0.3, 0.2], [0, 0, 0, 0, 0, -1, -1]; days)
weekday_effect([0.5, 0.3, 0.2], [0, 0, 0, 0, 0, -1, -1]; days = 2026-01-09:Day(1):2026-01-11)

julia> round.(delay.chances; digits = 2)
3×3 Matrix{Float64}:
 0.5   0.27  0.27
 0.18  0.26  0.44
 0.32  0.47  0.29
```

# See also
- [`report_date_effect`](@ref): an effect for each date.
- [`expected`](@ref): the reports expected on each day.
"""
function weekday_effect(
        delay, effects::AbstractVector{<:Real}; days, max_delay = nothing
    )
    p = _masses(delay, max_delay)
    chances = _with_week(p, effects, _check_days(days))
    return DelayByDay(weekday_effect, (delay, effects), days, chances)
end
function weekday_effect(
        delay::DelayByDay, effects::AbstractVector{<:Real}; days = delay.days
    )
    _check_same_days(delay, days)
    chances = _with_week(delay.chances, effects, delay.days)
    return DelayByDay(weekday_effect, (delay, effects), delay.days, chances)
end

function _with_week(p, effects, days)
    length(effects) == 7 || throw(
        ArgumentError(
            "`weekday_effect` takes seven effects, Monday first; got " *
                "$(length(effects))"
        )
    )
    dates = _report_dates(p, days)
    return _with_effects(p, [effects[dayofweek(s)] for s in dates], days)
end

function _check_same_days(delay::DelayByDay, days)
    days == delay.days || throw(
        ArgumentError(
            "this delay is for events from $(first(delay.days)) to " *
                "$(last(delay.days)), so leave out `days`"
        )
    )
    return nothing
end

# Every date an event on one of `days` can be reported on.
function _report_dates(p, days)
    return first(days):Day(1):(last(days) + Day(size(p, 1) - 1))
end

function _with_effects(p, effects::Function, days)
    return _with_effects(p, map(effects, _report_dates(p, days)), days)
end
function _with_effects(p, effects, days)
    throw(
        ArgumentError(
            "the effects are a function of the date or a vector with a " *
                "number for each date; got $(repr(effects))"
        )
    )
end
function _with_effects(p, effects::AbstractVector{<:Real}, days)
    dates = _report_dates(p, days)
    length(effects) == length(dates) || throw(
        DimensionMismatch(
            "a report can fall on any of the $(length(dates)) dates from " *
                "$(first(dates)) to $(last(dates)), so give an effect for " *
                "each; got $(length(effects))"
        )
    )
    # The report `d - 1` days after day `t` falls on date `t + d - 1`.
    on_date = [effects[t + d - 1] for d in axes(p, 1), t in eachindex(days)]
    return _hazard_effects(p, on_date)
end

# The effects on a delay every day shares, and on one for each day.
# `apply_hazard_effects` reads a delay as reported in full, so the share that is
# reported is taken out and put back.
function _hazard_effects(p::AbstractVector, effects::AbstractMatrix)
    held = sum(p)
    held > 0 || throw(
        ArgumentError(
            "no event with this delay is reported, so an effect has nothing " *
                "to change"
        )
    )
    return held .* apply_hazard_effects(p ./ held, effects)
end
function _hazard_effects(p::AbstractMatrix, effects::AbstractMatrix)
    return mapreduce(hcat, axes(p, 2)) do t
        column = p[:, t]
        held = sum(column)
        # With no mass left the shape of the delay is gone, and a derivative in
        # the share reported would be wrong.
        held > 0 || throw(
            ArgumentError(
                "no event on day $t is reported, so an effect has nothing " *
                    "to change; add the effects before the share reported"
            )
        )
        held .* apply_hazard_effects(column ./ held, effects[:, t])
    end
end
