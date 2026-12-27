@doc raw"""
The number of reports expected on each day, from the number of events on each day,

```math
\operatorname{E}[y_t] = \sum_{d = 0}^{\min(D, t - 1)} p_{t - d, d}\, x_{t - d},
```

with ``x_t`` the events on day ``t``, ``p_{t,d}`` the chance that an event on day ``t`` is reported ``d`` days later and ``D`` the longest delay.

The result covers the same days as `cases`.
Events before the first day are not counted, so the first ``D`` days are too low if there were any.
Reports after the last day are left out.

This is what ComposableRecurrences' `Convolution` gives for the same delay, whose keywords cover a history of earlier events.

# Arguments
- `delay`: a delay for each day from [`report_date_effect`](@ref), [`weekday_effect`](@ref), [`changed_on`](@ref) or [`weekly_batch`](@ref), a distribution in days, or a vector of the chance of a report on each day from day 0.
- `cases`: the number of events on each day, one for each of the delay's `days`.

# Keyword Arguments
- `max_delay`: the longest delay in days, as for [`report_date_effect`](@ref).
  A delay for each day has its own.

# Examples

```jldoctest
julia> using ReportingDelays

julia> expected([0.5, 0.3, 0.2], [100, 100, 100, 0])
4-element Vector{Float64}:
  50.0
  80.0
 100.0
  50.0
```
"""
function expected(delay, cases::AbstractVector{<:Real}; max_delay = nothing)
    return Convolution(_masses(delay, max_delay))(cases)
end
function expected(delay::DelayByDay, cases::AbstractVector{<:Real})
    length(cases) == length(delay.days) || throw(
        DimensionMismatch(
            "this delay is for the $(length(delay.days)) days from " *
                "$(first(delay.days)) to $(last(delay.days)); got " *
                "$(length(cases)) days of cases"
        )
    )
    return Convolution(delay)(cases)
end
