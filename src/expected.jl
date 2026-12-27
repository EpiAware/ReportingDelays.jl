@doc raw"""
The number of reports expected on each day, from the number of cases on each day,

```math
\operatorname{E}[y_t] = \sum_{d = 0}^{D} p_{t - d, d}\, x_{t - d},
```

with ``x_t`` the cases on day ``t``, ``p_{t,d}`` the chance that a case on day ``t`` is reported ``d`` days later and ``D`` the longest delay.

The result covers the same days as `cases`, and reports after the last day are left out.
Cases before the first day also lead to reports, so without `history` the first ``D`` days are too low, and the first can be close to zero.

This is what ComposableRecurrences' `Convolution` gives for the same delay.

# Arguments
- `delay`: a delay by day, such as from [`weekday_effect`](@ref), a distribution in days, or a vector of the chance of a report on each day from day 0.
- `cases`: the number of cases on each day, or a matrix with a row for each group, such as an age or a region, and a column for each day.

# Keyword Arguments
- `history`: the cases on the days before the first one, oldest first, in the form of `cases`.
  Give at least the longest delay.
  A delay by day has a delay for each of these days too, so build it with `days` that start with the history.
- `max_delay`: the longest delay in days, as for [`report_date_effect`](@ref).

# Examples

With 100 cases a day, reports take two days to reach 100 a day, or start there when the cases before are given.

```jldoctest
julia> using ReportingDelays

julia> expected([0.5, 0.3, 0.2], [100, 100, 100, 0])
4-element Vector{Float64}:
  50.0
  80.0
 100.0
  50.0

julia> expected([0.5, 0.3, 0.2], [100, 100, 100, 0]; history = [100, 100])
4-element Vector{Float64}:
 100.0
 100.0
 100.0
  50.0
```

# See also
- [`delay_on`](@ref): the delay of the cases on one day.
"""
function expected(
        delay, cases::AbstractVecOrMat{<:Real};
        history = nothing, max_delay = nothing
    )
    earlier = _number_of_days(history)
    _check_covered(delay, earlier, _number_of_days(cases))
    operator = _operator(_masses(delay, max_delay))
    return operator(_joined(history, cases); start = earlier + 1)
end

# Days are the last dimension, after any groups.
_number_of_days(::Nothing) = 0
_number_of_days(cases) = size(cases, ndims(cases))

_joined(::Nothing, cases) = cases
_joined(history::AbstractVector, cases::AbstractVector) = vcat(history, cases)
_joined(history::AbstractMatrix, cases::AbstractMatrix) = hcat(history, cases)
function _joined(history, cases)
    throw(
        ArgumentError(
            "`history` has the form of `cases`: a vector for one series, or " *
                "a matrix with a row for each group"
        )
    )
end

_check_covered(delay, earlier, later) = nothing
function _check_covered(delay::DelayByDay, earlier, later)
    earlier + later == length(delay.days) || throw(
        DimensionMismatch(
            "this delay is for the $(length(delay.days)) days from " *
                "$(first(delay.days)) to $(last(delay.days)); got " *
                "$later days of cases" *
                (earlier == 0 ? "" : " and $earlier of history")
        )
    )
    return nothing
end
