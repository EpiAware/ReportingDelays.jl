@doc raw"""
The chance of a report on each day after the case, day 0 first.
What lies past the longest delay is left out and not made up for elsewhere, and `delay_lags` keeps it small.
"""
function _masses(delay, max_delay)
    return delay_masses(delay, _lags(delay, max_delay))
end
function _masses(p::AbstractVector{<:Real}, max_delay)
    max_delay === nothing || max_delay == length(p) - 1 || throw(
        ArgumentError(
            "the delay given as a vector runs to $(length(p) - 1) days, so " *
                "leave out `max_delay = $max_delay`"
        )
    )
    _are_chances(p) || throw(
        ArgumentError(
            "a delay given as a vector holds the chance of a report on each " *
                "day, day 0 first, and sums to at most 1; got a sum of " *
                "$(sum(p))"
        )
    )
    # A copy, as strict Enzyme rejects a vector from outside the model next to
    # what is fitted.
    return copy(p)
end
@doc raw"""
Whether `p` holds chances: none below zero, and a sum of at most one.
They are checked by value, as a ForwardDiff number that equals a limit is compared by its derivative.
"""
function _are_chances(p)
    return all(x -> primal(x) >= 0, p) && primal(sum(p)) <= 1 + 1.0e-6
end
function _masses(delay::DelayByDay, max_delay)
    max_delay === nothing || throw(
        ArgumentError(
            "this delay already has its longest, " *
                "$(size(delay.chances, 1) - 1) days, so leave out `max_delay`"
        )
    )
    return delay.chances
end

@doc raw"""
The dates of the cases: a delay by day has its own.
"""
_days(delay::DelayByDay) = delay.days
function _days(delay)
    throw(
        ArgumentError(
            "give the dates of the cases, such as " *
                "`days = Date(2026, 1, 5):Day(1):Date(2026, 2, 1)`"
        )
    )
end

@doc raw"""
The chances of a delay for cases on `days`: a vector where the days share a delay, and a column for each day where they do not.
"""
function _chances(delay, days, max_delay)
    _check_days(days)
    _check_same_days(delay, days)
    return _masses(delay, max_delay)
end

_lags(delay, ::Nothing) = delay_lags(delay)
function _lags(delay, max_delay::Integer)
    max_delay >= 0 || throw(
        ArgumentError("`max_delay` is a number of days from 0; got $max_delay")
    )
    return delay_lags(delay; max_delay)
end
function _lags(delay, max_delay)
    throw(
        ArgumentError(
            "`max_delay` is a whole number of days, such as 30; got $max_delay"
        )
    )
end
