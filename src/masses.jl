# The chance of a report on each day after the event, day 0 first. What lies
# past the longest delay is left out and not made up for elsewhere, and
# `delay_lags` keeps it small.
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
    all(>=(0), p) && sum(p) <= 1 + 1.0e-6 || throw(
        ArgumentError(
            "a delay given as a vector holds the chance of a report on each " *
                "day, day 0 first, and sums to at most 1; got a sum of " *
                "$(sum(p))"
        )
    )
    return p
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
