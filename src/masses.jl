# The share of events reported on each day after the event, day 0 first. The
# days up to the longest delay hold all of the delay, so what lies past it,
# which `delay_lags` keeps small, is shared over them. A delay that may never
# be reported keeps its own total.
function _masses(delay, max_delay)
    p = delay_masses(delay, _lags(delay, max_delay))
    held = sum(p)
    held > 0 || throw(
        ArgumentError("no event with the delay $(repr(delay)) is reported")
    )
    return p .* (occurrence_probability(delay) / held)
end
function _masses(p::AbstractVector{<:Real}, max_delay)
    max_delay === nothing || max_delay == length(p) - 1 || throw(
        ArgumentError(
            "the delay given as a vector runs to $(length(p) - 1) days, so " *
                "leave out `max_delay = $max_delay`"
        )
    )
    all(>=(0), p) && isapprox(sum(p), 1; atol = 1.0e-6) || throw(
        ArgumentError(
            "a delay given as a vector holds the chance of a report on each " *
                "day, day 0 first, and sums to 1; got a sum of $(sum(p))"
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
