@doc raw"""
Say that only a share of cases are ever reported, for a delay that depends on the day of the case.

It is ModifiedDistributions' `thin`, which does the same for a distribution, with a share for every day or one for each.
A case on day ``t`` is reported after ``d`` days with the chance ``s_t\, p_{t,d}``, where ``s_t`` is the share and ``p_{t,d}`` the chance in `delay`.

The share goes by the day of the case.
For one that goes by the day of the report, such as a laboratory that can only do so many tests, use the `gain` of [`Convolution`](@ref).

Effects on when cases are reported do not change the share, so the order does not matter, unless the share is zero on some day.
Effects have nothing to act on then, so give them first.

# Arguments
- `delay`: a delay by day, such as from [`weekday_effect`](@ref).
- `share`: the share of cases ever reported, from 0 to 1, or a vector with one for each of the delay's days.
  It multiplies the share the delay already has.

# Returns
A [`ReportingDelays.DelayByDay`](@ref).

# Examples

Six in ten cases are reported, and from the third day on nine in ten.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 9):Day(1):Date(2026, 1, 12);  # from a Friday

julia> delay = weekday_effect([0.5, 0.3, 0.2], [0, 0, 0, 0, 0, -1, -1]; days);

julia> some = thin(delay, [0.6, 0.6, 0.9, 0.9]);

julia> sum(some.chances; dims = 1)
1×4 Matrix{Float64}:
 0.6  0.6  0.9  0.9
```

# See also
- [`delay_on`](@ref): the delay of one day, with the same share.
"""
function thin(delay::DelayByDay, share::Real)
    _check_share(share)
    return _delay_by_day(delay.days, share .* delay.chances)
end
function thin(delay::DelayByDay, share::AbstractVector{<:Real})
    length(share) == length(delay.days) || throw(
        DimensionMismatch(
            "give one share, or one for each of the $(length(delay.days)) " *
                "days from $(first(delay.days)) to $(last(delay.days)); got " *
                "$(length(share))"
        )
    )
    foreach(_check_share, share)
    return _delay_by_day(delay.days, delay.chances .* permutedims(share))
end
function thin(delay::DelayByDay, share)
    throw(
        ArgumentError(
            "the share is a number from 0 to 1, or a vector with one for " *
                "each day; got $(repr(share))"
        )
    )
end
# Taken before the method for a function in ModifiedDistributions, where the
# function is of the delay and not of the date.
function thin(delay::DelayByDay, share::Function)
    throw(
        ArgumentError(
            "for a share that depends on the date, give a vector with one " *
                "for each day, such as `share.(delay.days)`"
        )
    )
end

function _check_share(share)
    # By value, as a share of exactly one can still have a derivative.
    0 <= primal(share) <= 1 || throw(
        ArgumentError("a share of cases is from 0 to 1; got $share")
    )
    return nothing
end
