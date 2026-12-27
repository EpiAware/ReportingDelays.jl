@doc raw"""
A reporting delay that depends on the day of the case.

Column ``t`` of `chances` is the delay of cases on `days[t]`, with the chance of a report ``d`` days later in row ``d + 1``.
It is the matrix `ModifiedDistributions.apply_hazard_effects` returns, and `Convolution(delay)` hands the same matrix to ComposableRecurrences as `TimeVarying(delay.chances, Primary())`.

[`report_date_effect`](@ref), [`weekday_effect`](@ref), [`changed_on`](@ref) and [`weekly_batch`](@ref) build one, and take one to add another pattern.
Use it with [`expected`](@ref), or [`delay_on`](@ref) for the delay of one day.
Build one yourself for a pattern this package does not have.

# Arguments
- `days`: the dates of the cases, every day in order.
- `chances`: a column for each day and a row for each delay, from a delay of 0.
  A column sums to at most one, and to less when some cases are never reported.

# Examples

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 7);

julia> ReportingDelays.DelayByDay(days, [0.5 0.5 0.2; 0.5 0.5 0.8])
DelayByDay: 0 to 1 days, for cases from 2026-01-05 to 2026-01-07
```
"""
struct DelayByDay{V <: AbstractVector{Date}, M <: AbstractMatrix{<:Real}}
    "The dates of the cases, one after the other."
    days::V
    "The chance of a report, delay × day of the case, delay 0 first."
    chances::M

    function DelayByDay(
            days::V, chances::M
        ) where {V <: AbstractVector{Date}, M <: AbstractMatrix{<:Real}}
        _check_days(days)
        size(chances, 2) == length(days) || throw(
            DimensionMismatch(
                "`chances` has a column for each day; got " *
                    "$(size(chances, 2)) columns for $(length(days)) days"
            )
        )
        all(>=(0), chances) &&
            all(<=(1 + 1.0e-6), sum(chances; dims = 1)) || throw(
            ArgumentError(
                "each column of `chances` holds the chance of a report on " *
                    "each day, day 0 first, and sums to at most 1"
            )
        )
        return new{V, M}(days, chances)
    end

    # For chances worked out here from checked ones.
    global function _delay_by_day(days::V, chances::M) where {V, M}
        return new{V, M}(days, chances)
    end
end

function Base.show(io::IO, d::DelayByDay)
    return print(
        io, "DelayByDay: 0 to ", size(d.chances, 1) - 1,
        " days, for cases from ", first(d.days), " to ", last(d.days)
    )
end

@doc raw"""
The ComposableRecurrences operator that spreads the cases on each day over the days they are reported on.
[`expected`](@ref) runs it; use it for the operator's other inputs, such as a `gain`.
"""
Convolution(d::DelayByDay) = _operator(d.chances)
_operator(p::AbstractVector) = Convolution(p)
_operator(p::AbstractMatrix) = Convolution(TimeVarying(p, Primary()))

@doc raw"""
The delay of cases on one date, as a distribution over 0, 1, 2, ... days.

A case may never be reported, so this is ModifiedDistributions' `thin` of the delay of the cases that are, by the share that are.
Its chances are those in the column for `date` and sum to that share, and `rand` gives `missing` for a case that is never reported.

Everyone in a line list of reports has been reported, so use the delay given that, which is `get_dist(delay_on(delay, date))` with `get_dist` from ModifiedDistributions.
Where only the reports up to some date are listed, truncate that delay at the days there have been.

# Arguments
- `delay`: a delay by day, such as from [`weekday_effect`](@ref).
- `date`: one of its days.

# Examples

A case on a Friday, with fewer reports at weekends and one case in five never reported.

```jldoctest
julia> using ReportingDelays, Dates, Distributions, ModifiedDistributions

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 11);

julia> delay = weekday_effect([0.4, 0.24, 0.16], [0, 0, 0, 0, 0, -1, -1]; days);

julia> friday = delay_on(delay, Date(2026, 1, 9));

julia> round.(pdf.(friday, 0:2); digits = 3)
3-element Vector{Float64}:
 0.4
 0.142
 0.258
```

The same delay for a case that was reported.

```jldoctest
julia> using ReportingDelays, Dates, Distributions, ModifiedDistributions

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 11);

julia> delay = weekday_effect([0.4, 0.24, 0.16], [0, 0, 0, 0, 0, -1, -1]; days);

julia> reported = get_dist(delay_on(delay, Date(2026, 1, 9)));

julia> round.(pdf.(reported, 0:2); digits = 3)
3-element Vector{Float64}:
 0.5
 0.178
 0.322
```

# See also
- [`expected`](@ref): the reports from the cases on every day.
"""
function delay_on(delay::DelayByDay, date::Date)
    t = (date - first(delay.days)).value + 1
    t in eachindex(delay.days) || throw(
        ArgumentError(
            "this delay is for cases from $(first(delay.days)) to " *
                "$(last(delay.days)); got $date"
        )
    )
    p = delay.chances[:, t]
    held = sum(p)
    held > 0 || throw(ArgumentError("no case on $date is reported"))
    law = DiscreteNonParametric(
        0:(length(p) - 1), p ./ held; check_args = false
    )
    # Thinned whatever the share is, so that the type does not depend on it.
    # Rounding can take the share just past one.
    return thin(law, min(held, one(held)))
end

function _check_days(days::AbstractVector{Date})
    isempty(days) && throw(ArgumentError("`days` holds no days"))
    all(t -> days[t + 1] - days[t] == Day(1), 1:(length(days) - 1)) || throw(
        ArgumentError("`days` holds every day in order, with none left out")
    )
    return nothing
end
function _check_days(days)
    throw(
        ArgumentError(
            "`days` holds the dates of the cases, such as " *
                "Date(2026, 1, 5):Day(1):Date(2026, 2, 1); got $days"
        )
    )
end

_check_same_days(delay, days) = nothing
function _check_same_days(delay::DelayByDay, days)
    days == delay.days || throw(
        ArgumentError(
            "this delay is for cases from $(first(delay.days)) to " *
                "$(last(delay.days)), so leave out `days`"
        )
    )
    return nothing
end
