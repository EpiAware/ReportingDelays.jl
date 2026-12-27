@doc raw"""
A reporting delay that depends on the day of the event.

Column ``t`` of `chances` is the delay of events on `days[t]`, with the chance of a report ``d`` days later in row ``d + 1``.
It is the matrix `ModifiedDistributions.apply_hazard_effects` returns, and `Convolution(delay)` hands the same matrix to ComposableRecurrences as `TimeVarying(delay.chances, Primary())`.

Build one with [`report_date_effect`](@ref), [`weekday_effect`](@ref) or [`changed_on`](@ref), and use it with [`expected`](@ref).
It prints as the call that built it, which it keeps in `builder` and `args`.

`DelayByDay(days, chances)` makes one from your own matrix, for a pattern this package does not have.
A column may sum to less than one, when some events are never reported.
"""
struct DelayByDay{
        F, A <: Tuple, V <: AbstractVector{Date}, M <: AbstractMatrix{<:Real},
    }
    "The function that built the delay, or `nothing` for a matrix."
    builder::F
    "What that function was given: the delay it started from and the effects."
    args::A
    "The days of the events, one after the other."
    days::V
    "The chance of a report, delay × day of the event, delay 0 first."
    chances::M
end

function DelayByDay(
        days::AbstractVector{Date}, chances::AbstractMatrix{<:Real}
    )
    _check_days(days)
    size(chances, 2) == length(days) || throw(
        DimensionMismatch(
            "`chances` has a column for each day; got $(size(chances, 2)) " *
                "columns for $(length(days)) days"
        )
    )
    all(>=(0), chances) &&
        all(<=(1 + 1.0e-6), sum(chances; dims = 1)) || throw(
        ArgumentError(
            "each column of `chances` holds the chance of a report on each " *
                "day, day 0 first, and sums to at most 1"
        )
    )
    return DelayByDay(nothing, (), days, chances)
end

function Base.show(io::IO, d::DelayByDay{Nothing})
    rows, columns = size(d.chances)
    print(io, "DelayByDay(", first(d.days), ":Day(1):", last(d.days))
    print(io, ", <", rows, "×", columns, " chances>)")
    return nothing
end
function Base.show(io::IO, d::DelayByDay)
    print(io, nameof(d.builder), "(")
    for (i, a) in enumerate(d.args)
        i == 1 || print(io, ", ")
        _show_arg(io, a)
    end
    print(io, "; days = ", first(d.days), ":Day(1):", last(d.days), ")")
    return nothing
end

_show_arg(io, a) = show(io, a)
function _show_arg(io, a::Pair{Date})
    print(io, first(a))
    print(io, " => ")
    return _show_arg(io, last(a))
end
function _show_arg(io, f::Function)
    name = string(nameof(f))
    return print(io, startswith(name, '#') ? "<function>" : name)
end
# A number for each date is too long for one line.
function _show_arg(io, a::AbstractVector{<:Real})
    length(a) > 7 && return print(io, "<", length(a), " numbers>")
    print(io, "[")
    join(io, a, ", ")
    print(io, "]")
    return nothing
end

@doc raw"""
The ComposableRecurrences operator that spreads events on each day over the days they are reported on.
[`expected`](@ref) runs it; use it for the operator's other inputs, such as a `gain`.
"""
function Convolution(d::DelayByDay)
    return Convolution(TimeVarying(d.chances, Primary()))
end

function _check_days(days::AbstractVector{Date})
    isempty(days) && throw(ArgumentError("`days` holds no days"))
    all(t -> days[t + 1] - days[t] == Day(1), 1:(length(days) - 1)) || throw(
        ArgumentError("`days` holds every day in order, with none left out")
    )
    return days
end
function _check_days(days)
    throw(
        ArgumentError(
            "`days` holds the dates of the events, such as " *
                "Date(2026, 1, 5):Day(1):Date(2026, 2, 1); got $days"
        )
    )
end
