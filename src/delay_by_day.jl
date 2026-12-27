@doc raw"""
A reporting delay that depends on the day of the event.

Column ``t`` of `chances` is the delay of events on `days[t]`, with the chance of a report ``d`` days later in row ``d + 1``.
It is the matrix `ModifiedDistributions.apply_hazard_effects` returns, and `Convolution(delay)` hands the same matrix to ComposableRecurrences as `TimeVarying(delay.chances, Primary())`.

Build one with [`report_date_effect`](@ref), [`weekday_effect`](@ref), [`changed_on`](@ref) or [`weekly_batch`](@ref), and use it with [`expected`](@ref).
It prints as the call that built it, which it keeps in `builder` and `args`.

`DelayByDay(days, chances)` makes one from your own matrix, for a pattern this package does not have.
A column may sum to less than one, when some events are never reported.
"""
struct DelayByDay{
        F, A <: Tuple, V <: AbstractVector{Date}, M <: AbstractMatrix{<:Real},
    }
    "The function that built the delay, or `nothing` for a matrix."
    builder::F
    "What that function was given, with a named tuple for its keywords."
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
    for (i, a) in enumerate(filter(a -> !(a isa NamedTuple), d.args))
        i == 1 || print(io, ", ")
        _show_arg(io, a)
    end
    print(io, "; ")
    for keywords in filter(a -> a isa NamedTuple, d.args)
        for (name, value) in pairs(keywords)
            print(io, name, " = ")
            _show_arg(io, value)
            print(io, ", ")
        end
    end
    print(io, "days = ", first(d.days), ":Day(1):", last(d.days), ")")
    return nothing
end

_show_arg(io, a) = show(io, a)
_show_arg(io, a::Symbol) = print(io, a)
function _show_arg(io, a::Pair{Date})
    print(io, first(a))
    print(io, " => ")
    return _show_arg(io, last(a))
end
function _show_arg(io, f::Function)
    name = string(nameof(f))
    return print(io, startswith(name, '#') ? "<function>" : name)
end
function _show_arg(io, dates::AbstractVector{Date})
    length(dates) > 3 && return print(io, "<", length(dates), " dates>")
    return print(io, "[", join(dates, ", "), "]")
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

function _check_same_days(delay::DelayByDay, days)
    days == delay.days || throw(
        ArgumentError(
            "this delay is for events from $(first(delay.days)) to " *
                "$(last(delay.days)), so leave out `days`"
        )
    )
    return nothing
end

# The chances of a delay the days share, or of one that has its own for each.
_day_masses(delay, max_delay, days) = _masses(delay, max_delay)
# A vector has its own length.
_day_masses(p::AbstractVector, max_delay, days) = _masses(p, nothing)
function _day_masses(delay::DelayByDay, max_delay, days)
    _check_same_days(delay, days)
    return delay.chances
end

# The chance of a report in row `d` for the event on day `t`, zero past the end
# of a delay shorter than the others.
_chance(p, d, t) = d <= size(p, 1) ? _at(p, d, t) : zero(eltype(p))
_at(p::AbstractVector, d, t) = p[d]
_at(p::AbstractMatrix, d, t) = p[d, t]
