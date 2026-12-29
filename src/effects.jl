@doc raw"""
Change how likely a case is to be reported on each date, such as fewer reports on a public holiday.

The effects act on the hazard of the delay, which is the chance that a case not reported yet is reported on a given day.
With ``h_d`` the hazard ``d`` days after the case and ``\beta_s`` the effect of date ``s``, a case on day ``t`` has

```math
\operatorname{logit}(h^{*}_{t,d}) = \operatorname{logit}(h_d) + \beta_{t+d}.
```

A negative effect puts reports off to later days, a positive one brings them forward, and zero changes nothing.
The same number of cases is reported in the end, and cases that are never reported stay that way.

An effect of `-Inf` closes a date.
Write it as a plain number, as ReverseDiff can give a slope of `NaN` for one worked out as the logarithm of zero.
A closed date has no reports, and what it held is spread over all the later days that the delay covers, in proportion to what each of them holds.
To hold reports until the next open day instead, use [`released_on`](@ref).
On the last day the delay covers there is nowhere to put reports off to, so they are made then, closed or not.
A longer `max_delay`, or zeros at the end of a delay given as a vector, gives them somewhere to go.
This is the model of [epinowcast](https://package.epinowcast.org/), worked out by `ModifiedDistributions.apply_date_effects`.

A case and its report are taken to be known to the day, with the case equally likely at any time in its day.
A report on the day of the case has a delay of 0.

# Arguments
- `delay`: the delay before the effects: a distribution in days, a vector of the chance of a report on each day from day 0, or the result of another effect.
  A vector sums to less than one when some cases are never reported.
- `effects`: a function that takes a date and returns its effect, which can add several up, or a vector with an effect for each date, from the first of `days` to the longest delay after the last one, which [`report_dates`](@ref) gives.

# Keyword Arguments
- `days`: the dates of the cases, every day in order.
  A delay that already has effects keeps its own.
- `max_delay`: the longest delay in days.
  It is an error if it leaves out more than 0.1% of the delay; what it does leave out is lost, so those cases are not reported.
  By default it is the longest the distribution allows, or the day by which 99.9% of cases are reported.
  Give it when the parameters of the delay are estimated, so that the number of days does not change with them.
  A sampler can then try a delay that is too long for it, which stops the fit with this error.
  To avoid that, give the delay as `truncated(delay; upper = max_delay)`, which says that no delay is longer than this.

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

The first column is a case on 23 December, whose last day is the closed 25 December, so a fifth is still reported then.
With a zero at the end there is one more day, and that fifth is put off to it.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 12, 23):Day(1):Date(2026, 12, 26);

julia> christmas(date) = date == Date(2026, 12, 25) ? -Inf : 0.0;

julia> delay = report_date_effect([0.5, 0.3, 0.2, 0.0], christmas; days);

julia> round.(delay.chances; digits = 6)
4×4 Matrix{Float64}:
 0.5  0.5  0.0  0.5
 0.3  0.0  0.6  0.3
 0.0  0.5  0.4  0.2
 0.2  0.0  0.0  0.0
```

Effects on the same delay add up, so give them together where you can.
That is the same as adding one to the result of another, and quicker.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 12, 23):Day(1):Date(2026, 12, 26);

julia> christmas(date) = date == Date(2026, 12, 25) ? -Inf : 0.0;

julia> weekend = [0, 0, 0, 0, 0, -1, -1];

julia> both = report_date_effect([0.5, 0.3, 0.2],
           date -> weekend[dayofweek(date)] + christmas(date); days);

julia> weekly = weekday_effect([0.5, 0.3, 0.2], weekend; days);

julia> both.chances ≈ report_date_effect(weekly, christmas).chances
true
```

# See also
- [`weekday_effect`](@ref): the same effect every week.
- `Convolution(delay)(cases)`: the reports to expect on each day.
"""
function report_date_effect(
        delay, effects; days = _days(delay), max_delay = nothing
    )
    p = _chances(delay, days, max_delay)
    return _delay_by_day(days, _with_effects(p, effects, days))
end
function _with_effects(p, effects, days)
    _check_reported(p, days)
    return apply_date_effects(p, _by_date(effects, _report_dates(p, days)))
end

@doc raw"""
Change how likely a case is to be reported on each day of the week, such as fewer reports at weekends.

This is `report_date_effect(delay, date -> effects[dayofweek(date)]; days)`, on the same scale: each effect is added to the logit of the chance that a case not reported yet is reported on that day.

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
DelayByDay: 0 to 2 days, for cases from 2026-01-09 to 2026-01-11

julia> round.(delay.chances; digits = 2)
3×3 Matrix{Float64}:
 0.5   0.27  0.27
 0.18  0.26  0.44
 0.32  0.47  0.29
```

# See also
- [`report_date_effect`](@ref): an effect for each date.
- `Convolution(delay)(cases)`: the reports to expect on each day.
"""
function weekday_effect(
        delay, effects::AbstractVector{<:Real};
        days = _days(delay), max_delay = nothing
    )
    length(effects) == 7 || throw(
        ArgumentError(
            "`weekday_effect` takes seven effects, Monday first; got " *
                "$(length(effects))"
        )
    )
    # A copy, as for a delay given as a vector.
    week = copy(effects)
    p = _chances(delay, days, max_delay)
    return _delay_by_day(
        days, _with_week(p, date -> week[dayofweek(date)], days)
    )
end

@doc raw"""
The chances of a delay with an effect for each day of the week.
Where the days share a delay, it only differs by the day of the week, so the first seven days are worked out and repeated.
"""
function _with_week(p::AbstractVector, effect, days)
    first_week = first(days):Day(1):(first(days) + Day(6))
    chances = _with_effects(p, effect, first_week)
    return chances[:, [mod1(t, 7) for t in eachindex(days)]]
end
_with_week(p::AbstractMatrix, effect, days) = _with_effects(p, effect, days)

@doc raw"""
Every date a case on one of `days` can be reported on, from the first day to the longest delay after the last one.

Use it to give [`report_date_effect`](@ref) a number for each date, such as from a table or a formula.

# Arguments
- `delay`: the delay, as [`report_date_effect`](@ref) takes it.

# Keyword Arguments
- `days`, `max_delay`: as for [`report_date_effect`](@ref).

# Examples

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 11);

julia> dates = ReportingDelays.report_dates([0.5, 0.3, 0.2]; days);

julia> (first(dates), last(dates), length(dates))
(Date("2026-01-05"), Date("2026-01-13"), 9)
```

# See also
- [`report_date_effect`](@ref): the effects to give for these dates.
"""
function report_dates(delay; days = _days(delay), max_delay = nothing)
    return _report_dates(_chances(delay, days, max_delay), days)
end
function _report_dates(p, days)
    return first(days):Day(1):(last(days) + Day(size(p, 1) - 1))
end

@doc raw"""
Throw an error if no case on some day is reported, as with no chance left the shape of that day's delay is gone.
"""
function _check_reported(p, days)
    t = findfirst(t -> all(iszero ∘ primal, view(p, :, t)), axes(p, 2))
    t === nothing || throw(
        ArgumentError(
            "no case on $(days[t]) is reported, so an effect has nothing to " *
                "change; add the effects first, and the share reported " *
                "after, with `thin`"
        )
    )
    return nothing
end

_by_date(effects::Function, dates) = _settled(_one_type(map(effects, dates)))
# A function can give a fitted number on some dates and a plain one on others.
_one_type(x::Vector{T}) where {T} = isconcretetype(T) ? x : _promoted(x)
function _promoted(x)
    T = mapreduce(typeof, promote_type, x)
    return convert(Vector{T}, x)
end
function _by_date(effects::AbstractVector{<:Real}, dates)
    length(effects) == length(dates) || throw(
        DimensionMismatch(
            "give an effect for each of the $(length(dates)) dates of " *
                "`report_dates(delay; days)`, $(first(dates)) to " *
                "$(last(dates)); got $(length(effects))"
        )
    )
    # This makes a copy, as for a delay given as a vector.
    return _settled(effects)
end
@doc raw"""
The effects, with an infinite one taken as fixed.
The hazard is flat there, at zero or one, but a slope that came with the infinity is often `NaN` and would spread to the chances.
"""
_settled(effects) = map(_settle, effects)
# Plain numbers take a branch, as `forward_differentiated` is slow in Enzyme.
_settle(x::Union{AbstractFloat, Integer}) = _fixed_if_infinite(x)
_settle(x::Real) = forward_differentiated(_fixed_if_infinite, _Effect(x))
_fixed_if_infinite(effect) = _fixed_if_infinite(effect.value)
_fixed_if_infinite(x::Real) = isinf(primal(x)) ? oftype(x, primal(x)) : x

@doc raw"""
One effect, in a type of its own so that a compiled ReverseDiff tape looks at it again on every replay.
"""
struct _Effect{T <: Real}
    value::T
end
map_params(f::F, effect::_Effect) where {F} = _Effect(f(effect.value))

function _by_date(effects, dates)
    throw(
        ArgumentError(
            "the effects are a function of the date or a vector with a " *
                "number for each date; got $(repr(effects))"
        )
    )
end
