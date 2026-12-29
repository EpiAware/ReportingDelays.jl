@doc raw"""
Give the share of each day's cases that are reported by the end of a date.

Cases from the last days before `date` are only partly reported.
A case on day ``t`` is reported by `date` with the chance

```math
\sum_{d = 0}^{\mathrm{date} - t} p_{t,d},
```

where ``p_{t,d}`` is the chance in `delay` of a report ``d`` days later.
A report on the day of the case counts, and a day after `date` has a share of zero.
If some cases are never reported, the shares level off at the share that is, and not at one.

Multiply the expected total for each day by it to compare with counts that are still filling in.
A nowcast goes the other way and divides the counts by it.

The `cdf` of a distribution is not this share, as it takes every case to happen at the very start of its day.
Here a case can happen at any time in its day, as in the rest of the package.

# Arguments
- `delay`: the delay from the case to its report, as [`report_date_effect`](@ref) takes it, or the result of a pattern.
- `date`: the last date that reports are counted on, on or before the last of `days`.
  A vector of dates, in any order, gives the shares at each, for a series that was published many times.

# Keyword Arguments
- `days`: the dates of the cases, every day in order.
  A delay that already has a pattern keeps its own.
- `max_delay`: the longest delay in days, as for [`report_date_effect`](@ref).

# Returns
A vector with a share for each of `days`.
For a vector of dates, a matrix with a row for each of `days` and a column for each date.

# Examples

Of 100 cases a day, half are reported on the day, and all within two days.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 9);

julia> known = reported_by([0.5, 0.3, 0.2], last(days); days);

julia> 100 .* known
5-element Vector{Float64}:
 100.0
 100.0
 100.0
  80.0
  50.0
```

An earlier date gives the shares as they were then.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 9);

julia> 100 .* reported_by([0.5, 0.3, 0.2], Date(2026, 1, 7); days)
5-element Vector{Float64}:
 100.0
  80.0
  50.0
   0.0
   0.0
```

Several dates give a column each, and `cases .* shares` is the series as it stood on each of them.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 8);

julia> 100 .* reported_by([0.5, 0.3, 0.2], days[2:4]; days)
4×3 Matrix{Float64}:
 80.0  100.0  100.0
 50.0   80.0  100.0
  0.0   50.0   80.0
  0.0    0.0   50.0
```

# See also
- `Convolution(delay)(cases)`: the reports to expect on each day of report.
- [`delay_on`](@ref): the delay of one day, for a line list.
"""
function reported_by(
        delay, date::Date; days = _days(delay), max_delay = nothing
    )
    p = _chances(delay, days, max_delay)
    _check_by(date, days)
    # Going back from the reports to the cases adds up, for each case, the
    # chance of every report date that counts.
    counted = [float(day <= date) for day in days]
    return transpose(_convolution(p))(counted)
end
function reported_by(
        delay, dates::AbstractVector{Date};
        days = _days(delay), max_delay = nothing
    )
    p = _chances(delay, days, max_delay)
    foreach(date -> _check_by(date, days), dates)
    # The share after each delay, summed once and read for every date.
    shares = cumsum(p; dims = 1)
    none = zero(eltype(p)) + zero(eltype(p))
    return [
        date < day ? none :
            _at(shares, min((date - day).value + 1, size(p, 1)), t)
            for (t, day) in enumerate(days), date in dates
    ]
end
function reported_by(delay, date; days = nothing, max_delay = nothing)
    throw(
        ArgumentError(
            "give the last date that reports are counted on, such as " *
                "`Date(2026, 2, 1)`; got $(repr(date))"
        )
    )
end

function _check_by(date, days)
    date <= last(days) || throw(
        ArgumentError(
            "`date` is after the last of `days`, $(last(days)); got $date, " *
                "so give `days` that run to it"
        )
    )
    return nothing
end
