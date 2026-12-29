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

There are two ways to ask for many shares.
- `reported_by(delay, dates)` gives a table, with every case day against every date.
- `reported_by(delay, case_days, dates)` gives a list, with one share for each row of a long table, and works out only what those rows read.
  Use it when the data hold some of the pairs and not all.

# Arguments
- `delay`: the delay from the case to its report, as [`report_date_effect`](@ref) takes it, or the result of a pattern.
- `date`: the last date that reports are counted on, on or before the last of `days`.
  A vector of dates, in any order, gives the shares at each, for a series that was published many times.
- `case_days`: the day of the cases in each row, with `dates` holding the date for the same row.
  Rows can be in any order and can repeat.
  Here a date can be after the last of `days`.

# Keyword Arguments
- `days`: the dates of the cases, every day in order.
  A delay that already has a pattern keeps its own.
- `max_delay`: the longest delay in days, as for [`report_date_effect`](@ref).

# Returns
A vector with a share for each of `days`.
For a vector of dates, a matrix with a row for each of `days` and a column for each date.
For `case_days` and `dates`, a vector with a share for each pair.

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

A long table has a row for each case day and date it holds, and gets a share for each.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 8);

julia> case_days = days[[1, 2, 2, 4]];

julia> dates = days[[2, 2, 4, 4]];

julia> 100 .* reported_by([0.5, 0.3, 0.2], case_days, dates; days)
4-element Vector{Float64}:
  80.0
  50.0
 100.0
  50.0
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
    return _shares(p, Iterators.product(days, dates), days)
end
function reported_by(
        delay, case_days::AbstractVector{Date}, dates::AbstractVector{Date};
        days = _days(delay), max_delay = nothing
    )
    p = _chances(delay, days, max_delay)
    length(case_days) == length(dates) || throw(
        DimensionMismatch(
            "give a date for each case day, as each pair is a row of the " *
                "result; got $(length(case_days)) case days and " *
                "$(length(dates)) dates"
        )
    )
    return _shares(p, zip(case_days, dates), days)
end
function reported_by(delay, date; days = nothing, max_delay = nothing)
    throw(
        ArgumentError(
            "give the last date that reports are counted on, such as " *
                "`Date(2026, 2, 1)`; got $(repr(date))"
        )
    )
end
function reported_by(
        delay, case_days, dates; days = nothing, max_delay = nothing
    )
    throw(
        ArgumentError(
            "give two vectors of dates of one length, the day of the cases " *
                "in each row and the date its reports are counted on; got a " *
                "$(typeof(case_days)) and a $(typeof(dates))"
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
@noinline function _throw_outside(day, days)
    throw(
        ArgumentError(
            "this delay is for cases from $(first(days)) to $(last(days)); " *
                "got $day"
        )
    )
end

@doc raw"""
The share reported for each pair of a case day and a date in `rows`, in the shape of `rows`.

The dates only say which cell to read, so they are kept out of the derivative.
"""
function _shares(p, rows, days)
    delays = size(p, 1)
    shared = p isa AbstractVector
    cells, longest = nondifferentiable(
        () -> _cells(rows, days, delays, shared)
    )()
    return _read(_running_totals(p, longest), cells)
end

@doc raw"""
The cell of [`_running_totals`](@ref) that each pair in `rows` reads, and the number of delays that each case day is read to.
"""
function _cells(rows, days, delays, shared)
    start, stop = first(days), last(days)
    cells = Array{Int}(undef, size(rows))
    longest = zeros(Int, shared ? 1 : length(days))
    for (r, (day, date)) in enumerate(rows)
        start <= day <= stop || _throw_outside(day, days)
        t = shared ? 1 : (day - start).value + 1
        counted = clamp((date - day).value + 1, 0, delays)
        longest[t] = max(longest[t], counted)
        cells[r] = (t - 1) * (delays + 1) + counted + 1
    end
    return cells, longest
end

@doc raw"""
The chance of a report within the first 0, 1, 2, ... delays, with a column for each column of `p`.
Column `t` is filled for the first `longest[t]` delays, and nothing reads the rest.
"""
function _running_totals(p, longest)
    # A sum, as ReverseDiff gives sums a type of their own.
    none = zero(eltype(p)) + zero(eltype(p))
    totals = Matrix{typeof(none)}(undef, size(p, 1) + 1, size(p, 2))
    @inbounds for t in axes(p, 2)
        total = none
        totals[1, t] = total
        for d in 1:longest[t]
            total += p[d, t]
            totals[d + 1, t] = total
        end
    end
    return totals
end

# `_cells` has checked what it reads, so this and the totals skip the checks,
# which a backend would record for every cell.
function _read(totals, cells)
    out = similar(totals, size(cells))
    @inbounds for r in eachindex(out, cells)
        out[r] = totals[cells[r]]
    end
    return out
end
