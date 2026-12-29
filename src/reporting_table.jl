@doc raw"""
Counts of reports by the day of the case and the days from case to report, as [`reporting_table`](@ref) gives them.

It is a matrix with a row for each delay, from 0 days, and a column for each day of the case, as in [`ReportingDelays.DelayByDay`](@ref).
A count of 0 says that no reports were made, and `missing` that it is not known yet.
Working with it, such as `2 .* table`, gives a plain matrix.

# Fields
- `days`: the date of the case for each column.
- `today`: the last date that reports are known for.
- `zero_filled`: not for reading.
  It holds the counts as plain numbers, and a 0 in it can also mean that the count is not known yet.
  Read the table itself, or [`known_counts`](@ref ReportingDelays.known_counts) for the plain numbers of one day.
- `left_out`: how many reports known by `today` are not in the table, by reason: `no_date`, `before_case`, `after_max_delay` and `outside_days`.
  It is empty for a table from [`as_of`](@ref).

# Examples

```jldoctest
julia> using ReportingDelays, Dates

julia> cases = [Date(2026, 1, 5), Date(2026, 1, 5), Date(2026, 1, 7)];

julia> reports = [Date(2026, 1, 5), Date(2026, 1, 6), Date(2026, 1, 7)];

julia> table = reporting_table(
           cases, reports; today = Date(2026, 1, 7), max_delay = 1);

julia> last(table.days)
2026-01-07
```
"""
struct ReportingTable{
        T <: Real, V <: AbstractVector{Date}, L <: NamedTuple,
    } <: AbstractMatrix{Union{Missing, T}}
    "Not for reading: the counts, with 0 also for those not known yet."
    # Plain numbers, as an array that can hold `missing` can give wrong
    # gradients. `days` and `today` say which are known.
    zero_filled::Matrix{T}
    "The dates of the cases, every day in order."
    days::V
    "The last date that reports are known for."
    today::Date
    "How many reports known by `today` are not in the table, for each reason."
    left_out::L

    function ReportingTable(args...)
        throw(
            ArgumentError(
                "make a table with `reporting_table`, which knows which " *
                    "counts are not known yet"
            )
        )
    end
    # For counts worked out here. What is not known by `today` is set to zero,
    # so that a table never holds a report from after it.
    global function _reporting_table(
            counts::Matrix{T}, days::V, today, left_out::L
        ) where {T, V, L}
        table = new{T, V, L}(counts, days, today, left_out)
        for t in axes(counts, 2)
            counts[(_known(table, t) + 1):end, t] .= zero(T)
        end
        return table
    end
end

Base.size(table::ReportingTable) = size(table.zero_filled)
Base.@propagate_inbounds function Base.getindex(
        table::ReportingTable, i::Int, j::Int
    )
    count = table.zero_filled[i, j]
    return i <= _known(table, j) ? count : missing
end

@doc raw"""
How many delays are known for the case day in column `t`, from delay 0.
"""
function _known(table, t)
    return clamp((table.today - table.days[t]).value + 1, 0, size(table, 1))
end

@doc raw"""
The counts known so far for the case day in column `t` of a reporting table, from delay 0, as plain numbers.

There are as many as there are known delays, and none for a day after the table's `today`.
Use it to work with a table without `missing`, such as in a model of your own.

# Arguments
- `table`: a reporting table, from [`reporting_table`](@ref).
- `t`: the column of the day, so that the day is `table.days[t]`.

# Returns
A view of the table's own numbers, so copy it before you change it.

# Examples

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 1):Day(1):Date(2026, 1, 3);

julia> table = reporting_table(days, days; today = last(days), max_delay = 2);

julia> [collect(ReportingDelays.known_counts(table, t)) for t in 1:3]
3-element Vector{Vector{Int64}}:
 [1, 0, 0]
 [1, 0]
 [1]
```

# See also
- [`reporting_table`](@ref): the table, from a line list.
"""
function known_counts(table::ReportingTable, t::Integer)
    checkbounds(table, :, t)
    return view(table.zero_filled, 1:_known(table, t), t)
end

function Base.show(io::IO, table::ReportingTable)
    print(
        io, "ReportingTable: 0 to ", size(table, 1) - 1,
        " days, for cases from ", first(table.days), " to ",
        last(table.days), ", known to ", table.today
    )
    left = [
        "$n $(_REASONS[name])" for (name, n) in pairs(table.left_out) if n > 0
    ]
    isempty(left) || print(io, "; left out ", join(left, ", "))
    return nothing
end
Base.show(io::IO, ::MIME"text/plain", table::ReportingTable) = show(io, table)

const _REASONS = (
    no_date = "with no date", before_case = "before the case",
    after_max_delay = "after `max_delay`", outside_days = "outside `days`",
)

@doc raw"""
Count reports by the day of the case and the days from case to report, from a line list.

The result is a matrix with a row for each delay, from 0 to `max_delay` days, and a column for each day of the case.
Every day is there, and two things are kept apart:

- 0: no reports were made with that delay.
- `missing`: the count is not known yet, as the report would be made after `today`.

Reports after `today` are ignored, so an earlier `today` gives the table as it stood then.
Other reports that have no place in the table are left out, and it says how many and why.
It counts by day and not by week, and a report with no case date is only counted as left out.

# Arguments
- `cases`: the date of the case, for each report.
- `reports`: the date of the report, in the same order.
- `counts`: how many reports each row stands for, if not one.
  They are new reports and not running totals.
  They can be amounts that are not whole numbers, such as weighted counts, and then need laws that allow them, such as `Normal`, or `logpdf(delay, table)`.

# Keyword Arguments
- `today`: the last date that reports are known for.
  This is not always the date of the latest report, as there may have been none since.
- `max_delay`: the longest delay in days, from 0.
  epinowcast counts the day of the case as one, so its 15 is 14 here.
- `days`: the dates of the cases, every day in order.
  By default they run from the first case to `today`.
  If reports were first collected on some date, start there, as cases before it are only partly seen.
  Give each group in the data the same days.

# Returns
A [`ReportingDelays.ReportingTable`](@ref), which works as a matrix.
It prints its days, and the reports it left out: those with a `missing` date, made before the case, made after `max_delay`, or for a case outside `days`.

# Examples

The last case could still be reported after a day or two.

```jldoctest
julia> using ReportingDelays, Dates

julia> cases = Date(2026, 1, 1) .+ Day.([0, 0, 1, 2, 2]);

julia> reports = Date(2026, 1, 1) .+ Day.([0, 1, 5, 2, 3]);

julia> table = reporting_table(
           cases, reports; today = Date(2026, 1, 4), max_delay = 2)
ReportingTable: 0 to 2 days, for cases from 2026-01-01 to 2026-01-04, known to 2026-01-04

julia> Matrix(table)
3×4 Matrix{Union{Missing, Int64}}:
 1  0  1         0
 1  0  1          missing
 0  0   missing   missing
```

The report on 6 January is ignored above, and is too late for the table once it is known.

```jldoctest
julia> using ReportingDelays, Dates

julia> cases = Date(2026, 1, 1) .+ Day.([0, 0, 1, 2, 2]);

julia> reports = Date(2026, 1, 1) .+ Day.([0, 1, 5, 2, 3]);

julia> reporting_table(cases, reports; today = Date(2026, 1, 6), max_delay = 2)
ReportingTable: 0 to 2 days, for cases from 2026-01-01 to 2026-01-06, known to 2026-01-06; left out 1 after `max_delay`
```

Published totals become new reports first.
These are the totals for one case date, by report date.

```jldoctest
julia> totals = [3, 5, 5, 9];

julia> diff([0; totals])
4-element Vector{Int64}:
 3
 2
 0
 4
```

# See also
- `logpdf(laws, table)`: the score of the counts that are known, for a fit.
- `logpdf(delay, table)`: the score of a delay alone.
- [`complete`](@ref): draw the counts that are not known yet.
- [`as_of`](@ref): the table as it stood on an earlier date.
- [`reported_by`](@ref): the share of each day's cases reported so far, for a delay.
"""
function reporting_table(
        cases::AbstractVector, reports::AbstractVector,
        counts::Union{Nothing, AbstractVector} = nothing;
        today, max_delay, days = nothing
    )
    _check_rows(cases, reports, counts)
    today isa Date || throw(
        ArgumentError(
            "`today` is the last date that reports are known for, such as " *
                "`Date(2026, 2, 1)`; got $(repr(today))"
        )
    )
    max_delay isa Integer && max_delay >= 0 || throw(
        ArgumentError(
            "`max_delay` is a number of days from 0; got $(repr(max_delay))"
        )
    )
    if days === nothing
        first_case = _first_case(cases, reports, today)
        days = first_case:Day(1):today
    end
    _check_days(days)
    return _fill_table(cases, reports, counts, days, today, max_delay)
end

function _fill_table(cases, reports, counts, days, today, max_delay)
    T = _count_type(counts)
    table = zeros(T, max_delay + 1, length(days))
    no_date = before_case = after_max_delay = outside_days = zero(T)
    for i in eachindex(cases, reports)
        case, report, n = cases[i], reports[i], _count(counts, i)
        if !ismissing(report) && report > today
            continue
        elseif ismissing(case) || ismissing(report)
            no_date += n
        elseif report < case
            before_case += n
        elseif !(first(days) <= case <= last(days))
            outside_days += n
        elseif (report - case).value > max_delay
            after_max_delay += n
        else
            t = (case - first(days)).value + 1
            table[(report - case).value + 1, t] += n
        end
    end
    _check_counts(table, days)
    left_out = (; no_date, before_case, after_max_delay, outside_days)
    return _reporting_table(table, days, today, left_out)
end

_count_type(::Nothing) = Int
_count_type(counts) = eltype(counts)
_count(::Nothing, i) = 1
_count(counts, i) = counts[i]

@doc raw"""
The first date of a case that is known by `today`.
"""
function _first_case(cases, reports, today)
    first_case = nothing
    for (case, report) in zip(cases, reports)
        (ismissing(case) || ismissing(report)) && continue
        case <= report <= today || continue
        first_case = first_case === nothing ? case : min(first_case, case)
    end
    first_case === nothing && throw(
        ArgumentError(
            "no case is reported by $today, so give `days`, such as " *
                "`Date(2026, 1, 5):Day(1):today`"
        )
    )
    return first_case
end

function _check_rows(cases, reports, counts)
    length(cases) == length(reports) || throw(
        DimensionMismatch(
            "each row has a case and a report; got $(length(cases)) cases " *
                "and $(length(reports)) reports"
        )
    )
    counts === nothing || length(counts) == length(cases) || throw(
        DimensionMismatch(
            "each row has one count; got $(length(counts)) counts for " *
                "$(length(cases)) rows"
        )
    )
    for (name, dates) in (("cases", cases), ("reports", reports))
        eltype(dates) <: Union{Missing, Date} || throw(
            ArgumentError(
                "`$name` holds dates, such as `Date.($name)`; got a " *
                    "vector of $(eltype(dates))"
            )
        )
    end
    counts === nothing || eltype(counts) <: Real || throw(
        ArgumentError(
            "`counts` holds a number for each row; got a vector of " *
                "$(eltype(counts))"
        )
    )
    return nothing
end

function _check_counts(table, days)
    i = findfirst(<(0), table)
    i === nothing || throw(
        ArgumentError(
            "the reports of cases on $(days[i[2]]) made $(i[1] - 1) days " *
                "later add up to $(table[i]); if totals can fall, first take " *
                "`reverse(accumulate(min, reverse(totals)))` for each case " *
                "date, in order of report"
        )
    )
    return nothing
end
