@doc raw"""
Give a reporting table as it stood on an earlier date, with only the reports made by then.

Use it to see how a nowcast would have done: fit to `as_of(table, date)`, and compare with the counts that came in later.
The days and the longest delay stay the same, so two such tables line up.
Every count that was not known yet is `missing`, and days after `date` have no counts at all.

It is the table that [`reporting_table`](@ref) gives for the same rows and `days` with `today = date`, apart from the reports that were left out.
The table does not say when those were made, so none are listed in the result.

# Arguments
- `table`: a reporting table, from [`reporting_table`](@ref).
- `date`: the last date to know reports for, from the first day of the table to its `today`.

# Examples

```jldoctest
julia> using ReportingDelays, Dates

julia> cases = Date(2026, 1, 1) .+ Day.([0, 0, 1, 2, 2]);

julia> reports = Date(2026, 1, 1) .+ Day.([0, 1, 2, 2, 3]);

julia> table = reporting_table(
           cases, reports; today = Date(2026, 1, 4), max_delay = 2);

julia> Matrix(table)
3×4 Matrix{Union{Missing, Int64}}:
 1  0  1         0
 1  1  1          missing
 0  0   missing   missing

julia> Matrix(as_of(table, Date(2026, 1, 2)))
3×4 Matrix{Union{Missing, Int64}}:
 1         0         missing  missing
 1          missing  missing  missing
  missing   missing  missing  missing
```

# See also
- [`reporting_table`](@ref): the table, from a line list.
- [`final_totals`](@ref): the totals a nowcast expects, to compare with those that came in.
"""
function as_of(table::ReportingTable, date::Date)
    first(table.days) <= date <= table.today || throw(
        ArgumentError(
            "the table has reports from $(first(table.days)) to " *
                "$(table.today), so give a date from then; got $date"
        )
    )
    counts = copy(table.counts)
    for (t, day) in enumerate(table.days), d in axes(counts, 1)
        day + Day(d - 1) <= date || (counts[d, t] = missing)
    end
    return ReportingTable(counts, table.days, date, (;))
end
function as_of(table, date)
    throw(
        ArgumentError(
            "give a table from `reporting_table` and a date, such as " *
                "`as_of(table, Date(2026, 2, 1))`; got a $(typeof(table)) " *
                "and $(repr(date))"
        )
    )
end
