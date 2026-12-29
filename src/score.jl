@doc raw"""
Score a table of counts, leaving out those that are not known yet.

It adds up the log chance of every known count under its own distribution.
In a model, it is the likelihood of a nowcast, and [`complete`](@ref) takes the same distributions to draw the counts left out here.

It is for a [`ReportingDelays.ReportingTable`](@ref) only, and not for other matrices with `missing` counts.

# Arguments
- `laws`: a distribution for each count, such as `Poisson.(expected)`.
- `table`: the counts, from [`reporting_table`](@ref).

# Examples

```jldoctest
julia> using ReportingDelays, Distributions, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 6);

julia> table = reporting_table(days, days; today = last(days), max_delay = 1);

julia> Matrix(table)
2×2 Matrix{Union{Missing, Int64}}:
 1  1
 0   missing

julia> laws = Poisson.([2.0 2.0; 1.0 1.0]);

julia> logpdf(laws, table) ≈ 2 * logpdf(Poisson(2.0), 1) + logpdf(Poisson(1.0), 0)
true
```

# See also
- [`complete`](@ref): draw the counts that are not known yet.
"""
function logpdf(
        laws::AbstractArray{<:UnivariateDistribution}, table::ReportingTable
    )
    _check_laws(laws, table)
    # Two zeros are added, so that ReverseDiff gives the sum one type.
    none = zero(logpdf(first(laws), 0))
    total = none + none
    for (law, count) in zip(laws, table)
        ismissing(count) || (total += logpdf(law, count))
    end
    return total
end
function logpdf(laws::AbstractArray{<:Real}, table::ReportingTable)
    return _throw_laws(laws)
end

function _check_laws(laws, table)
    size(laws) == size(table) || throw(
        DimensionMismatch(
            "`laws` has a distribution for each count; got $(size(laws)) " *
                "distributions for $(size(table)) counts"
        )
    )
    return nothing
end

function _throw_laws(laws)
    throw(
        ArgumentError(
            "give a distribution for each count, such as " *
                "`Poisson.(expected)`; got $(typeof(laws))"
        )
    )
end
