@doc raw"""
Draw the counts that are not known yet, and keep those that are.

This makes a nowcast from the counts a model expects.
Take the expected counts of one draw from the fit, say how counts vary around them, and `complete` fills in the table.
Do it for every draw to have the uncertainty of the fit as well.

Each count is drawn on its own.
If some days run high or low as a whole, that has to be in the expected counts, as it is when they come from a fit.

# Arguments
- `rng`: a random number generator, if not the default one.
- `laws`: a distribution for each count, such as `Poisson.(expected)`.
- `table`: the counts, with `missing` for those not known yet, as [`reporting_table`](@ref) gives them.

# Returns
A matrix of the size of `table`, with a count everywhere.
`vec(sum(full; dims = 1))` is the total for each day.

# Examples

Three counts are still to come, and what is known stays as it is.

```jldoctest
julia> using ReportingDelays, Distributions

julia> table = [5 7 4; 3 2 missing; 1 missing missing];

julia> expected = [5.0 6.0 5.0; 3.0 3.0 3.0; 1.0 1.0 1.0];

julia> full = complete(Poisson.(expected), table);

julia> full[1:2, 1:2] == table[1:2, 1:2]
true

julia> any(ismissing, full)
false
```

# See also
- [`reporting_table`](@ref): the table, from a line list.
"""
complete(laws, table) = complete(default_rng(), laws, table)
function complete(
        rng::AbstractRNG, laws::AbstractArray{<:UnivariateDistribution},
        table::AbstractArray
    )
    size(laws) == size(table) || throw(
        DimensionMismatch(
            "`laws` has a distribution for each count; got $(size(laws)) " *
                "distributions for $(size(table)) counts"
        )
    )
    return map(laws, table) do law, count
        ismissing(count) ? rand(rng, law) : count
    end
end
function complete(::AbstractRNG, laws, table)
    throw(
        ArgumentError(
            "give a distribution for each count, such as " *
                "`Poisson.(expected)`; got $(typeof(laws))"
        )
    )
end
