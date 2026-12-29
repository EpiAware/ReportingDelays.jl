@doc raw"""
A distribution for each count of a table, or `missing`.
"""
const _MaybeLaws = AbstractMatrix{<:Union{Missing, UnivariateDistribution}}

@doc raw"""
Draw the total for each day once every report is in.

A day's total is its known counts, plus a draw for each count that is not known yet.
It is what you get by adding up each column of [`complete`](@ref), without making the full table.

# Arguments
- `rng`: a random number generator, if not the default one.
- `laws`: a distribution for each count, such as `Poisson.(expected)`, for one draw of the totals.
  Give an array of them, one for each draw of a fit, to have the uncertainty of the fit as well.
  It can have any shape, such as iterations by chains.
- `table`: the counts, with `missing` for those not known yet, as [`reporting_table`](@ref) gives them.

A day can have `missing` in place of its distributions, such as one with too few reports to say anything.
Its total is then `missing`, even if some of its counts are known.

# Returns
A vector with a total for each day.
For an array of laws, a matrix with a row for each day and a column for each draw, one chain after the other.

# Examples

The first day is complete, and the other two have counts still to come.

```jldoctest
julia> using ReportingDelays, Distributions

julia> table = [5 7 4; 3 2 missing; 1 missing missing];

julia> expected = [5.0 6.0 5.0; 3.0 3.0 3.0; 1.0 1.0 1.0];

julia> totals = final_totals(Poisson.(expected), table);

julia> totals[1]
9

julia> totals[2] >= 9 && totals[3] >= 4
true
```

With the expected counts from many draws of a fit, there is a column for each.

```jldoctest
julia> using ReportingDelays, Distributions

julia> table = [5 7 4; 3 2 missing; 1 missing missing];

julia> fitted = [fill(m, 3, 3) for m in (2.0, 2.5, 3.0, 3.5)];

julia> laws = [Poisson.(expected) for expected in fitted];

julia> size(final_totals(laws, table))
(3, 4)
```

# See also
- [`complete`](@ref): the counts behind the totals.
"""
final_totals(laws, table) = final_totals(default_rng(), laws, table)
function final_totals(
        rng::AbstractRNG, laws::_MaybeLaws, table::AbstractMatrix
    )
    totals = Vector{_total_type(typeof(laws), table)}(undef, size(table, 2))
    return _final_totals!(totals, rng, laws, table)
end
function final_totals(
        rng::AbstractRNG, laws::AbstractArray{<:_MaybeLaws},
        table::AbstractMatrix
    )
    T = _total_type(eltype(laws), table)
    totals = Matrix{T}(undef, size(table, 2), length(laws))
    for (column, each) in zip(eachcol(totals), laws)
        _final_totals!(column, rng, each, table)
    end
    return totals
end
final_totals(::AbstractRNG, laws, table) = _throw_laws(laws)

function _final_totals!(totals, rng, laws, table)
    _check_laws(laws, table)
    for t in eachindex(totals)
        totals[t] = _final_total(eltype(totals), rng, laws, table, t)
    end
    return totals
end

function _final_total(::Type{T}, rng, laws, table, t) where {T}
    any(ismissing, view(laws, :, t)) && return missing
    total = zero(nonmissingtype(T))
    # Down the column, as `complete` draws.
    for d in axes(table, 1)
        count = table[d, t]
        total += ismissing(count) ? rand(rng, laws[d, t]) : count
    end
    return total
end

@doc raw"""
The type of a total, from the types of the counts and of the laws.
It allows `missing` only where the laws do.
"""
function _total_type(::Type{L}, table) where {L <: _MaybeLaws}
    law = nonmissingtype(eltype(L))
    drawn = law === Union{} ? Union{} : eltype(law)
    count = promote_type(nonmissingtype(eltype(table)), drawn)
    return Missing <: eltype(L) ? Union{Missing, count} : count
end
