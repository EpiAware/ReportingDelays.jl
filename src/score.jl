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
    for t in axes(table, 2), d in 1:_known(table, t)
        total += _score_count(laws[d, t], table.zero_filled[d, t])
    end
    return total
end
@doc raw"""
The log chance of one count.
A count of zero is written out for the laws whose slope is `NaN` in some backends when nothing is expected, such as on a closed day.
"""
_score_count(law, count) = logpdf(law, count)
function _score_count(law::Poisson, count)
    return iszero(count) ? -mean(law) : logpdf(law, count)
end
function _score_count(law::Binomial, count)
    iszero(count) || return logpdf(law, count)
    n, p = ntrials(law), succprob(law)
    # With no trials the count is certain, and the logarithm of `1 - p` may not
    # be finite, so it is not worked out.
    iszero(n) && return zero(p)
    return n * log1p(-p)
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

@doc raw"""
Score how the reports of each day are spread over the delays, taking the day's total so far as known.

This fits a delay on its own, with no model of how many cases there are.
For each day of the case, the counts known so far are multinomial, with the chances in `delay` for the same delays divided by their sum:

```math
n_{t,0}, \dots, n_{t,k} \sim \operatorname{Multinomial}\left(
    \sum_{d \le k} n_{t,d},\; \frac{p_{t,0}, \dots, p_{t,k}}{\sum_{d \le k} p_{t,d}}
\right),
```

where ``k`` is the longest delay known for day ``t``.
Dividing by the sum corrects for the reports still to come.

A report with a delay that has no chance scores `-Inf`, so a sampler that tries such a delay moves on and does not stop.
A day with no reports says nothing about the delay, and adds 0.
Reports later than the `max_delay` of the table are not in it, so what is fitted is the delay up to there.

It is the `delay_only` option of [epinowcast](https://package.epinowcast.org/).

# Arguments
- `delay`: a delay by day for the days of the table, such as from [`weekday_effect`](@ref).
- `table`: the counts, from [`reporting_table`](@ref).

# Examples

The two known delays of the first day have chances of 0.5 and 0.3.

```jldoctest
julia> using ReportingDelays, Distributions, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 6);

julia> cases = [days[1], days[1], days[1], days[2]];

julia> reports = [days[1], days[1], days[2], days[2]];

julia> table = reporting_table(cases, reports; today = days[2], max_delay = 2);

julia> delay = weekday_effect([0.5, 0.3, 0.2], zeros(7); days);

julia> logpdf(delay, table) ≈ logpdf(Multinomial(3, [0.5, 0.3] ./ 0.8), [2, 1])
true
```

# See also
- `logpdf(laws, table)`: the score with a distribution for each count.
- [`reported_by`](@ref): the share of each day's cases reported so far.
"""
function logpdf(delay::DelayByDay, table::ReportingTable)
    delay.days == table.days || throw(
        ArgumentError(
            "the delay is for cases from $(first(delay.days)) to " *
                "$(last(delay.days)) and the table for $(first(table.days)) " *
                "to $(last(table.days)); give both the same `days`"
        )
    )
    total = zero(eltype(delay.chances)) + zero(eltype(delay.chances))
    for t in axes(table, 2)
        chances = _Chances(delay.chances[:, t])
        total += forward_differentiated(
            _score_day, chances, Constant(table.zero_filled), Constant(t),
            Constant(_known(table, t))
        )
    end
    return total
end

@doc raw"""
The chances of each delay for one day, as a law that [`_score_day`](@ref) scores counts under.
A compiled ReverseDiff tape can then score the day again at new chances, where it would otherwise keep the choices made when it was recorded.
"""
struct _Chances{V <: AbstractVector}
    values::V
end
map_params(f::F, chances::_Chances) where {F} =
    _Chances(map(f, chances.values))

@doc raw"""
The multinomial score of the first `known` counts of day `t`, under the chances of their delays divided by their sum.
It is `-Inf` for a report at a delay with no chance, and 0 with no reports.
"""
function _score_day(chances::_Chances, counts, t, known)
    p = chances.values
    none = zero(eltype(p)) + zero(eltype(p))
    total, share, reports = none, none, zero(eltype(counts))
    for d in 1:known
        count = counts[d, t]
        chance = d <= length(p) ? p[d] : none
        share += chance
        count > 0 || continue
        # A constant, as the gradient of the logarithm here is not finite.
        primal(chance) > 0 || return oftype(total, -Inf)
        total += count * log(chance) - loggamma(count + 1)
        reports += count
    end
    reports > 0 || return total
    return total + loggamma(reports + 1) - reports * log(share)
end
