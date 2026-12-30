# Internal Documentation

Documentation for `ReportingDelays`'s internal interface.

## Contents
- [Internal Documentation](internals#Internal-Documentation)
    - [Contents](internals#contents)
    - [Index](internals#index)
    - [Internal API](internals#Internal-API)

## Index
- [`ReportingDelays._Chances`](#ReportingDelays._Chances)
- [`ReportingDelays._Effect`](#ReportingDelays._Effect)
- [`ReportingDelays._MaybeLaws`](#ReportingDelays._MaybeLaws)
- [`Distributions.logpdf`](#Distributions.logpdf-Tuple{ReportingDelays.DelayByDay,%20ReportingDelays.ReportingTable})
- [`Distributions.logpdf`](#Distributions.logpdf-Tuple{AbstractArray{<:Distributions.UnivariateDistribution},%20ReportingDelays.ReportingTable})
- [`ReportingDelays._are_chances`](#ReportingDelays._are_chances)
- [`ReportingDelays._cells`](#ReportingDelays._cells)
- [`ReportingDelays._chance`](#ReportingDelays._chance)
- [`ReportingDelays._chances`](#ReportingDelays._chances)
- [`ReportingDelays._check_reported`](#ReportingDelays._check_reported)
- [`ReportingDelays._convolution`](#ReportingDelays._convolution)
- [`ReportingDelays._days`](#ReportingDelays._days)
- [`ReportingDelays._first_case`](#ReportingDelays._first_case)
- [`ReportingDelays._known`](#ReportingDelays._known)
- [`ReportingDelays._last_release`](#ReportingDelays._last_release)
- [`ReportingDelays._masses`](#ReportingDelays._masses)
- [`ReportingDelays._opened`](#ReportingDelays._opened)
- [`ReportingDelays._published`](#ReportingDelays._published)
- [`ReportingDelays._releases`](#ReportingDelays._releases)
- [`ReportingDelays._running_totals`](#ReportingDelays._running_totals)
- [`ReportingDelays._score_count`](#ReportingDelays._score_count)
- [`ReportingDelays._score_day`](#ReportingDelays._score_day)
- [`ReportingDelays._settled`](#ReportingDelays._settled)
- [`ReportingDelays._shares`](#ReportingDelays._shares)
- [`ReportingDelays._total_type`](#ReportingDelays._total_type)
- [`ReportingDelays._with_week`](#ReportingDelays._with_week)

## Internal API

ReportingDelays._Chances

```julia
struct _Chances{V<:(AbstractVector)}
```

The chances of each delay for one day, as a law that [`_score_day`](/lib/internals#ReportingDelays._score_day) scores counts under. A compiled ReverseDiff tape can then score the day again at new chances, where it would otherwise keep the choices made when it was recorded.

---

**Fields**
- `values::AbstractVector`

ReportingDelays._Effect

```julia
struct _Effect{T<:Real}
```

One effect, in a type of its own so that a compiled ReverseDiff tape looks at it again on every replay.

---

**Fields**
- `value::Real`

ReportingDelays._MaybeLaws

A distribution for each count of a table, or `missing`.

ReportingDelays._are_chances

```julia
_are_chances(p) -> Any

```

Whether `p` holds chances: none below zero, and a sum of at most one. They are checked by value, as a ForwardDiff number that equals a limit is compared by its derivative.

ReportingDelays._cells

```julia
_cells(rows, days, delays, shared) -> Tuple{Any, Any}

```

The cell of [`_running_totals`](/lib/internals#ReportingDelays._running_totals) that each pair in `rows` reads, and the number of delays that each case day is read to.

ReportingDelays._chance

```julia
_chance(p, d, t) -> Any

```

The chance of a report in row `d` for a case on day `t`, zero past the end of a delay shorter than the others.

ReportingDelays._chances

```julia
_chances(delay, days, max_delay) -> Any

```

The chances of a delay for cases on `days`: a vector where the days share a delay, and a column for each day where they do not.

ReportingDelays._check_reported

```julia
_check_reported(p, days)

```

Throw an error if no case on some day is reported, as with no chance left the shape of that day's delay is gone.

ReportingDelays._convolution

```julia
_convolution(
    p::AbstractVector
) -> Convolution{K, ComposableRecurrences.Direct} where K<:(AbstractVector)

```

Chances that every day shares, or a column of them for each day.

ReportingDelays._days

```julia
_days(
    delay::ReportingDelays.DelayByDay
) -> AbstractVector{Dates.Date}

```

The dates of the cases: a delay by day has its own.

ReportingDelays._first_case

```julia
_first_case(cases, reports, today) -> Any

```

The first date of a case that is known by `today`.

ReportingDelays._known

```julia
_known(table, t) -> Any

```

How many delays are known for the case day in column `t`, from delay 0.

ReportingDelays._last_release

```julia
_last_release(releases, s) -> Any

```

The release that publishes a report made at position `s`, or the last one.

ReportingDelays._masses

```julia
_masses(delay, max_delay) -> Any

```

The chance of a report on each day after the case, day 0 first. What lies past the longest delay is left out and not made up for elsewhere, and `delay_lags` keeps it small.

ReportingDelays._opened

```julia
_opened(releases) -> Any

```

For each position, the first report date its release publishes, and zero where there is no release.

ReportingDelays._published

```julia
_published(p, opened, d, t) -> Any

```

The chance that a case on day `t` is published `d - 1` days later: that of a report on any date since the release before.

ReportingDelays._releases

```julia
_releases(open::Integer, first_day, last_report) -> Any

```

The position of each open day a report can come out on.

ReportingDelays._running_totals

```julia
_running_totals(p, longest) -> Matrix

```

The chance of a report within the first 0, 1, 2, ... delays, with a column for each column of `p`. Column `t` is filled for the first `longest[t]` delays, and nothing reads the rest.

ReportingDelays._score_count

```julia
_score_count(law, count) -> Any

```

The log chance of one count. A count of zero is written out for the laws whose slope is `NaN` in some backends when nothing is expected, such as on a closed day.

ReportingDelays._score_day

```julia
_score_day(
    chances::ReportingDelays._Chances,
    counts,
    t,
    known
) -> Any

```

The multinomial score of the first `known` counts of day `t`, under the chances of their delays divided by their sum. It is `-Inf` for a report at a delay with no chance, and 0 with no reports.

ReportingDelays._settled

```julia
_settled(effects) -> Any

```

The effects, with an infinite one taken as fixed. The hazard is flat there, at zero or one, but a slope that came with the infinity is often `NaN` and would spread to the chances.

ReportingDelays._shares

```julia
_shares(p, rows, days) -> Any

```

The share reported for each pair of a case day and a date in `rows`, in the shape of `rows`.

The dates only say which cell to read, so they are kept out of the derivative.

ReportingDelays._total_type

```julia
_total_type(
    _::Type{L<:(AbstractMatrix{<:Union{Missing, Distributions.UnivariateDistribution}})},
    table
) -> Any

```

The type of a total, from the types of the counts and of the laws. It allows `missing` only where the laws do.

ReportingDelays._with_week

```julia
_with_week(p::AbstractVector, effect, days) -> Any

```

The chances of a delay with an effect for each day of the week. Where the days share a delay, it only differs by the day of the week, so the first seven days are worked out and repeated.

Distributions.logpdf

```julia
logpdf(
    laws::AbstractArray{<:Distributions.UnivariateDistribution},
    table::ReportingDelays.ReportingTable
) -> Any

```

Score a table of counts, leaving out those that are not known yet.

It adds up the log chance of every known count under its own distribution. In a model, it is the likelihood of a nowcast, and [`complete`](/lib/public#ReportingDelays.complete) takes the same distributions to draw the counts left out here.

It is for a [`ReportingDelays.ReportingTable`](/lib/public#ReportingDelays.ReportingTable) only, and not for other matrices with `missing` counts.

**Arguments**
- `laws`: a distribution for each count, such as `Poisson.(expected)`.

- `table`: the counts, from [`reporting_table`](/lib/public#ReportingDelays.reporting_table).

**Examples**

```julia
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

**See also**
- [`complete`](/lib/public#ReportingDelays.complete): draw the counts that are not known yet.

Distributions.logpdf

```julia
logpdf(
    delay::ReportingDelays.DelayByDay,
    table::ReportingDelays.ReportingTable
) -> Any

```

Score how the reports of each day are spread over the delays, taking the day's total so far as known.

This fits a delay on its own, with no model of how many cases there are. For each day of the case, the counts known so far are multinomial, with the chances in `delay` for the same delays divided by their sum:

$$n_{t,0}, \dots, n_{t,k} \sim \operatorname{Multinomial}\left(
    \sum_{d \le k} n_{t,d},\; \frac{p_{t,0}, \dots, p_{t,k}}{\sum_{d \le k} p_{t,d}}
\right),$$

where $k$ is the longest delay known for day $t$. Dividing by the sum corrects for the reports still to come.

A report with a delay that has no chance scores `-Inf`, so a sampler that tries such a delay moves on and does not stop. A day with no reports says nothing about the delay, and adds 0. Reports later than the `max_delay` of the table are not in it, so what is fitted is the delay up to there.

It is the `delay_only` option of [epinowcast](https://package.epinowcast.org/).

**Arguments**
- `delay`: a delay by day for the days of the table, such as from [`weekday_effect`](/lib/public#ReportingDelays.weekday_effect).

- `table`: the counts, from [`reporting_table`](/lib/public#ReportingDelays.reporting_table).

**Examples**

The two known delays of the first day have chances of 0.5 and 0.3.

```julia
julia> using ReportingDelays, Distributions, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 6);

julia> cases = [days[1], days[1], days[1], days[2]];

julia> reports = [days[1], days[1], days[2], days[2]];

julia> table = reporting_table(cases, reports; today = days[2], max_delay = 2);

julia> delay = weekday_effect([0.5, 0.3, 0.2], zeros(7); days);

julia> logpdf(delay, table) ≈ logpdf(Multinomial(3, [0.5, 0.3] ./ 0.8), [2, 1])
true
```

**See also**
- `logpdf(laws, table)`: the score with a distribution for each count.

- [`reported_by`](/lib/public#ReportingDelays.reported_by): the share of each day's cases reported so far.
