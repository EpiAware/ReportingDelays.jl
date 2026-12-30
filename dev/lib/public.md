# Public API — ReportingDelays.jl

Reporting delays that change with the date, for infectious disease modelling,
built from Distributions.jl objects.

# Examples

```julia
using ReportingDelays, Distributions, Dates
days = Date(2026, 1, 5):Day(1):Date(2026, 2, 1)
weekend = [0, 0, 0, 0, 0, -1, -1]
delay = weekday_effect(LogNormal(1.0, 0.5), weekend; days)
Convolution(delay)(fill(100, length(days)))
```

## `Convolution`

The operator that turns cases on each day into the reports to expect on each day,

```math
\operatorname{E}[y_t] = \sum_{d = 0}^{D} p_{t - d, d}\, x_{t - d},
```

with ``x_t`` the cases on day ``t``, ``p_{t,d}`` the chance that a case on day ``t`` is reported ``d`` days later and ``D`` the longest delay.

It is ComposableRecurrences' own `Convolution`, with a `kernel` of `TimeVarying(delay.chances, Primary())`, so the result is called with `cases` and takes all of its keywords.

- `cases` starts on the first of the delay's days and has a value for each of them.
  To give only the first days, say so with `stop`.
  For several groups, give a matrix with a row for each group.
- The reports cover the same days, and those after the last day are left out.
- Cases before the first day also lead to reports, so the first ``D`` days are too low without them.
  Build the delay with `days` that start earlier, give the cases from then on, and leave the first days out of the result with `start`, as below.
- Multiply `cases` by a share that goes with the day of the case, such as the share of infections with symptoms.
  Use `gain` for one that goes with the day of the report.

A delay that does not change needs no days: `Convolution(p)(cases)` for a vector of chances, or `Convolution(LogNormal(1.0, 0.5); lags = 15)(cases)` for a distribution cut after 14 days.
That form also takes the earlier cases as `history`.

# Arguments
- `delay`: a delay by day, such as from [`weekday_effect`](@ref).

# Examples

With 100 cases a day, and the first two days there to give the reports of earlier cases.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 1):Day(1):Date(2026, 1, 6);  # from a Thursday

julia> delay = weekday_effect([0.5, 0.3, 0.2], [0, 0, 0, 0, 0, -1, -1]; days);

julia> round.(Convolution(delay)(fill(100, 6); start = 3))
4-element Vector{Float64}:
  65.0
  85.0
 141.0
 109.0
```

# See also
- [`delay_on`](@ref): the delay of the cases on one day.

## `DelayByDay`

A reporting delay that depends on the day of the case.

Column ``t`` of `chances` is the delay of cases on `days[t]`, with the chance of a report ``d`` days later in row ``d + 1``.
It is the matrix `ModifiedDistributions.apply_date_effects` returns.

[`report_date_effect`](@ref), [`weekday_effect`](@ref), [`changed_on`](@ref) and [`released_on`](@ref) build one, and take one to add another pattern.
`Convolution(delay)(cases)` gives the reports to expect on each day, and [`delay_on`](@ref) the delay of one day.
Build one yourself for a pattern this package does not have.

# Arguments
- `days`: the dates of the cases, every day in order.
- `chances`: a column for each day and a row for each delay, from a delay of 0.
  A column sums to at most one, and to less when some cases are never reported.

# Examples

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 7);

julia> ReportingDelays.DelayByDay(days, [0.5 0.5 0.2; 0.5 0.5 0.8])
DelayByDay: 0 to 1 days, for cases from 2026-01-05 to 2026-01-07
```

## `ReportingTable`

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

## `as_of`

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

## `changed_on`

Use one delay for cases before a date and another from that date on, such as when testing got faster.

The change goes by the date of the case, not of the report.
A case the day before the change keeps the old delay, even if it is reported after the change.
For a change in how likely reports are on given dates, whenever the case was, use [`report_date_effect`](@ref).

For expected reports alone this is ComposableRecurrences' `TimeVarying` with change points; here the change is given by its date, and effects can be added to the result.

# Arguments
- `before`: the delay before the first change, as [`report_date_effect`](@ref) takes it, or the result of an effect for the same `days`.
- `changes`: one or more `date => delay` pairs in date order, each delay used for cases from its date until the next.

# Keyword Arguments
- `days`: the dates of the cases, every day in order.
- `max_delay`: the longest delay in days, as for [`report_date_effect`](@ref), used for every delay.
  By default each delay has its own.

# Returns
A [`ReportingDelays.DelayByDay`](@ref), as long as the longest of the delays.

# Examples

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 8);

julia> delay = changed_on([0.2, 0.5, 0.3], Date(2026, 1, 7) => [0.6, 0.4]; days);

julia> delay.chances
3×4 Matrix{Float64}:
 0.2  0.2  0.6  0.6
 0.5  0.5  0.4  0.4
 0.3  0.3  0.0  0.0
```

# See also
- [`weekday_effect`](@ref), [`report_date_effect`](@ref): effects to add to the result.
- `Convolution(delay)(cases)`: the reports to expect on each day.

## `complete`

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
For only the total of each day, use [`final_totals`](@ref).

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
- [`final_totals`](@ref): the total for each day, for one draw or many.
- [`reporting_table`](@ref): the table, from a line list.
- `logpdf(laws, table)`: the score of the counts that are known.

## `delay_on`

The delay of cases on one date, as a distribution over 0, 1, 2, ... days.

A case may never be reported, so this is ModifiedDistributions' `thin` of the delay of the cases that are, by the share that are.
Its chances are those in the column for `date` and sum to that share, and `rand` gives `missing` for a case that is never reported.

Everyone in a line list of reports has been reported, so use the delay given that, which is `get_dist(delay_on(delay, date))` with `get_dist` from ModifiedDistributions.
Where only the reports up to some date are listed, truncate that delay at the days there have been.

# Arguments
- `delay`: a delay by day, such as from [`weekday_effect`](@ref).
- `date`: one of its days.

# Examples

A case on a Friday, with fewer reports at weekends and one case in five never reported.

```jldoctest
julia> using ReportingDelays, Dates, Distributions, ModifiedDistributions

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 11);

julia> delay = weekday_effect([0.4, 0.24, 0.16], [0, 0, 0, 0, 0, -1, -1]; days);

julia> friday = delay_on(delay, Date(2026, 1, 9));

julia> round.(pdf.(friday, 0:2); digits = 3)
3-element Vector{Float64}:
 0.4
 0.142
 0.258
```

The same delay for a case that was reported.

```jldoctest
julia> using ReportingDelays, Dates, Distributions, ModifiedDistributions

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 11);

julia> delay = weekday_effect([0.4, 0.24, 0.16], [0, 0, 0, 0, 0, -1, -1]; days);

julia> reported = get_dist(delay_on(delay, Date(2026, 1, 9)));

julia> round.(pdf.(reported, 0:2); digits = 3)
3-element Vector{Float64}:
 0.5
 0.178
 0.322
```

# See also
- `Convolution(delay)(cases)`: the reports from the cases on every day.

## `final_totals`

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

## `known_counts`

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

## `released_on`

Hold every report until the next open day, such as counts published each Thursday or an office that closes at weekends.

Reports only come out on the days in `open`.
A report made on one of them comes out that day, and any other waits for the next.
With ``r_{i-1}`` and ``r_i`` two open days in a row, a case on day ``t`` comes out on ``r_i`` with the chance

```math
\sum_{s = r_{i-1} + 1}^{r_i} p_{t,\, s - t},
```

where ``p_{t,d}`` is the chance that it is reported ``d`` days later, and on no other date.

Patterns stack in the order things happen, so add effects on when reports are made, such as [`weekday_effect`](@ref), before this one.

# Arguments
- `delay`: the delay from the case to its report, as [`report_date_effect`](@ref) takes it, or the result of another pattern.
- `open`: when reports come out, either a day of the week, such as `Thursday` from Dates, or a vector of dates in order.
  The dates can be any distance apart.

# Keyword Arguments
- `days`: the dates of the cases, every day in order.
  A delay that already has a pattern keeps its own.
- `max_delay`: the longest delay in days from case to report, as for [`report_date_effect`](@ref).
  The wait for an open day comes on top.

# Returns
A [`ReportingDelays.DelayByDay`](@ref), with a chance of zero on every date that is not open.

With a day of the week, open days go on after the last of `days`, so every report comes out in the end.
`Convolution(delay)(cases)` stops at the last day, so it leaves out reports that come out later.
With a vector of dates, a report made after the last of them is lost.
It is not shared out over the open days, so the chances for that case sum to less than one.
List later dates too if you need them.

# Examples

An office is closed at weekends and on Monday 12 January, so a report made on Saturday 10 January waits until the Tuesday.

```jldoctest
julia> using ReportingDelays, Dates, Distributions

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 16);

julia> open = filter(d -> dayofweek(d) <= 5 && d != Date(2026, 1, 12), days);

julia> delay = released_on([0.5, 0.3, 0.2], open; days);

julia> friday = delay_on(delay, Date(2026, 1, 9));

julia> pdf.(friday, 0:4)
5-element Vector{Float64}:
 0.5
 0.0
 0.0
 0.0
 0.5
```

Cases on a Monday to a Thursday, released on Thursdays.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 8);

julia> delay = released_on([0.5, 0.3, 0.2], Thursday; days);

julia> delay.chances[1:4, :]
4×4 Matrix{Float64}:
 0.0  0.0  0.0  0.5
 0.0  0.0  0.8  0.0
 0.0  1.0  0.0  0.0
 1.0  0.0  0.0  0.0
```

The rest come out a week later, 8 days after a case on the Wednesday and 7 after one on the Thursday.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 8);

julia> delay = released_on([0.5, 0.3, 0.2], Thursday; days);

julia> delay.chances[8:9, :]
2×4 Matrix{Float64}:
 0.0  0.0  0.0  0.5
 0.0  0.0  0.2  0.0
```

For the expected total of each release alone, ComposableRecurrences sums the reports between releases, with `ends` the positions of the release dates in `days`.

```jldoctest
julia> using ReportingDelays, Dates, ComposableRecurrences

julia> days = Date(2026, 1, 5):Day(1):Date(2026, 1, 18);

julia> cases = fill(100, 14);

julia> ends = findall(dayofweek.(days) .== Thursday);

julia> totals = ComposableRecurrences.window_sums(
           Convolution([0.5, 0.3, 0.2])(cases), ends);

julia> totals ≈ Convolution(released_on([0.5, 0.3, 0.2], Thursday; days))(cases)[ends]
true
```

# See also
- [`weekday_effect`](@ref): fewer reports on some days, and not none.
- [`changed_on`](@ref): another delay from a date.
- `Convolution(delay)(cases)`: the reports to expect on each day.

## `report_date_effect`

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

## `report_dates`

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

## `reported_by`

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

## `reporting_table`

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

## `thin`

Say that only a share of cases are ever reported, for a delay that depends on the day of the case.

It is ModifiedDistributions' `thin`, which does the same for a distribution, with a share for every day or one for each.
A case on day ``t`` is reported after ``d`` days with the chance ``s_t\, p_{t,d}``, where ``s_t`` is the share and ``p_{t,d}`` the chance in `delay`.

The share goes by the day of the case.
For one that goes by the day of the report, such as a laboratory that can only do so many tests, use the `gain` of [`Convolution`](@ref).

Effects on when cases are reported do not change the share, so the order does not matter, unless the share is zero on some day.
Effects have nothing to act on then, so give them first.

# Arguments
- `delay`: a delay by day, such as from [`weekday_effect`](@ref).
- `share`: the share of cases ever reported, from 0 to 1, or a vector with one for each of the delay's days.
  It multiplies the share the delay already has.

# Returns
A [`ReportingDelays.DelayByDay`](@ref).

# Examples

Six in ten cases are reported, and from the third day on nine in ten.

```jldoctest
julia> using ReportingDelays, Dates

julia> days = Date(2026, 1, 9):Day(1):Date(2026, 1, 12);  # from a Friday

julia> delay = weekday_effect([0.5, 0.3, 0.2], [0, 0, 0, 0, 0, -1, -1]; days);

julia> some = thin(delay, [0.6, 0.6, 0.9, 0.9]);

julia> sum(some.chances; dims = 1)
1×4 Matrix{Float64}:
 0.6  0.6  0.9  0.9
```

# See also
- [`delay_on`](@ref): the delay of one day, with the same share.

## `weekday_effect`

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
