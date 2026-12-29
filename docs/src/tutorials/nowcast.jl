# # [Nowcasting from a line list](@id nowcast)
#
# The latest cases are always too few, as some have not been reported yet.
# A nowcast says how many there will be.
# This tutorial makes one from a line list, with fewer reports at weekends.

using ReportingDelays, Distributions, Dates, Random
using ComposableTimeSeries: RandomWalk
using DistributionsInference: to_wren, with_priors
using Wren, VarNames, Enzyme
using AlgebraOfGraphics, CairoMakie, DataFramesMeta

# Besides ReportingDelays, this page loads:
#
# - Distributions, for the delay and the counts.
# - ComposableTimeSeries, for how cases change from day to day.
# - DistributionsInference, Wren, VarNames and Enzyme, to fit the model.
# - AlgebraOfGraphics, CairoMakie and DataFramesMeta, for the plots.
#
# [Set up](@ref setup) shows how to get them.

# ## A line list
#
# The line list is made up, so that the nowcast can be checked.
# It has a row for each person, over 40 days.

days = Date(2026, 1, 5):Day(1):Date(2026, 2, 13)
today = last(days)

function by_weekday(law, weekend)
    return weekday_effect(
        truncated(law; upper = 14),
        [0, 0, 0, 0, 0, weekend, weekend]; days, max_delay = 14
    )
end

rng = Xoshiro(1)
true_delay = by_weekday(LogNormal(1.2, 0.5), -1.2)
final = [rand(rng, Poisson(80 * exp(0.6 * sin(t / 7)))) for t in 1:40]
people = DataFrame(
    [
        (case = day, report = day + Day(rand(rng, delay_on(true_delay, day))))
            for (day, n) in zip(days, final) for _ in 1:n
    ]
)
nothing #hide

# `final` is the number of cases on each day, once all are reported.

# ## Count the reports
#
# `reporting_table` counts the reports by the day of the case and the days until
# the report.
# `today` is the last date that reports are known for, and later ones are
# ignored.

table = reporting_table(
    people.case, people.report; today, max_delay = 14, days
)

# It has a row for each delay and a column for each day.
# A count that is not known yet is `missing`, and not 0.

so_far = [sum(skipmissing(column)) for column in eachcol(table)]
bars = data((day = days, cases = so_far)) * mapping(:day, :cases) *
    visual(BarPlot, color = :grey70)
truth = data((day = days, cases = final)) * mapping(:day, :cases) *
    visual(Lines, linestyle = :dash)
axis = (xlabel = "Day of the case", ylabel = "Cases")
draw(bars + truth; axis)

# The bars are the reports so far, and the dashed line is the final number.
# The bars fall away over the last week, though cases do not.

# ## The model
#
# Two parts come ready made: cases follow a random walk on the log scale, and the
# delay is a log-normal with unknown parameters.

cases = to_wren(
    RandomWalk(); length = length(days), history = [Normal(4, 1)],
    priors = (; σ = truncated(Normal(0, 0.2); lower = 0))
)
delay = to_wren(
    with_priors(
        LogNormal(1.0, 0.5);
        mu = Normal(1.0, 0.5), sigma = LogNormal(-0.7, 0.4)
    )
)
nothing #hide

# The expected counts are the chances of each delay times the cases of each day.
# `logpdf` scores the known counts and skips the others.

@wren function nowcast(cases, delay, table)
    log_cases = trend ~ cases
    law = to_report ~ delay
    weekend ~ Normal(0, 1)
    chances = by_weekday(law, weekend).chances
    @track expected = chances .* exp.(log_cases)'
    @addloglikelihood logpdf(Poisson.(expected), table)
end

chain = Wren.nuts(
    Xoshiro(1), nowcast(cases, delay, table), 500, 1;
    init = Xoshiro(1), progress = false
);

# `chain` holds 500 draws of the expected counts, with the delay and the weekend
# effect behind them.
#
# To fit the delay alone, with no model of cases, use
# `logpdf(by_weekday(law, weekend), table)` as the score.

# ## The nowcast
#
# `complete` takes the same distributions, keeps the known counts and draws the
# others.
# Each draw of the fit gives a total for every day.

totals = [
    vec(sum(complete(Xoshiro(i), Poisson.(expected), table); dims = 1))
        for (i, expected) in enumerate(chain[@vn(expected)])
]
at = reduce(hcat, totals)
band = DataFrame(
    day = days, lower = quantile.(eachrow(at), 0.05),
    upper = quantile.(eachrow(at), 0.95)
)
draw(
    bars + data(band) * mapping(:day, :lower, :upper) *
        visual(Band, color = (:steelblue, 0.5)) + truth;
    axis
)

# The band holds 90% of the nowcasts and widens towards today, when almost
# nothing has been reported.
# Older days are complete, so their band has closed.

# ## Other forms of data
#
# These lines go before `reporting_table`, with a `DataFrame` called `df`.
#
# **Counts and not people.**
# Give the number of new reports in each row as a third column:
#
# ```julia
# reporting_table(df.case, df.report, df.new; today, max_delay = 14)
# ```
#
# **Running totals.**
# Turn them into new reports first:
#
# ```julia
# @chain df begin
#     @orderby(:case, :report)
#     @groupby(:case)
#     @transform(:new = diff([0; :total]))
# end
# ```
#
# **Totals that fall when reports are withdrawn.**
# Put this in place of the `@transform` line above.
# It moves each correction back to the reports it corrects, and keeps the last
# total:
#
# ```julia
# @transform(:new = diff([0; reverse(accumulate(min, reverse(:total)))]))
# ```
#
# It uses later reports, so leave out those after `today` first.
# To model the withdrawals themselves, make a table of the reports added and one
# of those removed, as in [reports that are later withdrawn](@ref withdrawn).
#
# **Groups.**
# Make a table for each group, with the same days.
# The scores of the groups add up in one model.
#
# ```julia
# @by(
#     df, :place,
#     :table = Ref(
#         reporting_table(:case, :report; today, max_delay = 14, days)
#     )
# )
# ```
#
# **The data as they were.**
# An earlier `today` gives the table as it stood on that date, to see how a
# nowcast would have done.
#
# `reporting_table` counts by day and not by week, and a report with no case date
# is only counted as left out.

# ## Related work
#
# [epinowcast](https://package.epinowcast.org/) fits models like this one in R,
# and [baselinenowcast](https://baselinenowcast.epinowcast.org/) makes nowcasts
# from the table alone, with no fitted model.
# Their data steps shaped `reporting_table`.
# epinowcast counts the day of the case in its `max_delay`, so its 15 is 14 here.
