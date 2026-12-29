# # [Fitting daily counts with weekend effects](@id counts)
#
# Most data are a count of reports for each day.
# This tutorial works back from those counts to the cases on each day, with fewer
# reports at weekends.

using ReportingDelays, Distributions, Dates, LinearAlgebra, Random
using ComposableTimeSeries: RandomWalk, simulate
using ReparameterisedDistributions: reparameterise
using Wren, VarNames, Enzyme
using AlgebraOfGraphics, CairoMakie, DataFramesMeta

# Besides ReportingDelays, this page loads:
#
# - Distributions and ReparameterisedDistributions, for the delay and the counts.
# - ComposableTimeSeries, for how cases change from day to day.
# - Wren, VarNames and Enzyme, to fit the model.
# - AlgebraOfGraphics, CairoMakie and DataFramesMeta, for the plots.
#
# [Set up](@ref setup) shows how to get them.

# ## Cases and reports
#
# The reports run for six weeks.
# The first ones come from earlier cases, so cases start 13 days before, the
# longest delay, and the model fits those days too.

reported = Date(2026, 1, 19):Day(1):Date(2026, 3, 1)
days = (first(reported) - Day(13)):Day(1):last(reported)

function expected_reports(cases, saturday, sunday)
    delay = weekday_effect(
        LogNormal(1.0, 0.5), [0, 0, 0, 0, 0, saturday, sunday];
        days, max_delay = 13
    )
    return Convolution(delay)(cases; start = 14)
end
nothing #hide

# `expected_reports` gives the reports to expect on each day, for any cases and
# weekend effects.
# The delay before the weekend effects is held fixed.
# Counts by day of report say little about it on their own, so it comes from
# elsewhere, such as [a line list](@ref linelist).
#
# The counts vary more than a Poisson, by an amount set by `overdispersion`.
# With `check_args = false`, a step of the sampler to cases too large for the
# computer is rejected instead of stopping the fit with an error.

function counts(mean, overdispersion)
    return reparameterise(
        NegativeBinomial; mean, overdispersion, check_args = false
    )
end

true_cases = [300 * exp(-((t - 35) / 13)^2) + 20 for t in 1:length(days)]
reports = rand.(
    Xoshiro(1), counts.(expected_reports(true_cases, -1.0, -1.5), 0.02)
)
nothing #hide

# `reports` are the data, and the model does not see `true_cases`.

# ## The model
#
# Cases follow a random walk on the log scale, built from a step for each day.
# `@track` keeps the cases and the expected reports of each draw.

function walk(start, sd, steps)
    log_cases = simulate(
        RandomWalk(), (; σ = sd), steps; history = [start]
    )
    return exp.(log_cases)
end
nothing #hide

# A small `sd` keeps the cases of one day close to those of the day before.

@wren function counts_model(reports, n)
    start ~ Normal(3, 1)
    sd ~ LogNormal(-2, 0.5)
    steps ~ MvNormal(zeros(n), 1.0I)
    saturday ~ Normal(0, 1)
    sunday ~ Normal(0, 1)
    overdispersion ~ LogNormal(-3, 1)
    @track cases = walk(start, sd, steps)
    @track expected = expected_reports(cases, saturday, sunday)
    laws = counts.(expected, overdispersion)
    @addloglikelihood sum(logpdf.(laws, reports))
end
nothing #hide

# The model has the same steps as the simulation, with a prior for each unknown.

chain = Wren.nuts(
    Xoshiro(1), counts_model(reports, length(days)), 500, 1;
    init = Xoshiro(1), progress = false
);

# `chain` holds 500 draws of the cases, the effects and the overdispersion.

# ## The reports

function band(day, draws)
    at = reduce(hcat, draws)
    return DataFrame(
        day = day, lower = quantile.(eachrow(at), 0.05),
        upper = quantile.(eachrow(at), 0.95)
    )
end
ribbon = mapping(:day, :lower, :upper) * visual(Band, alpha = 0.5)

draws = [
    rand.(Xoshiro(i), counts.(expected, overdispersion)) for
        (i, (expected, overdispersion)) in enumerate(
            zip(chain[@vn(expected)], chain[@vn(overdispersion)])
        )
]
draw(
    data(band(reported, draws)) * ribbon +
        data((day = reported, reports = reports)) *
        mapping(:day, :reports) * visual(Scatter);
    axis = (xlabel = "Day of the report", ylabel = "Reports"),
    figure = (figure_padding = 40,)
)

# The points are the data and the band holds 90% of the counts drawn from the fit.
# It follows the drop each weekend and the catch-up each Monday.

# ## The cases

draw(
    data(band(days, vec(chain[@vn(cases)]))) * ribbon +
        data((day = days, cases = true_cases)) * mapping(:day, :cases) *
        visual(Lines, linestyle = :dash);
    axis = (xlabel = "Day of the case", ylabel = "Cases"),
    figure = (figure_padding = 40,)
)

# The band is the fit and the dashed line is the truth.
# The weekend pattern is gone, as it came from the reporting.
# The band widens over the last days, as most of those cases have not been
# reported yet.

# ## Counts by day of the case
#
# Some data count each case on its own day and not on the day of its report.
# The last days of such counts are still filling in.
# `reported_by` gives the share of each day's cases reported by a date, and the
# cases times that share are the counts to expect so far.

today = last(days)
delay = weekday_effect(LogNormal(1.0, 0.5), [0, 0, 0, 0, 0, -1.0, -1.5]; days)
known = reported_by(delay, today)
so_far = rand.(Xoshiro(2), Poisson.(true_cases .* known))

lines = vcat(
    DataFrame(day = days, cases = true_cases, name = "In the end"),
    DataFrame(day = days, cases = true_cases .* known, name = "So far")
)
draw(
    data(lines) * mapping(:day, :cases; color = :name => "Expected") *
        visual(Lines, linewidth = 2) +
        data((day = days, cases = so_far)) * mapping(:day, :cases) *
        visual(Scatter);
    axis = (xlabel = "Day of the case", ylabel = "Cases"),
    figure = (figure_padding = 40,), legend = (position = :bottom,)
)

# The points are the counts so far, and they fall away faster than the cases.
# A model that multiplies its cases by `known` is compared with them fairly.
