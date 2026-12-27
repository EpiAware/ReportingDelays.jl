# # [Fewer reports at weekends](@id weekend)
#
# Many surveillance systems report fewer cases at weekends.
# This tutorial builds a delay with a weekend effect, compares it with
# simulated reports, and adds a public holiday.

using ReportingDelays, Distributions, Dates
using AlgebraOfGraphics, CairoMakie, DataFramesMeta, StableRNGs

# ## The delay before any effects
#
# A case is reported after a log-normal delay with a median of 2.7 days.
# Cases and reports are both known to the day, and a report on the day of the
# case has a delay of 0.
# Cases rise and then fall over six weeks.

days = Date(2026, 1, 5):Day(1):Date(2026, 2, 15)
delay = LogNormal(1.0, 0.5)
cases = [round(Int, 400 * exp(-((t - 20) / 12)^2)) for t in 1:length(days)]
nothing #hide

# ## A weekend effect
#
# `weekday_effect` takes seven numbers, Monday first.
# Each one is added to the logit of the chance that a case not reported yet is
# reported on that day.
# At `-1.5`, a chance of one half on a weekday falls to about one in five.

weekend = [0, 0, 0, 0, 0, -1.5, -1.5]
weekly = weekday_effect(delay, weekend; days)

# The delay now depends on the day of the case.

function delay_table(d, day, label)
    chances = d.chances[:, findfirst(d.days .== day)]
    return DataFrame(
        delay = 0:(length(chances) - 1), chance = chances, day = label
    )
end
by_day = vcat(
    delay_table(weekly, Date(2026, 1, 19), "Case on a Monday"),
    delay_table(weekly, Date(2026, 1, 22), "Case on a Thursday")
)
draw(
    data(@subset(by_day, :delay .<= 10)) *
        mapping(:delay, :chance; layout = :day) * visual(BarPlot);
    axis = (xlabel = "Days from case to report", ylabel = "Chance")
)

# A case on a Thursday is less likely to be reported two or three days later, as
# those days are the weekend, and is most often reported on the Monday, four days
# later.

# ## Simulated reports
#
# To check this, simulate the cases one at a time.
# Every day, a case not reported yet is reported with the chance that the delay
# gives for that day, changed by the weekend effect.

function simulate_reports(rng, days, cases, delay, weekend)
    ## The chance of a report on each day, given none before.
    p = [
        mean(u -> cdf(delay, d + 1 - u) - cdf(delay, d - u), 0.005:0.01:1)
            for d in 0:13
    ]
    hazard = [p[d] / sum(p[d:end]) for d in eachindex(p)]
    reports = zeros(Int, length(days))
    for t in eachindex(days), _ in 1:cases[t]
        for d in eachindex(p)
            effect = weekend[dayofweek(days[t] + Day(d - 1))]
            odds = hazard[d] / (1 - hazard[d]) * exp(effect)
            reported = d == length(p) || rand(rng) < odds / (1 + odds)
            reported || continue
            t + d - 1 <= length(days) && (reports[t + d - 1] += 1)
            break
        end
    end
    return reports
end
reports = simulate_reports(StableRNG(1), days, cases, delay, weekend)
nothing #hide

# `expected` gives the reports to expect on each day from the cases.

lines = vcat(
    DataFrame(
        day = days, reports = expected(weekly, cases),
        delay = "With a weekend effect"
    ),
    DataFrame(
        day = days, reports = expected(delay, cases),
        delay = "Without"
    )
)
simulated = DataFrame(day = days, reports = reports)
draw(
    data(simulated) * mapping(:day, :reports) *
        visual(Scatter, color = :grey40) +
        data(lines) * mapping(:day, :reports; color = :delay => "Delay") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Day of the report", ylabel = "Reports"),
    legend = (position = :bottom,)
)

# The simulated reports, as points, dip every weekend and catch up on Mondays.
# The delay with a weekend effect follows them, and the plain delay does not.

# ## A public holiday
#
# `report_date_effect` takes a function of the date, and can start from a delay
# that already has effects.
# An effect of `-Inf` means no reports at all.

holiday(date) = date == Date(2026, 1, 26) ? -Inf : 0.0
closed = report_date_effect(weekly, holiday)

# The office is closed on Monday 26 January, straight after a weekend.

fortnight = Date(2026, 1, 19):Day(1):Date(2026, 2, 1)
compared = vcat(
    DataFrame(
        day = days, reports = expected(weekly, cases), monday = "Open"
    ),
    DataFrame(
        day = days, reports = expected(closed, cases), monday = "Closed"
    )
)
draw(
    data(@subset(compared, in.(:day, Ref(fortnight)))) *
        mapping(:day, :reports; color = :monday => "Monday 26 January") *
        visual(ScatterLines, linewidth = 2);
    axis = (xlabel = "Day of the report", ylabel = "Expected reports"),
    legend = (position = :bottom,)
)

# The reports missed on the Monday arrive on the Tuesday and the days after.
