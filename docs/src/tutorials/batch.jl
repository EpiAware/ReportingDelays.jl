# # [Counts published once a week](@id batch)
#
# Some systems collect reports every day but publish them once a week.
# This tutorial holds reports until each Thursday, and then skips a week.

using ReportingDelays, Distributions, Dates
using AlgebraOfGraphics, CairoMakie, DataFramesMeta

# ## From a report to its release
#
# Reports are made after a median of 2.7 days, with fewer at weekends, and wait
# for the next Thursday.
# Patterns stack in the order things happen, so the weekend effect comes first.

days = Date(2026, 1, 5):Day(1):Date(2026, 2, 15)
made = weekday_effect(LogNormal(1.0, 0.5), [0, 0, 0, 0, 0, -1, -1]; days)
published = weekly_batch(made; released = Thursday)

# The delay to publication depends on the day of the case.

function delay_table(d, day, label)
    chances = d.chances[:, findfirst(d.days .== day)]
    return DataFrame(
        delay = 0:(length(chances) - 1), chance = chances, day = label
    )
end
by_day = vcat(
    delay_table(published, Date(2026, 1, 19), "Case on a Monday"),
    delay_table(published, Date(2026, 1, 21), "Case on a Wednesday")
)
draw(
    data(@subset(by_day, :delay .<= 16)) *
        mapping(:delay, :chance; layout = :day) * visual(BarPlot);
    axis = (xlabel = "Days from case to publication", ylabel = "Chance")
)

# A case on a Monday makes that week's release, three days later, more often
# than a case on a Wednesday, which has only a day.
# Most of the Wednesday cases wait for the release after it.

# ## Reports made and reports published
#
# Take cases that grow by 3% a day.

cases = [100 * exp(0.03 * t) for t in 1:length(days)]
daily = DataFrame(day = days, reports = expected(made, cases))
weekly = DataFrame(day = days, reports = expected(published, cases))
draw(
    data(@subset(weekly, :reports .> 0)) * mapping(:day, :reports) *
        visual(BarPlot, color = :grey70) +
        data(daily) * mapping(:day, :reports) * visual(Lines, linewidth = 2);
    axis = (xlabel = "Day", ylabel = "Expected reports")
)

# Each bar is centred on a release and holds the reports made since the one
# before, shown by the line.
# The reports made after the last Thursday have not been published yet.

# ## A week without a release
#
# Give the dates when releases are not every week.
# Here nothing comes out on 22 January.

thursdays = Date(2026, 1, 8):Day(7):Date(2026, 2, 12)
releases = filter(!=(Date(2026, 1, 22)), thursdays)
skipped = weekly_batch(made; released = releases)

both = vcat(
    DataFrame(
        day = days, reports = expected(published, cases),
        name = "Every Thursday"
    ),
    DataFrame(
        day = days, reports = expected(skipped, cases),
        name = "One week skipped"
    )
)
draw(
    data(@subset(both, :reports .> 0)) *
        mapping(:day, :reports; row = :name) * visual(BarPlot);
    axis = (xlabel = "Day", ylabel = "Expected reports")
)

# The release after the gap holds two weeks of reports.
# With a list of dates, reports made after the last one are never published, so
# list later releases as well if you need them.
