# # [A delay that changed on a date](@id changed)
#
# Reporting can speed up or slow down, for example when a laboratory changes how
# it works.
# This tutorial switches from a slow delay to a fast one and shows what that does
# to the reports.

using ReportingDelays, Distributions, Dates
using AlgebraOfGraphics, CairoMakie, DataFramesMeta

# ## Two delays and a date
#
# Until 26 January the median delay is 4.5 days, and from then on it is 1.6 days.

days = Date(2026, 1, 5):Day(1):Date(2026, 2, 15)
slow = LogNormal(1.5, 0.5)
fast = LogNormal(0.5, 0.5)
change = Date(2026, 1, 26)
delay = changed_on(slow, change => fast; days)

# The change goes by the day of the case.
# A case on 25 January still has the slow delay, even though most cases of that
# day are reported after the change.

# ## What the reports look like
#
# Take a steady 100 cases a day.
# The first two weeks are given as `history`, so that their reports are counted.

before, shown = fill(100, 14), fill(100, length(days) - 14)
steady = (
    day = days[15:end], reports = expected(delay, shown; history = before),
)
draw(
    data(steady) * mapping(:day, :reports) *
        visual(ScatterLines, linewidth = 2) +
        data((day = [change],)) * mapping(:day) *
        visual(VLines, linestyle = :dash, color = :grey);
    axis = (xlabel = "Day of the report", ylabel = "Expected reports")
)

# Reports rise after the change, marked by the dashed line, though there are no
# more cases than before.
# Late reports of old cases arrive at the same time as quick reports of new ones.
# Read without the delay, this would look like an outbreak.

# ## With a weekend effect
#
# Effects by report date are added to the result, as for any other delay.
# They act on every report, before and after the change.

weekend = [0, 0, 0, 0, 0, -1, -1]
both = weekday_effect(delay, weekend)

compared = vcat(
    DataFrame(
        day = days[15:end], effect = "None",
        reports = expected(delay, shown; history = before)
    ),
    DataFrame(
        day = days[15:end], effect = "Weekend",
        reports = expected(both, shown; history = before)
    )
)
draw(
    data(compared) * mapping(:day, :reports; color = :effect => "Effect") *
        visual(ScatterLines, linewidth = 2);
    axis = (xlabel = "Day of the report", ylabel = "Expected reports"),
    legend = (position = :bottom,)
)

# The rise after the change is still there, with a dip each weekend on top.
