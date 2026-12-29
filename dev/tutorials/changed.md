# A delay that changed on a date

Reporting can speed up or slow down, for example when a laboratory changes how it works. This tutorial switches from a slow delay to a fast one and shows what that does to the reports.

```julia
using ReportingDelays, Distributions, Dates
using AlgebraOfGraphics, CairoMakie, DataFramesMeta
```

Besides ReportingDelays, this page loads Distributions, and AlgebraOfGraphics, CairoMakie and DataFramesMeta for the plots. [Set up](/tutorials/index#setup) shows how to get them.

## Two delays and a date

Until 26 January the median delay is 4.5 days, and from then on it is 1.6 days.

```julia
days = Date(2026, 1, 5):Day(1):Date(2026, 2, 15)
slow = LogNormal(1.5, 0.5)
fast = LogNormal(0.5, 0.5)
change = Date(2026, 1, 26)
delay = changed_on(slow, change => fast; days)
```

```ansi
DelayByDay: 0 to 22 days, for cases from 2026-01-05 to 2026-02-15
```

The change goes by the day of the case. A case on 25 January still has the slow delay, even though most cases of that day are reported after the change.

## What the reports look like

Take a steady 100 cases a day. Reports start from the third week, so that those of earlier cases are counted.

```julia
cases = fill(100, length(days))
steady = (
    day = days[15:end], reports = Convolution(delay)(cases; start = 15),
)
draw(
    data(steady) * mapping(:day, :reports) *
        visual(ScatterLines, linewidth = 2) +
        data((day = [change],)) * mapping(:day) *
        visual(VLines, linestyle = :dash, color = :grey);
    axis = (xlabel = "Day of the report", ylabel = "Expected reports")
)
```

![](iioiegq.png){width=600px height=450px}

Reports rise after the change, marked by the dashed line, though there are no more cases than before. Late reports of old cases arrive at the same time as quick reports of new ones. Read without the delay, this would look like an outbreak.

## With a weekend effect

Effects by report date are added to the result, as for any other delay. They act on every report, before and after the change.

```julia
weekend = [0, 0, 0, 0, 0, -1, -1]
both = weekday_effect(delay, weekend)

compared = vcat(
    DataFrame(
        day = days[15:end], effect = "None",
        reports = Convolution(delay)(cases; start = 15)
    ),
    DataFrame(
        day = days[15:end], effect = "Weekend",
        reports = Convolution(both)(cases; start = 15)
    )
)
draw(
    data(compared) * mapping(:day, :reports; color = :effect => "Effect") *
        visual(ScatterLines, linewidth = 2);
    axis = (xlabel = "Day of the report", ylabel = "Expected reports"),
    legend = (position = :bottom,)
)
```

![](trovhse.png){width=600px height=450px}

The rise after the change is still there, with a dip each weekend on top.

## With a share reported that changed too

Say that half of cases were ever reported before the change and 8 in 10 after. `thin` takes one share, or one for each day of the case.

```julia
share = [day < change ? 0.5 : 0.8 for day in days]
some = thin(delay, share)

reported = vcat(
    DataFrame(
        day = days[15:end], share = "All",
        reports = Convolution(delay)(cases; start = 15)
    ),
    DataFrame(
        day = days[15:end], share = "Half, then 8 in 10",
        reports = Convolution(some)(cases; start = 15)
    )
)
draw(
    data(reported) *
        mapping(:day, :reports; color = :share => "Share reported") *
        visual(ScatterLines, linewidth = 2);
    axis = (xlabel = "Day of the report", ylabel = "Expected reports"),
    legend = (position = :bottom,)
)
```

![](mvfbeup.png){width=600px height=450px}

Reports settle at the share times the 100 cases a day. The faster delay gives a rise that passes, and the larger share one that stays.
