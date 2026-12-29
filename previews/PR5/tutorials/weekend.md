# Fewer reports at weekends

Many surveillance systems report fewer cases at weekends. This tutorial builds a delay with a weekend effect, shows what it does to the reports, and adds a public holiday.

```julia
using ReportingDelays, Distributions, Dates
using AlgebraOfGraphics, CairoMakie, DataFramesMeta
```

Besides ReportingDelays, this page loads Distributions, and AlgebraOfGraphics, CairoMakie and DataFramesMeta for the plots. [Set up](/tutorials/index#setup) shows how to get them.

## The delay before any effects

A case is reported after a log-normal delay with a median of 2.7 days. Cases and reports are both known to the day, and a report on the day of the case has a delay of 0. Cases rise and then fall over six weeks.

```julia
days = Date(2026, 1, 5):Day(1):Date(2026, 2, 15)
delay = LogNormal(1.0, 0.5)
cases = [400 * exp(-((t - 20) / 12)^2) for t in 1:length(days)]
draw(
    data((day = days, cases = cases)) * mapping(:day, :cases) * visual(Lines);
    axis = (xlabel = "Day of the case", ylabel = "Cases")
)
```

![](bypfstd.png){width=600px height=450px}

The curve is smooth, so any dips in the reports come from the reporting.

## A weekend effect

`weekday_effect` takes seven numbers, Monday first. Each one is added to the logit of the chance that a case not reported yet is reported on that day. At `-1.5`, a chance of one half on a weekday falls to about one in five.

```julia
weekend = [0, 0, 0, 0, 0, -1.5, -1.5]
weekly = weekday_effect(delay, weekend; days)
```

```ansi
DelayByDay: 0 to 13 days, for cases from 2026-01-05 to 2026-02-15
```

The delay now depends on the day of the case, and `delay_on` gives it for one date.

```julia
function delay_table(date, label)
    return DataFrame(
        delay = 0:10, chance = pdf.(delay_on(weekly, date), 0:10), day = label
    )
end
by_day = vcat(
    delay_table(Date(2026, 1, 19), "Case on a Monday"),
    delay_table(Date(2026, 1, 22), "Case on a Thursday")
)
draw(
    data(by_day) * mapping(:delay, :chance; layout = :day) * visual(BarPlot);
    axis = (xlabel = "Days from case to report", ylabel = "Chance")
)
```

![](qjcityo.png){width=600px height=450px}

A case on a Thursday is less likely to be reported two or three days later, as those days are the weekend, and is most often reported on the Monday, four days later.

## The reports to expect

`Convolution` turns the cases into the reports to expect on each day. The plain delay needs to know how many days to run for, here 0 to 14.

```julia
lines = vcat(
    DataFrame(
        day = days, reports = Convolution(weekly)(cases),
        delay = "With a weekend effect"
    ),
    DataFrame(
        day = days, reports = Convolution(delay; lags = 15)(cases),
        delay = "Without"
    )
)
draw(
    data(lines) * mapping(:day, :reports; color = :delay => "Delay") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Day of the report", ylabel = "Expected reports"),
    legend = (position = :bottom,)
)
```

![](omtohgv.png){width=600px height=450px}

With the effect, reports dip every weekend and catch up on Mondays, so the highest day is a Monday and not the day the plain delay gives.

## A public holiday

`report_date_effect` takes a function of the date, and an effect of `-Inf` closes a date. Here the office is closed on Monday 26 January, straight after a weekend. Effects add up, so the weekend and the holiday go in together.

```julia
holiday(date) = date == Date(2026, 1, 26) ? -Inf : 0.0
closed = report_date_effect(
    delay, date -> weekend[dayofweek(date)] + holiday(date); days
)

fortnight = Date(2026, 1, 19):Day(1):Date(2026, 2, 1)
compared = vcat(
    DataFrame(
        day = days, reports = Convolution(weekly)(cases), monday = "Open"
    ),
    DataFrame(
        day = days, reports = Convolution(closed)(cases), monday = "Closed"
    )
)
draw(
    data(@subset(compared, in.(:day, Ref(fortnight)))) *
        mapping(:day, :reports; color = :monday => "Monday 26 January") *
        visual(ScatterLines, linewidth = 2);
    axis = (xlabel = "Day of the report", ylabel = "Expected reports"),
    legend = (position = :bottom,)
)
```

![](sgpscbk.png){width=600px height=450px}

The reports missed on the Monday arrive on the Tuesday and the days after.
