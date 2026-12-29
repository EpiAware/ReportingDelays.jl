# Counts published once a week

Some systems collect reports every day but publish them once a week. This tutorial holds reports until each Thursday, and then skips a week.

```julia
using ReportingDelays, Distributions, Dates
using AlgebraOfGraphics, CairoMakie, DataFramesMeta
```

Besides ReportingDelays, this page loads Distributions, and AlgebraOfGraphics, CairoMakie and DataFramesMeta for the plots. [Set up](/tutorials/index#setup) shows how to get them.

## From a report to its release

Reports are made after a median of 2.7 days, with fewer at weekends, and wait for the next Thursday. Patterns stack in the order things happen, so the weekend effect comes first.

```julia
days = Date(2026, 1, 5):Day(1):Date(2026, 2, 15)
made = weekday_effect(LogNormal(1.0, 0.5), [0, 0, 0, 0, 0, -1, -1]; days)
published = released_on(made, Thursday)
```

```ansi
DelayByDay: 0 to 19 days, for cases from 2026-01-05 to 2026-02-15
```

The delay to publication depends on the day of the case.

```julia
function delay_table(date, label)
    return DataFrame(
        delay = 0:16, chance = pdf.(delay_on(published, date), 0:16),
        day = label
    )
end
by_day = vcat(
    delay_table(Date(2026, 1, 19), "Case on a Monday"),
    delay_table(Date(2026, 1, 21), "Case on a Wednesday")
)
draw(
    data(by_day) * mapping(:delay, :chance; layout = :day) * visual(BarPlot);
    axis = (xlabel = "Days from case to publication", ylabel = "Chance")
)
```

![](mcvwkjb.png){width=600px height=450px}

A case on a Monday makes that week's release, three days later, more often than a case on a Wednesday, which has only a day. Most of the Wednesday cases wait for the release after it.

## Reports made and reports published

Take cases that grow by 3% a day.

```julia
cases = [100 * exp(0.03 * t) for t in 1:length(days)]
daily = DataFrame(day = days, reports = Convolution(made)(cases))
weekly = DataFrame(day = days, reports = Convolution(published)(cases))
draw(
    data(@subset(weekly, :reports .> 0)) * mapping(:day, :reports) *
        visual(BarPlot, color = :grey70) +
        data(daily) * mapping(:day, :reports) * visual(Lines, linewidth = 2);
    axis = (xlabel = "Day", ylabel = "Expected reports")
)
```

![](bmsizvb.png){width=600px height=450px}

Each bar is centred on a release and holds the reports made since the one before, shown by the line. The reports made after the last Thursday have not been published yet.

## A week without a release

Give the dates when releases are not every week. Here nothing comes out on 22 January.

```julia
thursdays = Date(2026, 1, 8):Day(7):Date(2026, 2, 12)
releases = filter(!=(Date(2026, 1, 22)), thursdays)
skipped = released_on(made, releases)

both = vcat(
    DataFrame(
        day = days, reports = Convolution(published)(cases),
        name = "Every Thursday"
    ),
    DataFrame(
        day = days, reports = Convolution(skipped)(cases),
        name = "One week skipped"
    )
)
draw(
    data(@subset(both, :reports .> 0)) *
        mapping(:day, :reports; row = :name) * visual(BarPlot);
    axis = (xlabel = "Day", ylabel = "Expected reports")
)
```

![](bcujsdn.png){width=600px height=450px}

The release after the gap holds two weeks of reports. With a list of dates, reports made after the last one are never published, so list later releases as well if you need them.

## An office that closes at weekends

The dates can be any that reports come out on. Here they are the weekdays, less a public holiday on Monday 19 January.

```julia
listed = first(days):Day(1):(last(days) + Day(14))
holiday = Date(2026, 1, 19)
open_days = filter(d -> dayofweek(d) <= 5 && d != holiday, listed)
office = released_on(LogNormal(1.0, 0.5), open_days; days)

fortnight = Date(2026, 1, 12):Day(1):Date(2026, 1, 25)
out = DataFrame(day = days, reports = Convolution(office)(cases))
draw(
    data(@subset(out, in.(:day, Ref(fortnight)))) *
        mapping(:day, :reports) * visual(BarPlot);
    axis = (xlabel = "Day of the report", ylabel = "Expected reports")
)
```

![](znybvoy.png){width=600px height=450px}

Nothing comes out on a closed day, and what was held back comes out on the next open one, so the Tuesday after the holiday has three extra days of reports.
