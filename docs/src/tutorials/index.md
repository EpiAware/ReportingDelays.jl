# [Tutorials](@id tutorials)

## A first example

A reporting delay is the time from an event, such as the start of symptoms, to its report.
`weekday_effect` makes reports less likely on some days of the week.

```@example first
using ReportingDelays, Distributions, Dates

days = Date(2026, 1, 5):Day(1):Date(2026, 2, 1)
delay = weekday_effect(LogNormal(1.0, 0.5), [0, 0, 0, 0, 0, -1, -1]; days)
```

`expected` gives the reports to expect on each day, here from 100 cases a day.

```@example first
using AlgebraOfGraphics, CairoMakie

reports = expected(delay, fill(100, length(days)))
draw(
    data((day = days, reports = reports)) * mapping(:day, :reports) *
        visual(ScatterLines, linewidth = 2);
    axis = (xlabel = "Day of the report", ylabel = "Expected reports")
)
```

Reports build up over the first days, as cases before the first day are not counted, and then dip every weekend.

## Where to go next

- [Fewer reports at weekends](@ref weekend) compares a weekend effect with simulated reports and adds a public holiday.
- [A delay that changed on a date](@ref changed) switches to faster reporting part of the way through.
- [Counts published once a week](@ref batch) holds reports for a weekly release, with one week skipped.
- Full interface: [Public API](@ref public-api).
- Problems and questions: open an issue on the [GitHub repository](https://github.com/EpiAware/ReportingDelays.jl).
