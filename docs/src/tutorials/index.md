# [Tutorials](@id tutorials)

## A first example

A reporting delay is the time from a case, such as the start of symptoms, to its report.
`weekday_effect` makes reports less likely on some days of the week.

```@example first
using ReportingDelays, Distributions, Dates

days = Date(2026, 1, 5):Day(1):Date(2026, 2, 1)
delay = weekday_effect(LogNormal(1.0, 0.5), [0, 0, 0, 0, 0, -1, -1]; days)
```

`Convolution(delay)` turns cases into the reports to expect on each day, here from 100 cases a day.
Reports start from the third week, so that those of earlier cases are counted.

```@example first
using AlgebraOfGraphics, CairoMakie

reports = Convolution(delay)(fill(100, 28); start = 15)
draw(
    data((day = days[15:28], reports = reports)) * mapping(:day, :reports) *
        visual(ScatterLines, linewidth = 2);
    axis = (xlabel = "Day of the report", ylabel = "Expected reports")
)
```

Reports dip every weekend and catch up on Mondays, though cases are the same every day.

## Where to go next

With daily counts, start with [fitting daily counts with weekend effects](@ref counts), which works back from the reports to the cases on each day.
With a row for each person, start with [fitting a delay to a line list](@ref linelist), which estimates a delay and its weekend effects while reports are still coming in.

The other pages each show one pattern, in any order:

- [Fewer reports at weekends](@ref weekend) looks at a weekend effect up close and adds a public holiday.
- [A delay that changed on a date](@ref changed) switches to faster reporting part of the way through.
- [Counts published once a week](@ref batch) holds reports for a weekly release, and for an office that closes at weekends.
- [Reports that are later withdrawn](@ref withdrawn) works out the reports added and removed on each day.

For more:

- Full interface: [Public API](@ref public-api).
- Problems and questions: open an issue on the [GitHub repository](https://github.com/EpiAware/ReportingDelays.jl).
