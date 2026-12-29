# ReportingDelays

Build reporting delays that change with the date, such as fewer reports at weekends, and fit them inside your own model.

## Why ReportingDelays?
- Case counts are shaped by how cases are reported: they dip at weekends, jump after a holiday, and rise when reporting gets faster.

- A delay that is the same every day puts these patterns down to the epidemic.

- Here the delay carries them, each pattern is one line, and patterns can be put together.

- The result goes into your own model, as gradients work with the main automatic differentiation packages.

## Installation

The example below also uses Distributions, and AlgebraOfGraphics and CairoMakie for the plot. With Julia 1.13 or later:

```julia
using Pkg
Pkg.add(url = "https://github.com/EpiAware/ReportingDelays.jl")
Pkg.add(["Distributions", "AlgebraOfGraphics", "CairoMakie"])
```

With Julia 1.12, or to run the tutorials, clone the repository and use its docs environment, which has every package that the README and tutorials load:

```sh
git clone https://github.com/EpiAware/ReportingDelays.jl
cd ReportingDelays.jl
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs
```

## Getting started

Take 100 cases a day, reported after about three days, by a team that reports less at weekends.

```julia
using ReportingDelays, Distributions, Dates

days = Date(2026, 1, 5):Day(1):Date(2026, 2, 1)
weekend = [0, 0, 0, 0, 0, -1, -1]  # Monday first
delay = weekday_effect(LogNormal(1.0, 0.5), weekend; days)
```

```ansi
DelayByDay: 0 to 13 days, for cases from 2026-01-05 to 2026-02-01
```

Each effect is added to the logit of the chance that a case not reported yet is reported on that day, so `-1` makes a report less likely and `0` changes nothing. `Convolution(delay)` turns cases into the reports to expect on each day. Here they start from the third week, so that the reports of earlier cases are counted.

```julia
using AlgebraOfGraphics, CairoMakie

reports = Convolution(delay)(fill(100, 28); start = 15)
draw(
    data((day = days[15:28], reports = reports)) * mapping(:day, :reports) *
        visual(ScatterLines);
    axis = (xlabel = "Day of the report", ylabel = "Expected reports")
)
```

![](buprnhc.png){width=600px height=450px}

Cases are the same every day, but reports halve each weekend and are at their highest on Mondays, when the delayed ones arrive.

Other patterns work the same way, and take the result of one another:
- `report_date_effect` changes reporting on given dates, such as a public holiday.

- `changed_on` switches to another delay from a date.

- `released_on` holds reports until the next open day, such as a weekly release.

- `thin` says that only a share of cases are ever reported.

`reported_by` gives the share of each day's cases that are reported by a date, for counts that are still filling in. For a nowcast, `reporting_table` counts the reports in a line list by day and delay, and `complete` draws those still to come.

If your data have a row for each person, with the days of the case and the report, `delay_on` gives the delay of a case on one date as a Distributions.jl distribution.

The [tutorials](/tutorials/index#tutorials) start with fitting daily counts, and others fit a delay to a line list and make a nowcast from one.

## Related packages
- [ModifiedDistributions.jl](https://modifieddistributions.epiaware.org/dev/) applies the effects to the hazard of the delay.

- [ComposableRecurrences.jl](https://composablerecurrences.epiaware.org/dev/) turns a delay into daily chances, and its `Convolution` turns cases into reports.

- [CensoredDistributions.jl](https://censoreddistributions.epiaware.org/stable/) allows for events and reports known only to the day.

- [epinowcast](https://package.epinowcast.org/) is the R package whose model of report date effects this follows, for nowcasting.

- [baselinenowcast](https://baselinenowcast.epinowcast.org/) is an R package for nowcasts from a table of counts by day and delay.

- [primarycensored](https://primarycensored.epinowcast.org/) and [epidist](https://epidist.epinowcast.org/) are the R packages behind the daily chances and the estimation of delays.

## Where to learn more
- [GitHub Repository](https://github.com/EpiAware/ReportingDelays.jl)

## Contributors

Thanks to everyone who has contributed.

      Sam Abbott💻

## Contributing

We welcome contributions and new contributors! Please open an issue or pull request on [GitHub](https://github.com/EpiAware/ReportingDelays.jl). This package follows [ColPrac](https://github.com/SciML/ColPrac) and is formatted with [Runic](https://github.com/fredrikekre/Runic.jl).

## How to cite

If you use ReportingDelays in your work, please cite it. Citation metadata lives in `CITATION.cff` in the repository root, which GitHub renders as a "Cite this repository" button on the [repository page](https://github.com/EpiAware/ReportingDelays.jl).

## Code of conduct

Please note that the ReportingDelays project is released with a [Contributor Code of Conduct](https://github.com/EpiAware/.github/blob/main/CODE_OF_CONDUCT.md). By contributing, you agree to abide by its terms.
