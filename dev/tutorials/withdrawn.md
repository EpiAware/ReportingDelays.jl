# Reports that are later withdrawn

Some reports turn out to be wrong, such as duplicates, and are taken out again. Until then they are in the counts. This tutorial works out the reports added and the reports removed on each day, in one line each.

```julia
using ReportingDelays, Distributions, Dates
using AlgebraOfGraphics, CairoMakie, DataFramesMeta
```

Besides ReportingDelays, this page loads Distributions, and AlgebraOfGraphics, CairoMakie and DataFramesMeta for the plots. [Set up](/tutorials/index#setup) shows how to get them.

## Cases, a delay and the errors

Cases rise and fall over ten weeks, and are reported with a weekend effect.

```julia
days = Date(2026, 1, 5):Day(1):Date(2026, 3, 15)
cases = [200 * exp(-((t - 30) / 12)^2) for t in 1:length(days)]
delay = weekday_effect(LogNormal(1.0, 0.5), [0, 0, 0, 0, 0, -1, -1]; days)
```

```ansi
DelayByDay: 0 to 13 days, for cases from 2026-01-05 to 2026-03-15
```

One report in five is made in error, and is withdrawn a week or two after it was made. `after` is the chance of that on each day, from the day of the report.

```julia
share = 0.2
after = [zeros(7); fill(1 / 8, 8)]
```

`share` is out of all the reports made, right and wrong. So the true cases are only `1 - share` of the reports, here four in five, and all the reports together are the cases divided by that. With 80 true cases there are 100 reports, of which 20 are wrong.

## Reports added and removed

```julia
added = Convolution(delay)(cases ./ (1 - share))
removed = share .* Convolution(after)(added)
```

The errors are added with the same delay as the true reports, and each one is removed some days later.

```julia
changes = vcat(
    DataFrame(day = days, reports = added, change = "Added"),
    DataFrame(day = days, reports = removed, change = "Removed")
)
draw(
    data(changes) * mapping(:day, :reports; color = :change => "Reports") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Day", ylabel = "Expected reports on the day"),
    legend = (position = :bottom,)
)
```

![](qvoewzx.png){width=600px height=450px}

Removals follow the additions by a week or two, with the weekend dips smoothed out, as reports wait different times to be withdrawn.

## The total to date

A dashboard shows the reports added so far, less those removed.

```julia
totals = vcat(
    DataFrame(
        day = days, total = cumsum(added .- removed), count = "Published total"
    ),
    DataFrame(day = days, total = cumsum(cases), count = "True cases")
)
draw(
    data(totals) * mapping(:day, :total; color = :count => "Count") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Day", ylabel = "Total to date"),
    legend = (position = :bottom,)
)
```

![](ivabzkn.png){width=600px height=450px}

Delays keep the published total below the true one while cases rise. It then goes above, as the errors are still in it, and comes back down to the number of true cases as they are withdrawn.

## What this assumes
- Reports made in error arrive as quickly as true ones.

- The share made in error is the same on every day.

- Added and removed reports are published separately. If only the total is, compare it with `added .- removed`.
