# Fitting a delay to a line list

A line list has a row for each person, with the day they became a case and the day they were reported. This tutorial fits the delay and the weekend effects to one together, while reports are still coming in.

```julia
using ReportingDelays, Distributions, Dates, Random
using DistributionsInference, Wren, VarNames, Enzyme
using DistributionsInference: from_inference, to_wren
using ModifiedDistributions: get_dist
using AlgebraOfGraphics, CairoMakie, DataFramesMeta
```

Besides ReportingDelays, this page loads:
- Distributions and ModifiedDistributions, for the delays.

- DistributionsInference, Wren, VarNames and Enzyme, to fit them.

- AlgebraOfGraphics, CairoMakie and DataFramesMeta, for the plots.

[Set up](/tutorials/index#setup) shows how to get them.

## A line list

The delay has a median of about 4 days and is never more than 30. Fewer people are reported on Saturdays, and fewer still on Sundays.

```julia
days = Date(2026, 1, 5):Day(1):Date(2026, 2, 1)

function by_weekday(law, saturday, sunday)
    return weekday_effect(
        truncated(law; upper = 30), [0, 0, 0, 0, 0, saturday, sunday];
        days, max_delay = 30
    )
end

law = LogNormal(1.4, 0.6)
delay = by_weekday(law, -1.0, -1.5)
```

```
DelayByDay: 0 to 30 days, for cases from 2026-01-05 to 2026-02-01
```

This is the delay with its weekend effects, for a case on each of the days.

Cases grow by 7% a day. [`delay_on`](/lib/public#ReportingDelays.delay_on) gives the delay for each day, and `get_dist` leaves out the share reported, as everyone in a line list has been reported.

```julia
rng = Xoshiro(1)
numbers = [round(Int, 10 * 1.07^t) for t in 1:length(days)]
people = DataFrame(
    [
        (case = day, delay = rand(rng, get_dist(delay_on(delay, day))))
            for (day, n) in zip(days, numbers) for _ in 1:n
    ]
)
line_list = @rsubset(people, :case + Day(:delay) <= last(days));
```

Those not reported by the last day are not in the line list.

```julia
shown = @rtransform(
    people,
    :reported = :case + Day(:delay) <= last(days) ? "Yes" : "Not yet"
)
draw(
    data(shown) *
        mapping(:case, color = :reported => "In the line list") *
        mapping(stack = :reported) * frequency();
    axis = (xlabel = "Day of the case", ylabel = "People"),
    legend = (position = :bottom,)
)
```

Most people from the last few days are missing, and those who are there were reported quickly.

## The score

Many people share a day, so one distribution is made for each day and not for each person. It is cut at the number of days so far, as no longer delay could have been seen. This is what corrects for right truncation.

```julia
by_day = [
    (g.case[1], g.delay) for g in groupby(line_list, :case)
]

function cut_score(delay, by_day)
    return sum(by_day) do (day, delays)
        so_far = (last(days) - day).value
        seen = truncated(get_dist(delay_on(delay, day)); upper = so_far)
        sum(x -> logpdf(seen, x), delays)
    end
end
```

`cut_score` is the log chance of the whole line list for any delay.

## Fit the delay and the effects together

`with_priors` gives the delay its priors, and `to_wren` makes it a part of a Wren model. The weekend effects are drawn beside it. `init` makes Wren try starting values until the data are possible under them, as a first draw can be a delay too short for the longest ones seen.

```julia
prior = with_priors(
    LogNormal(1.0, 0.5);
    mu = Normal(1.0, 0.5), sigma = LogNormal(-0.7, 0.3)
)

@wren function weekend_model(part, by_day, score)
    law = delay ~ part
    saturday ~ Normal(0, 1)
    sunday ~ Normal(0, 1)
    @addloglikelihood score(by_weekday(law, saturday, sunday), by_day)
end

function fit(score)
    model = weekend_model(to_wren(prior), by_day, score)
    return Wren.nuts(
        Xoshiro(1), model, 500, 1; init = Xoshiro(2), progress = false
    )
end
chain = fit(cut_score);
```

`chain` holds 500 draws of the delay and the two effects.

## The delay

`from_inference` gives a delay for each draw.

```julia
ts = 0.0:0.1:20.0
function band(chain, name)
    fits = from_inference(prior, chain; each = true, prefix = :delay)
    at = [pdf(fit, t) for t in ts, fit in fits]
    return DataFrame(
        t = ts, fit = name,
        lower = quantile.(eachrow(at), 0.05),
        upper = quantile.(eachrow(at), 0.95)
    )
end
true_delay = data((t = ts, density = pdf.(law, ts))) *
    mapping(:t, :density) * visual(Lines, linestyle = :dash)
axis = (
    xlabel = "Delay without the weekend effects (days)",
    ylabel = "Density",
)

draw(
    data(band(chain, "Fitted")) * mapping(:t, :lower, :upper) *
        visual(Band, alpha = 0.5) + true_delay;
    axis
)
```

The band holds 90% of the draws, and the dashed line is the delay the line list was made with.

## The weekend effects

```julia
draws = vcat(
    DataFrame(day = "Saturday", effect = vec(chain[@vn(saturday)])),
    DataFrame(day = "Sunday", effect = vec(chain[@vn(sunday)]))
)
used = (day = ["Saturday", "Sunday"], effect = [-1.0, -1.5])
draw(
    data(draws) * mapping(:day, :effect) *
        visual(Violin, color = :grey80) +
        data(used) * mapping(:day, :effect) *
        visual(Scatter, color = :black, markersize = 14);
    axis = (xlabel = "", ylabel = "Effect on the logit scale")
)
```

The fit finds fewer reports on both days. The points are the effects the line list was made with.

## Without the cut

Without the cut, the score takes the line list to be complete, though many people from the last days are missing.

```julia
function uncut_score(delay, by_day)
    return sum(by_day) do (day, delays)
        law = get_dist(delay_on(delay, day))
        sum(x -> logpdf(law, x), delays)
    end
end
uncut = fit(uncut_score)

both = vcat(band(chain, "Cut at the last day"), band(uncut, "Not cut"))
draw(
    data(both) *
        mapping(:t, :lower, :upper; color = :fit => "Fit") *
        visual(Band, alpha = 0.5) + true_delay;
    axis,
    legend = (position = :bottom,)
)
```

The fit without the cut makes the delay too short, because long delays from the last days have not been seen yet.
