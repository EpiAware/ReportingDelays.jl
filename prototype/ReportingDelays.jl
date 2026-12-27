module ReportingDelays
using EpiAwareADTools: primal
using ComposableRecurrences, CensoredDistributions, ModifiedDistributions, ComposedDistributions, Distributions, Dates
import ComposableRecurrences as CR
export whole_days, some_reported, report_date_effect, weekday_effect, weekly_batch, changed_on, withdrawn, delay_on, expected, expected_triangle, share_reported
# one column of chances for each day an event can happen
struct DelayByDay{P <: AbstractMatrix}
    days::Vector{Date}
    chances::P
end
_whole(d) = d
_whole(t::ComposedDistributions.AbstractComposedDistribution) = ComposedDistributions.observed_distribution(t)
function whole_days(delay; longest)
    d = double_interval_censored(_whole(delay), Uniform(0, 1); upper = longest + 1, interval = 1)
    return DiscreteNonParametric(0:longest, pdf.(Ref(d), 0:longest); check_args = false)
end
column(d) = pdf.(Ref(d), 0:Int(maximum(d)))
# a continuous delay is taken as the time between two dates known to the day, up to its 99.9% point
column(d::ContinuousUnivariateDistribution) = CR.delay_masses(d, CR.delay_lags(d))
column(t::ComposedDistributions.AbstractComposedDistribution) = column(_whole(t))
chances(d, days) = repeat(column(d), 1, length(days))
function chances(d::DelayByDay, days)
    d.days == days || throw(ArgumentError("this delay was built for $(first(d.days)) to $(last(d.days)), not $(first(days)) to $(last(days))"))
    return d.chances
end
some_reported(d, share) = DiscreteShare(d, share)
some_reported(d::DelayByDay, share) = DelayByDay(d.days, share .* d.chances)
struct DiscreteShare{D, S}; delay::D; share::S; end
column(d::DiscreteShare) = d.share .* column(d.delay)
function report_date_effect(d, effect; days)
    ds = collect(days); P = chances(d, ds); n = size(P, 1)
    all(t -> sum(P[:, t]) > 0.99, eachindex(ds)) || throw(ArgumentError("this delay leaves some cases unreported; add `some_reported` after the effects by date"))
    return DelayByDay(ds, reduce(hcat, [ModifiedDistributions.apply_hazard_effects(P[:, t], [effect(ds[t] + Day(k)) for k in 0:(n - 1)]) for t in eachindex(ds)]))
end
weekday_effect(d, effects; days) = report_date_effect(d, day -> effects[dayofweek(day)]; days)
function weekly_batch(d; released, days)
    ds = collect(days); P = chances(d, ds); n = size(P, 1); Q = zeros(eltype(P), n + 6, length(ds))
    for t in eachindex(ds), k in 0:(n - 1)
        wait = mod(released - dayofweek(ds[t] + Day(k)), 7); Q[k + wait + 1, t] += P[k + 1, t]
    end
    return DelayByDay(ds, Q)
end
function changed_on(date, before, after; days)
    ds = collect(days); b, a = column(before), column(after); n = max(length(b), length(a)); pad(x) = [x; zeros(eltype(x), n - length(x))]
    return DelayByDay(ds, reduce(hcat, [day < date ? pad(b) : pad(a) for day in ds]))
end
struct Withdrawn{D, S, A}; delay::D; share::S; after::A; end
withdrawn(delay, share; after) = Withdrawn(delay, share, after)
delay_on(d, day) = DiscreteNonParametric(0:(length(column(d)) - 1), column(d) ./ sum(column(d)); check_args = false)
function delay_on(d::DelayByDay, day)
    t = findfirst(==(day), d.days); t === nothing && throw(ArgumentError("$day is outside this delay's days")); p = d.chances[:, t]
    return DiscreteNonParametric(0:(length(p) - 1), p ./ sum(p); check_args = false)
end
CR.Convolution(d::DelayByDay) = Convolution(TimeVarying(d.chances, CR.Primary()))
operator(d) = Convolution(column(d)); operator(d::DelayByDay) = Convolution(d)
rows(d) = length(column(d)); rows(d::DelayByDay) = size(d.chances, 1)
expected(d, events) = operator(d)(events)
function expected(ds::AbstractVector, events::AbstractMatrix)     # a delay for each group, and a row of events for each
    length(ds) == size(events, 1) || throw(DimensionMismatch("$(length(ds)) delays but $(size(events, 1)) rows of events"))
    return reduce(vcat, [permutedims(expected(d, events[g, :])) for (g, d) in enumerate(ds)])
end
_columns(d, n) = repeat(column(d), 1, n); _columns(d::DelayByDay, n) = (n == length(d.days) || throw(DimensionMismatch("this delay covers $(length(d.days)) days, not $n")); d.chances)
expected_triangle(d, events) = _columns(d, length(events)) .* events'
function expected_triangle(w::Withdrawn, events)
    E = expected_triangle(w.delay, events); D, T = size(E); gone = column(w.after); K = length(gone)
    added = E ./ (1 - w.share); removed = zeros(eltype(added), D + K - 1, T)
    for t in 1:T, d in 1:D, k in 1:K; removed[d + k - 1, t] += w.share * added[d, t] * gone[k]; end
    return (; added, removed)
end
share_reported(d, n::Integer) = min.(operator(d)'(ones(n)), 1)
share_reported(d::DelayByDay) = share_reported(d, length(d.days))
end
