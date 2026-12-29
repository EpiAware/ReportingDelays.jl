# PACKAGE-OWNED — scaffold writes this once and never overwrites it.
#
# AD-fixture registry implementing the EpiAwarePackageTools `ADRegistry`
# contract: scenarios (each with a ForwardDiff reference), a backend list,
# and broken/skip bookkeeping, consumed by the shared harness
# (`test/ad/setup.jl`).
module ADFixtures

using ADTypes: AutoForwardDiff, AutoReverseDiff, AutoEnzyme, AutoMooncake,
    AutoMooncakeForward
using DifferentiationInterface: DifferentiationInterface, Constant
import DifferentiationInterfaceTest as DIT
import ForwardDiff, ReverseDiff, Enzyme, Mooncake
using Dates: Date, Day, Thursday, dayofweek
using Distributions: Binomial, LogNormal, Normal, Poisson, logpdf
using EpiAwareADTools: truncated_ad_safe
using ModifiedDistributions: thin
using ReportingDelays: Convolution, as_of, changed_on, delay_on,
    report_date_effect, released_on, reported_by, reporting_table,
    weekday_effect

export scenarios, backends, broken_scenario_names,
    backend_broken_scenarios, backend_skip_scenarios, reference_skip_scenarios

# ForwardDiff reference gradient for a scenario function.
function _reference(f, θ, contexts)
    return DifferentiationInterface.gradient(
        f, AutoForwardDiff(), θ, contexts...
    )
end

const DAYS = Date(2026, 1, 5):Day(1):Date(2026, 1, 25)
const HOLIDAY = Date(2026, 1, 14)

# Weights that differ by day, so that no part of a gradient cancels.
_score(y) = sum(i -> (1 + i / 10) * log(y[i] + 1), eachindex(y))
# Seven effects, Monday first, from one for each day of the weekend.
_week(a, b) = [zero(a), zero(a), zero(a), zero(a), zero(a), a, b]
# Chances that sum to one, the last of them against the others.
function _chances(θ)
    w = [exp.(θ); one(eltype(θ))]
    return w ./ sum(w)
end

# The weekend effects alone, on a fixed delay.
function _weekend(θ, cases)
    delay = weekday_effect(
        LogNormal(1.0, 0.5), _week(θ[1], θ[2]); days = DAYS, max_delay = 20
    )
    return _score(Convolution(delay)(exp.(cases)))
end

# The weekend and a holiday alone, on a fixed vector given from outside, whose
# log chances are zero when a backend prepares.
function _effects_alone(θ, logits, cases)
    fixed = _chances(logits)
    weekly = weekday_effect(fixed, _week(θ[1], θ[2]); days = DAYS)
    delay = report_date_effect(
        weekly, date -> date == HOLIDAY ? θ[3] : zero(θ[3])
    )
    return _score(Convolution(delay)(exp.(cases)))
end

# The chance of a report on each day of the delay, with no report on day 0.
function _vector(θ, cases)
    p = [zero(eltype(θ)); _chances(θ[1:3])]
    delay = weekday_effect(p, _week(θ[4], θ[5]); days = DAYS)
    return _score(Convolution(delay)(exp.(cases)))
end

# An effect for each date a report can fall on.
function _by_date(θ, cases)
    delay = report_date_effect([0.1, 0.4, 0.3, 0.2], θ; days = DAYS)
    return _score(Convolution(delay)(exp.(cases)))
end

# A change from one fitted delay to another, then a weekend effect.
function _changed(θ, cases)
    delay = changed_on(
        LogNormal(θ[1], exp(θ[2])), HOLIDAY => LogNormal(θ[3], exp(θ[4]));
        days = DAYS, max_delay = 25
    )
    weekly = weekday_effect(delay, _week(θ[5], θ[6]))
    return _score(Convolution(weekly)(exp.(cases)))
end

# Two groups, with the first days there for the reports of earlier cases.
function _history(θ)
    delay = weekday_effect(
        LogNormal(θ[1], exp(θ[2])), _week(θ[3], θ[4]);
        days = DAYS, max_delay = 25
    )
    cases = reshape(exp.(θ[5:end]), 2, :)
    return _score(Convolution(delay)(cases; start = 6))
end

# The delays in a line list, each on the day of its case.
function _one_by_one(θ, delays)
    delay = weekday_effect(
        LogNormal(θ[1], exp(θ[2])), _week(θ[3], θ[4]);
        days = DAYS, max_delay = 25
    )
    # A loop, as strict Enzyme rejects a function that holds the fixed list next
    # to the fitted delay.
    total = zero(eltype(θ))
    for t in eachindex(delays)
        total += logpdf(delay_on(delay, DAYS[t]), Int(delays[t]))
    end
    return total
end

# A weekend effect on when reports are made, then a weekly release.
function _batched(θ, cases)
    weekly = weekday_effect(
        LogNormal(θ[1], exp(θ[2])), _week(θ[3], θ[4]);
        days = DAYS, max_delay = 25
    )
    delay = released_on(weekly, Thursday)
    return _score(Convolution(delay)(exp.(cases)))
end

# An office closed at weekends and on a holiday, and for good before the last
# day, so that some reports are lost.
function _open_days(θ, cases)
    delay = weekday_effect(
        LogNormal(θ[1], exp(θ[2])), _week(θ[3], θ[4]);
        days = DAYS, max_delay = 25
    )
    open = filter(DAYS) do date
        dayofweek(date) <= 5 && date != HOLIDAY && date < last(DAYS) - Day(3)
    end
    return _score(Convolution(released_on(delay, open))(exp.(cases)))
end

# Counts by day of the case that are still filling in, seen on two dates, for a
# delay that is the same every day and one that is not.
function _filling_in(θ, cases)
    # A compiled tape needs this form of `truncated` far from where it was made.
    delay = truncated_ad_safe(LogNormal(θ[1], exp(θ[2])); upper = 25)
    weekly = weekday_effect(
        delay, _week(θ[3], θ[4]); days = DAYS, max_delay = 25
    )
    now = reported_by(delay, last(DAYS); days = DAYS, max_delay = 25)
    before = reported_by(weekly, last(DAYS) - Day(4))
    return _score(exp.(cases) .* now) + _score(exp.(cases) .* before)
end

# A table of counts, with some not known yet.
const TABLE = reporting_table(
    [day for day in DAYS for _ in 1:4],
    [day + Day(d) for day in DAYS for d in (0, 1, 2, 4)],
    [2 + (3t + d) % 7 for t in eachindex(DAYS) for d in 1:4];
    today = last(DAYS), max_delay = 5
)

# A nowcast: the counts expected for every day and delay, scored where they are
# known.
function _nowcast(θ, cases)
    delay = truncated_ad_safe(LogNormal(θ[1], exp(θ[2])); upper = 5)
    weekly = weekday_effect(
        delay, _week(θ[3], θ[4]); days = DAYS, max_delay = 5
    )
    expected = weekly.chances .* exp.(cases)'
    return poisson_score(expected, TABLE)
end
poisson_score(expected, table) = logpdf(Poisson.(expected), table)

# A series published on several dates, out of order and one of them twice.
const PRINTED = [DAYS[17], DAYS[9], last(DAYS), DAYS[9], DAYS[12]]
function _printed(θ, cases)
    delay = truncated_ad_safe(LogNormal(θ[1], exp(θ[2])); upper = 25)
    weekly = weekday_effect(
        delay, _week(θ[3], θ[4]); days = DAYS, max_delay = 25
    )
    steady = reported_by(delay, PRINTED; days = DAYS, max_delay = 25)
    shares = steady .+ reported_by(weekly, PRINTED)
    return _score(vec(exp.(cases) .* shares))
end

# The rows of a long table, out of order, some of them twice and one before its
# case, with days that no row reads.
const ROWS = [
    (DAYS[t], DAYS[t] + Day(d)) for d in (3, 0, 9, 0, 1, -1), t in (12, 5, 6)
]
function _listed(θ, cases)
    delay = truncated_ad_safe(LogNormal(θ[1], exp(θ[2])); upper = 25)
    weekly = weekday_effect(
        delay, _week(θ[3], θ[4]); days = DAYS, max_delay = 25
    )
    on, by = vec(first.(ROWS)), vec(last.(ROWS))
    steady = reported_by(delay, on, by; days = DAYS, max_delay = 25)
    shares = steady .+ reported_by(weekly, on, by)
    return _score(exp.(cases[(on .- first(DAYS)) .÷ Day(1) .+ 1]) .* shares)
end

# A delay alone, scored on a table with a day that has no reports. The holiday
# is closed, so its chance is exactly zero, and it has no reports either.
const REPORTED = [
    (day, day + Day(d)) for day in DAYS for d in (0, 1, 2, 4)
        if day != last(DAYS) - Day(6) && day + Day(d) != HOLIDAY
]
const SPREAD = reporting_table(
    first.(REPORTED), last.(REPORTED), [1 + i % 5 for i in eachindex(REPORTED)];
    today = last(DAYS), max_delay = 5, days = DAYS
)
function _closed(θ)
    delay = truncated_ad_safe(LogNormal(θ[1], exp(θ[2])); upper = 5)
    weekly = weekday_effect(
        delay, _week(θ[3], θ[4]); days = DAYS, max_delay = 5
    )
    return report_date_effect(
        weekly, date -> date == HOLIDAY ? -Inf : zero(θ[1])
    )
end
_delay_alone(θ) = logpdf(_closed(θ), SPREAD)

# Two closed days, one of them the last of the table, so that its cases have no
# chance of a report yet. The effect is infinite with a slope of its own.
const SHUT = (HOLIDAY, last(DAYS))
const OPENED = [
    (day, day + Day(d)) for day in DAYS for d in 0:5 if day + Day(d) ∉ SHUT
]
const QUIET = reporting_table(
    first.(OPENED), last.(OPENED), [1 + i % 5 for i in eachindex(OPENED)];
    today = last(DAYS), max_delay = 5, days = DAYS
)
function _shut(θ)
    delay = truncated_ad_safe(LogNormal(θ[1], exp(θ[2])); upper = 5)
    effect(date) = date in SHUT ? -Inf * one(θ[3]) :
        θ[3] * (dayofweek(date) > 5)
    return report_date_effect(delay, effect; days = DAYS, max_delay = 5)
end
_shut_alone(θ) = logpdf(_shut(θ), QUIET)
function _shut_nowcast(θ, cases)
    return poisson_score(_shut(θ).chances .* exp.(cases)', QUIET)
end

# Known numbers of cases, with none on the last day, where a report is certain.
# That chance is worked out from what is fitted, and is always exactly one.
const TRIALS = [day == last(DAYS) ? 0 : 30 for day in DAYS]
function _shut_binomial(θ)
    certain = [exp(θ[3]) / exp(θ[3])]
    delay = changed_on(_shut(θ), last(DAYS) => certain)
    return logpdf(Binomial.(TRIALS', delay.chances), QUIET)
end

# Tables of whole numbers and of amounts, as large as real ones: 31 delays by
# 200 days. The compiler cannot see their size, as some faults only show then.
function _amounts(count)
    n = Base.inferencebarrier(200)::Int
    longest = Base.inferencebarrier(30)::Int
    days = first(DAYS):Day(1):(first(DAYS) + Day(n - 1))
    rows = [(day, day + Day(d)) for day in days for d in 0:longest]
    return reporting_table(
        first.(rows), last.(rows), [count(1 + i % 5) for i in eachindex(rows)];
        today = last(days), max_delay = longest, days
    )
end
const WHOLE = _amounts(identity)
const DECIMAL = _amounts(n -> n + 0.37)
const EARLIER = as_of(DECIMAL, last(DECIMAL.days) - Day(40))
function _amounts_delay(θ, table)
    longest = size(table, 1) - 1
    delay = truncated_ad_safe(LogNormal(θ[1], exp(θ[2])); upper = longest)
    return weekday_effect(
        delay, _week(θ[3], θ[4]); days = table.days, max_delay = longest
    )
end
_amounts_alone(θ, table) = logpdf(_amounts_delay(θ, table), table)
function _amounts_laws(θ, table)
    laws = Normal.(20 .* _amounts_delay(θ, table).chances, exp(θ[2]))
    return logpdf(laws, table)
end
_whole_alone(θ) = _amounts_alone(θ, WHOLE)
_decimal_alone(θ) = _amounts_alone(θ, DECIMAL)
_earlier_alone(θ) = _amounts_alone(θ, EARLIER)
_decimal_laws(θ) = _amounts_laws(θ, DECIMAL)

# Each score with each table given to it as data.
function table_scores()
    return [
        (score, table) for score in (_amounts_alone, _amounts_laws)
            for table in (WHOLE, DECIMAL, EARLIER)
    ]
end

# Models that give reports a delay with no chance, and a point for each: a
# report on the closed day, and a delay so long that nothing is seen so far.
function impossible_delays()
    θ = [1.0, -0.7, -1.0, -0.5]
    return (
        (θ -> logpdf(_closed(θ), TABLE), θ),
        (_delay_alone, [6.0, -3.0, -1.0, -0.5]),
    )
end

# A share reported that changes over the days, before a weekend effect.
function _shares(θ, cases)
    delay = changed_on(
        [0.1, 0.4, 0.3, 0.2], HOLIDAY => [0.3, 0.4, 0.3]; days = DAYS
    )
    shares = [1 / (1 + exp(-θ[3] - θ[4] * t)) for t in eachindex(DAYS)]
    some = weekday_effect(thin(delay, shares), _week(θ[1], θ[2]))
    return _score(Convolution(some)(exp.(cases)))
end

# Everything a model can estimate: the delay, the share reported, the weekend
# and holiday effects and the cases on each day.
function _everything(θ)
    base = thin(LogNormal(θ[1], exp(θ[2])), 1 / (1 + exp(-θ[3])))
    weekly = weekday_effect(
        base, _week(θ[4], θ[5]); days = DAYS, max_delay = 25
    )
    delay = report_date_effect(
        weekly, date -> date == HOLIDAY ? θ[6] : 0.0
    )
    return _score(Convolution(delay)(exp.(θ[7:end])))
end

@doc raw"""
    scenarios(; with_reference = false, category = :marginal)

The AD gradient scenarios. Each is a `DIT.Scenario{:gradient, :out}` whose
`res1` carries a ForwardDiff reference when `with_reference = true`. Fixed
inputs, such as the cases, are numeric `Constant` contexts on the log scale,
as some backends prepare with them set to zero.
"""
function scenarios(; with_reference::Bool = false, category::Symbol = :marginal)
    out = DIT.Scenario{:gradient, :out}[]
    category === :marginal || return out
    n = length(DAYS)
    cases = [4.0 + sin(t / 3) for t in 1:n]
    by_date = [0.3 * cos(s) for s in 1:(n + 3)]
    everything = [1.0; -0.7; 0.4; -1.0; -0.5; -2.0; cases]
    amounts = [1.6, -0.5, -1.0, -0.6]
    for (name, f, θ, contexts) in (
            ("weekend effect", _weekend, [-1.0, -0.5], (Constant(cases),)),
            (
                "effects alone on a fixed delay", _effects_alone,
                [-1.0, -0.5, -2.0],
                (Constant([0.2, 0.5, 0.3, -0.4]), Constant(cases)),
            ),
            (
                "delay vector and weekend effect", _vector,
                [0.2, 0.5, -0.3, -1.0, -0.5], (Constant(cases),),
            ),
            ("effect for each date", _by_date, by_date, (Constant(cases),)),
            (
                "change on a date and weekend effect", _changed,
                [1.0, -0.7, 0.4, -0.7, -1.0, -0.5], (Constant(cases),),
            ),
            (
                "weekend effect and weekly release", _batched,
                [1.0, -0.7, -1.0, -0.5], (Constant(cases),),
            ),
            (
                "two groups from a later day", _history,
                [1.0; -0.7; -1.0; -0.5; repeat(cases; inner = 2)], (),
            ),
            (
                "line list by day", _one_by_one, [1.0, -0.7, -1.0, -0.5],
                (Constant([2.0, 3.0, 1.0, 5.0, 4.0, 2.0, 3.0]),),
            ),
            (
                "open days", _open_days, [1.0, -0.7, -1.0, -0.5],
                (Constant(cases),),
            ),
            (
                "counts filling in", _filling_in, [1.0, -0.7, -1.0, -0.5],
                (Constant(cases),),
            ),
            (
                "nowcast", _nowcast, [1.0, -0.7, -1.0, -0.5],
                (Constant(cases),),
            ),
            (
                "published on many dates", _printed, [1.0, -0.7, -1.0, -0.5],
                (Constant(cases),),
            ),
            (
                "rows of a long table", _listed, [1.0, -0.7, -1.0, -0.5],
                (Constant(cases),),
            ),
            ("closed days, delay alone", _shut_alone, [1.0, -0.7, -1.0], ()),
            (
                "closed days, nowcast", _shut_nowcast, [1.0, -0.7, -1.0],
                (Constant(cases),),
            ),
            (
                "closed days, known cases", _shut_binomial,
                [1.0, -0.7, -1.0], (),
            ),
            ("whole counts, delay alone", _whole_alone, amounts, ()),
            ("decimal counts, delay alone", _decimal_alone, amounts, ()),
            ("decimal counts, an earlier date", _earlier_alone, amounts, ()),
            ("decimal counts, normal laws", _decimal_laws, amounts, ()),
            ("delay alone", _delay_alone, [1.0, -0.7, -1.0, -0.5], ()),
            (
                "share reported by day", _shares, [-1.0, -0.5, 0.3, 0.05],
                (Constant(cases),),
            ),
            ("every parameter at once", _everything, everything, ()),
        )
        push!(
            out,
            DIT.Scenario{:gradient, :out}(
                f, θ, contexts...; name,
                res1 = with_reference ? _reference(f, θ, contexts) : nothing
            )
        )
    end
    return out
end

@doc raw"""
    backends()

The AD backends to test, as `(; name, backend)` named tuples. Seeded to match
every backend `test/ad/scenarios.jl` emits a testitem for, so a fresh package
passes its AD suite out of the box; trim to the subset the package actually
supports.
"""
function backends()
    return [
        (name = "ForwardDiff", backend = AutoForwardDiff()),
        (
            name = "ReverseDiff (tape)",
            backend = AutoReverseDiff(compile = false),
        ),
        (
            name = "ReverseDiff (compiled)",
            backend = AutoReverseDiff(compile = true),
        ),
        (name = "Enzyme forward", backend = AutoEnzyme(mode = Enzyme.Forward)),
        (name = "Enzyme reverse", backend = AutoEnzyme(mode = Enzyme.Reverse)),
        (name = "Mooncake reverse", backend = AutoMooncake(config = nothing)),
        (name = "Mooncake forward", backend = AutoMooncakeForward()),
    ]
end

@doc raw"""
Scenarios broken on every backend, as `name => reason`.

Every entry states its cause, and a scenario that starts passing fails the
suite until it is removed from here.
"""
broken_scenario_names() = Dict{String, String}()

@doc raw"""
Per-backend broken scenarios, as `backend => Dict(scenario => reason)`, for
example `Dict("Enzyme reverse" => Dict("AR" => "needs runtime activity"))`.
"""
backend_broken_scenarios() = Dict{String, Dict{String, String}}()

@doc raw"""
Per-backend scenarios too unstable to run at all, in the same shape, with the
reason each cannot run.
"""
backend_skip_scenarios() = Dict{String, Dict{String, String}}()

# Optional, so it is not defined here: define `benchmark_scenario_names()` in
# this module to return the scenario names the docs benchmark page measures,
# when the full registry makes that build too slow. The managed page reads it
# when it exists.

@doc raw"""
Scenarios whose ForwardDiff reference is not cross-checked against finite
differences (non-smooth ones), as `name => reason`.
"""
reference_skip_scenarios() = Dict{String, String}()

end # module ADFixtures
