# PACKAGE-OWNED — scaffold writes this once and never overwrites it.
#
# Per-backend AD gradient test items. Each backend is its own `@testitem`,
# tagged so the per-backend CI can select it with a tag filter (e.g. `julia
# test/ad/runtests.jl enzyme_reverse`). Harness wiring lives in the managed
# `setup.jl`; the SCENARIOS come from the package's own `ADFixtures`
# registry. This starter seed covers every backend the kit knows about; add
# or trim backends and categories to match the package afterwards.

# A table given to a model as its data, with whole counts and with amounts, for
# each score. The harness cannot do this, as it prepares with a zero instead.
@testsnippet TablesAsData begin
    using ADFixtures: ADFixtures, table_scores
    using DifferentiationInterface: Constant, gradient

    function test_tables_as_data(name)
        listed = ADFixtures.backends()
        backend = only(b.backend for b in listed if b.name == name)
        θ = [1.6, -0.5, -1.0, -0.6]
        for (score, table) in table_scores()
            # Differences of the score, which no backend had a part in.
            want = map(eachindex(θ)) do i
                h = 1.0e-5 .* (eachindex(θ) .== i)
                (score(θ .+ h, table) - score(θ .- h, table)) / 2.0e-5
            end
            got = gradient(score, backend, θ, Constant(table))
            @test got ≈ want rtol = 1.0e-5
        end
        return nothing
    end
end

# A report at a delay with no chance scores -Inf, and the gradient is finite and
# never NaN, so that a sampler moves on.
@testsnippet NoChance begin
    using ADFixtures: ADFixtures, impossible_delays
    using DifferentiationInterface: value_and_gradient

    function test_no_chance(name)
        listed = ADFixtures.backends()
        backend = only(b.backend for b in listed if b.name == name)
        for (model, θ) in impossible_delays()
            value, gradient = value_and_gradient(model, backend, θ)
            @test value == -Inf
            @test all(isfinite, gradient)
        end
        return nothing
    end
end

@testitem "ForwardDiff gradients (marginal)" tags = [:ad, :forwarddiff] setup = [ADHelpers, NoChance, TablesAsData] begin
    test_working_backend("ForwardDiff")
    test_no_chance("ForwardDiff")
    test_tables_as_data("ForwardDiff")
end

@testitem "ReverseDiff (tape) gradients (marginal)" tags = [:ad, :reversediff] setup = [ADHelpers, NoChance, TablesAsData] begin
    test_working_backend("ReverseDiff (tape)")
    test_no_chance("ReverseDiff (tape)")
    test_tables_as_data("ReverseDiff (tape)")
end

@testitem "ReverseDiff (compiled) gradients (marginal)" tags = [:ad, :reversediff_compiled] setup = [ADHelpers, NoChance, TablesAsData] begin
    test_working_backend("ReverseDiff (compiled)")
    test_no_chance("ReverseDiff (compiled)")
    test_tables_as_data("ReverseDiff (compiled)")
end

@testitem "Enzyme forward gradients (marginal)" tags = [:ad, :enzyme, :enzyme_forward] setup = [ADHelpers, NoChance, TablesAsData] begin
    test_working_backend("Enzyme forward")
    test_no_chance("Enzyme forward")
    test_tables_as_data("Enzyme forward")
end

@testitem "Enzyme reverse gradients (marginal)" tags = [:ad, :enzyme, :enzyme_reverse] setup = [ADHelpers, NoChance, TablesAsData] begin
    test_working_backend("Enzyme reverse")
    test_no_chance("Enzyme reverse")
    test_tables_as_data("Enzyme reverse")
end

@testitem "Mooncake reverse gradients (marginal)" tags = [:ad, :mooncake, :mooncake_reverse] setup = [ADHelpers, NoChance, TablesAsData] begin
    test_working_backend("Mooncake reverse")
    test_no_chance("Mooncake reverse")
    test_tables_as_data("Mooncake reverse")
end

@testitem "Mooncake forward gradients (marginal)" tags = [:ad, :mooncake, :mooncake_forward] setup = [ADHelpers, NoChance, TablesAsData] begin
    test_working_backend("Mooncake forward")
    test_no_chance("Mooncake forward")
    test_tables_as_data("Mooncake forward")
end

@testitem "A compiled tape follows the model to new parameters" tags = [
    :ad, :reversediff_compiled,
] begin
    using ADFixtures: scenarios
    using DifferentiationInterface: unwrap
    using ForwardDiff: ForwardDiff
    using ReverseDiff: ReverseDiff

    for s in scenarios()
        fixed = map(unwrap, s.contexts)
        target(θ) = s.f(θ, fixed...)
        tape = ReverseDiff.compile(ReverseDiff.GradientTape(target, s.x))
        for θ in (s.x, 0.8 .* s.x .+ 0.1, 1.1 .* s.x .- 0.2)
            g = ReverseDiff.gradient!(similar(θ), tape, θ)
            @test g ≈ ForwardDiff.gradient(target, θ) rtol = 1.0e-6
        end
    end
end

@testitem "A compiled tape moves between delays that can and cannot be" tags = [
    :ad, :reversediff_compiled,
] begin
    using ADFixtures: impossible_delays
    using ForwardDiff: ForwardDiff
    using ReverseDiff: ReverseDiff
    using ReverseDiff.DiffResults: DiffResults

    model, impossible = last(impossible_delays())
    possible = [1.0, -0.7, -1.0, -0.5]
    for (at, to) in ((possible, impossible), (impossible, possible))
        tape = ReverseDiff.compile(ReverseDiff.GradientTape(model, at))
        result = DiffResults.GradientResult(to)
        ReverseDiff.gradient!(result, tape, to)
        @test DiffResults.value(result) ≈ model(to)
        @test DiffResults.gradient(result) ≈ ForwardDiff.gradient(model, to)
    end
end

# Strict Enzyme rejects fixed data stored next to what is fitted, so each
# function is run with its vectors, matrix or whole delay from outside the
# model.
@testsnippet FixedData begin
    using ADFixtures: poisson_score
    using Dates: Date, Day, dayofweek
    using DifferentiationInterface: Constant, gradient
    using ForwardDiff: ForwardDiff
    using ReportingDelays: Convolution, DelayByDay, changed_on,
        released_on, report_date_effect, reported_by, reporting_table, thin,
        weekday_effect

    const DAYS = Date(2026, 1, 5):Day(1):Date(2026, 1, 25)
    const OPEN = filter(date -> dayofweek(date) <= 5, DAYS)
    const TABLE = reporting_table(
        DAYS, DAYS, fill(3, length(DAYS)); today = last(DAYS), max_delay = 2
    )
    # A weekend is still filling in, so both of its effects change the share.
    const SUNDAY = Date(2026, 1, 18)
    const CHANGE = Date(2026, 1, 14)
    const FIXED = [0.2, 0.5, 0.3]
    const WEEK = [0.0, 0.0, 0.0, 0.0, 0.0, -1.0, -1.0]
    const BY_DATE = [0.1 * cos(t) for t in 1:(length(DAYS) + 2)]
    const CASES = [50.0 + 3t for t in 1:length(DAYS)]
    const MATRIX = repeat([0.4, 0.3, 0.2], 1, length(DAYS))
    const SHARES = [0.5 + 0.02t for t in 1:length(DAYS)]
    const WHOLE = weekday_effect(FIXED, WEEK; days = DAYS)

    score(y) = sum(i -> (1 + i / 10) * log(y[i] + 1), eachindex(y))
    reports(delay, cases) = score(Convolution(delay)(cases))
    fitted(θ) = [exp(θ[1]), exp(θ[2]), 1.0] ./ (exp(θ[1]) + exp(θ[2]) + 1)
    week(θ) = [0θ[1], 0θ[1], 0θ[1], 0θ[1], 0θ[1], θ[1], θ[2]]

    models = (
        (θ, p, w, x) -> reports(weekday_effect(p, week(θ); days = DAYS), x),
        (θ, p, w, x) -> reports(weekday_effect(fitted(θ), w; days = DAYS), x),
        (θ, p, w, x) -> reports(
            weekday_effect(p, w; days = DAYS), x .* exp(θ[1]) .+ θ[2]
        ),
        (θ, p, w, x) -> reports(
            report_date_effect(fitted(θ), BY_DATE; days = DAYS), x
        ),
        (θ, p, w, x) -> reports(
            report_date_effect(
                p, date -> date == DAYS[5] ? θ[1] : 0.0; days = DAYS
            ), x
        ),
        (θ, p, w, x) -> reports(
            changed_on(p, CHANGE => fitted(θ); days = DAYS), x
        ),
        (θ, p, w, x) -> reports(
            released_on(p, 4; days = DAYS), x .* exp(θ[1])
        ),
        (θ, p, w, x) -> reports(
            released_on(weekday_effect(p, week(θ); days = DAYS), OPEN), x
        ),
        (θ, p, w, x) -> reports(
            weekday_effect(DelayByDay(DAYS, MATRIX), week(θ)), x
        ),
        (θ, p, w, x) -> reports(DelayByDay(DAYS, MATRIX), x .* exp(θ[1])),
        (θ, p, w, x) -> reports(thin(WHOLE, 1 / (1 + exp(θ[1]))), x),
        (θ, p, w, x) -> reports(
            thin(weekday_effect(p, week(θ); days = DAYS), SHARES), x
        ),
        (θ, p, w, x) -> reports(weekday_effect(WHOLE, week(θ)), x),
        (θ, p, w, x) -> score(
            exp(θ[1]) .* x .* reported_by(p, SUNDAY; days = DAYS)
        ),
        (θ, p, w, x) -> score(
            x .* reported_by(weekday_effect(p, week(θ); days = DAYS), SUNDAY)
        ),
        (θ, p, w, x) -> reports(changed_on(WHOLE, CHANGE => fitted(θ)), x),
        (θ, p, w, x) -> score(
            x .* reported_by(
                weekday_effect(p, week(θ); days = DAYS), [SUNDAY, CHANGE]
            )
        ),
        (θ, p, w, x) -> score(
            exp(θ[1]) .* x .* reported_by(p, [SUNDAY, CHANGE]; days = DAYS)
        ),
        (θ, p, w, x) -> score(
            x .* reported_by(
                weekday_effect(p, week(θ); days = DAYS), DAYS, DAYS .+ Day(1)
            )
        ),
        (θ, p, w, x) -> score(
            exp(θ[1]) .* x .* reported_by(p, DAYS, DAYS .+ Day(1); days = DAYS)
        ),
        (θ, p, w, x) -> poisson_score(
            weekday_effect(p, week(θ); days = DAYS).chances .* x', TABLE
        ),
    )

    function check_fixed_data(model::F, backend) where {F}
        θ = [0.2, 0.4]
        from_globals(θ) = model(θ, FIXED, WEEK, CASES)
        want = ForwardDiff.gradient(from_globals, θ)
        given = map(Constant, (FIXED, WEEK, CASES))
        @test gradient(from_globals, backend, θ) ≈ want rtol = 1.0e-6
        @test gradient(model, backend, θ, given...) ≈ want rtol = 1.0e-6
        return nothing
    end
end

@testitem "Fixed data beside fitted, Enzyme forward" tags = [
    :ad, :enzyme, :enzyme_forward,
] setup = [FixedData] begin
    using ADTypes: AutoEnzyme
    using Enzyme: Enzyme
    foreach(
        model -> check_fixed_data(model, AutoEnzyme(mode = Enzyme.Forward)),
        models
    )
end

@testitem "Fixed data beside fitted, Enzyme reverse" tags = [
    :ad, :enzyme, :enzyme_reverse,
] setup = [FixedData] begin
    using ADTypes: AutoEnzyme
    using Enzyme: Enzyme
    foreach(
        model -> check_fixed_data(model, AutoEnzyme(mode = Enzyme.Reverse)),
        models
    )
end
