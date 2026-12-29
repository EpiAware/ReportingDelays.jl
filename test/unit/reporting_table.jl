@testsnippet LineLists begin
    using Dates, StableRNGs
    start = Date(2026, 1, 5)
    today = Date(2026, 2, 8)
    # Rows of every kind, in no order.
    function line_list(rng, n)
        cases = Union{Missing, Date}[start + Day(rand(rng, 0:34)) for _ in 1:n]
        reports = Union{Missing, Date}[c + Day(rand(rng, -1:12)) for c in cases]
        cases[rand(rng, 1:n, 5)] .= missing
        reports[rand(rng, 1:n, 5)] .= missing
        return cases, reports
    end
    same(a, b) = size(a) == size(b) && all(isequal.(a, b))
end

@testitem "The table is a count of the rows" setup = [LineLists] begin
    cases, reports = line_list(StableRNG(1), 400)
    for now in (today, today - Day(9), today + Day(3)), max_delay in (0, 4, 8)
        days = (start + Day(2)):Day(1):(today - Day(1))
        table = reporting_table(cases, reports; today = now, max_delay, days)
        # Each cell counted from the rows on its own.
        by_hand = [
            day + Day(d) > now ? missing :
                count(zip(cases, reports)) do (c, r)
                    isequal(c, day) && isequal(r, day + Day(d))
            end for d in 0:max_delay, day in days
        ]
        @test same(table, by_hand)
        # Every report known by then is in the table or left out.
        known = count(r -> ismissing(r) || r <= now, reports)
        @test sum(skipmissing(table)) + sum(table.left_out) == known
    end
end

@testitem "Reports are left out for one reason each" setup = [LineLists] begin
    days = start:Day(1):today
    rows = [
        (missing, start), (start, missing), (start + Day(3), start),
        (start, start + Day(5)), (start - Day(1), start), (start, start),
        (start, today + Day(1)),
    ]
    table = reporting_table(first.(rows), last.(rows); today, max_delay = 4)
    @test table.left_out ==
        (; no_date = 2, before_case = 1, after_max_delay = 1, outside_days = 0)
    @test first(table.days) == start - Day(1)
    table = reporting_table(
        first.(rows), last.(rows); today, max_delay = 4, days
    )
    @test table.left_out.outside_days == 1
    @test sum(skipmissing(table)) == 1
    @test occursin("left out 2 with no date, 1 before the case", string(table))
end

@testitem "Ways to the same table" setup = [LineLists] begin
    cases, reports = line_list(StableRNG(2), 500)
    max_delay = 6
    whole = reporting_table(cases, reports; today, max_delay)
    # An earlier date is the rows that were there then.
    then = today - Day(8)
    kept = [ismissing(r) || r <= then for r in reports]
    @test same(
        reporting_table(cases, reports; today = then, max_delay),
        reporting_table(cases[kept], reports[kept]; today = then, max_delay)
    )
    # Groups on the same days add up to the whole.
    group = rand(StableRNG(3), 1:3, length(cases))
    parts = [
        reporting_table(
            cases[group .== g], reports[group .== g];
            today, max_delay, days = whole.days
        ) for g in 1:3
    ]
    @test same(sum(parts), whole)
    # Rows that are already counted.
    rows = collect(zip(cases, reports))
    each = unique(rows)
    counts = [count(isequal(row), rows) for row in each]
    counted = reporting_table(
        first.(each), last.(each), counts; today, max_delay
    )
    @test same(counted, whole)
    @test counted.left_out == whole.left_out
end

@testitem "The table is a matrix that knows its days" setup = [LineLists] begin
    cases, reports = line_list(StableRNG(4), 100)
    table = reporting_table(cases, reports; today, max_delay = 5)
    @test table isa AbstractMatrix{Union{Missing, Int}}
    @test Matrix(table) isa Matrix{Union{Missing, Int}}
    @test 2 .* table isa Matrix
    @test table.today == today
    # The layout is that of a delay by day.
    delay = weekday_effect(fill(1 / 6, 6), zeros(7); table.days)
    @test size(delay.chances) == size(table)
    # A share seen of zero is a day with nothing known.
    @test (reported_by(delay, today) .> 0) ==
        [any(!ismissing, column) for column in eachcol(table)]
    tidy = reporting_table([start], [start]; today, max_delay = 1)
    @test !occursin("left out", string(tidy))
end

@testitem "reporting_table errors and types" setup = [LineLists] begin
    c, r = [start], [start + Day(1)]
    @test_throws "last date that reports are known" reporting_table(
        c, r; today = 3, max_delay = 2
    )
    @test_throws "number of days from 0" reporting_table(
        c, r; today, max_delay = -1
    )
    @test_throws "got 1 cases and 2 reports" reporting_table(
        c, [r; r]; today, max_delay = 2
    )
    @test_throws "one count" reporting_table(
        c, r, [1, 2]; today, max_delay = 2
    )
    @test_throws "Date.(cases)" reporting_table(
        ["2026-01-05"], r; today, max_delay = 2
    )
    @test_throws "give `days`" reporting_table(
        c, r; today = start, max_delay = 2
    )
    @test_throws "every day in order" reporting_table(
        c, r; today, max_delay = 2, days = [start, start + Day(2)]
    )
    @test_throws "accumulate(min" reporting_table(
        c, r, [-2]; today, max_delay = 2
    )
    days = start:Day(1):today
    @inferred reporting_table(c, r; today, max_delay = 2, days)
    @inferred reporting_table(c, r; today, max_delay = 2)
end

@testitem "as_of gives the table of an earlier date" setup = [LineLists] begin
    cases, reports = line_list(StableRNG(6), 500)
    days = start:Day(1):today
    for max_delay in (0, 6)
        table = reporting_table(cases, reports; today, max_delay, days)
        for date in (start, start + Day(3), today - Day(8), today)
            then = as_of(table, date)
            # The table counted from the rows with that date as `today`.
            want = reporting_table(
                cases, reports; today = date, max_delay, days
            )
            @test same(then, want)
            @test then.days == table.days
            @test then.today == date
            @test isempty(then.left_out)
        end
        # The table given is not changed, and two steps are one.
        @test same(
            table, reporting_table(cases, reports; today, max_delay, days)
        )
        @test same(
            as_of(as_of(table, today - Day(2)), today - Day(9)),
            as_of(table, today - Day(9))
        )
    end
end

@testitem "as_of works with the rest of the package" setup = [
    LineLists,
] begin
    using Distributions
    cases, reports = line_list(StableRNG(7), 500)
    table = reporting_table(cases, reports; today, max_delay = 4)
    date = today - Day(5)
    then = as_of(table, date)
    @test string(then) ==
        "ReportingTable: 0 to 4 days, for cases from $(first(table.days)) " *
        "to $(last(table.days)), known to $date"
    laws = Poisson.(fill(2.0, size(table)))
    known = [logpdf(Poisson(2.0), n) for n in then if !ismissing(n)]
    @test logpdf(laws, then) ≈ sum(known)
    @test final_totals(laws, then) isa Vector{Int}
    @inferred as_of(table, date)
end

@testitem "as_of errors" setup = [LineLists] begin
    table = reporting_table([start], [start]; today, max_delay = 1)
    for date in (start - Day(1), today + Day(1))
        @test_throws "from $start to $today" as_of(table, date)
    end
    @test_throws "such as `as_of(table, Date(2026, 2, 1))`" as_of(table, 3)
    @test_throws "table from `reporting_table`" as_of(Matrix(table), today)
end

@testitem "What is known follows from the dates" setup = [LineLists] begin
    cases, reports = line_list(StableRNG(8), 300)
    # Some days are after `today`, so none of their counts are known.
    days = start:Day(1):(today + Day(2))
    for counts in (nothing, fill(0.5, 300))
        table = reporting_table(
            cases, reports, counts; today, max_delay = 5, days
        )
        T = counts === nothing ? Int : Float64
        for held in (table, as_of(table, today - Day(3)))
            # An array that can hold `missing` can give wrong gradients.
            @test held.zero_filled isa Matrix{T}
            @test eltype(held) == Union{Missing, T}
            for (t, day) in enumerate(days)
                known = ReportingDelays.known_counts(held, t)
                @test eltype(known) == T
                @test length(known) == count(<=(held.today), day .+ Day.(0:5))
                @test known == collect(skipmissing(held[:, t]))
                @test all(ismissing, held[(length(known) + 1):end, t])
            end
        end
        @inferred Union{Missing, T} table[1, 1]
        @inferred ReportingDelays.known_counts(table, 1)
        @test_throws BoundsError ReportingDelays.known_counts(
            table, length(days) + 1
        )
    end
end

@testitem "A past table holds no later report" setup = [LineLists] begin
    # Every report is made after the date asked for, or on it.
    date = start + Day(4)
    cases = fill(start, 6)
    reports = start .+ Day.(4:9)
    table = reporting_table(cases, reports; today, max_delay = 10)
    then = as_of(table, date)
    @test sum(table.zero_filled) == 6
    @test sum(then.zero_filled) == 1
    @test then.zero_filled !== table.zero_filled
end

@testitem "A table is only made by reporting_table" setup = [
    LineLists,
] begin
    days = start:Day(1):(start + Day(1))
    @test_throws "make a table with `reporting_table`" (
        ReportingDelays.ReportingTable([1 2; 0 0], days, last(days), (;))
    )
end
