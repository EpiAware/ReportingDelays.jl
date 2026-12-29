@doc raw"""
Reporting delays that change with the date, for infectious disease modelling,
built from Distributions.jl objects.

# Examples

```julia
using ReportingDelays, Distributions, Dates
days = Date(2026, 1, 5):Day(1):Date(2026, 2, 1)
weekend = [0, 0, 0, 0, 0, -1, -1]
delay = weekday_effect(LogNormal(1.0, 0.5), weekend; days)
Convolution(delay)(fill(100, length(days)))
```
"""
module ReportingDelays

# Module-scope `using` and `import` statements live here, not in the
# included files.
# CensoredDistributions is loaded for the masses `delay_masses` gives a
# continuous delay, which come from double interval censoring it.
using CensoredDistributions: CensoredDistributions
import ComposableRecurrences: Convolution
import Distributions: logpdf
import EpiAwareADTools: map_params
using ComposableRecurrences: Primary, TimeVarying, delay_lags, delay_masses
using Dates: Date, Day, dayofweek
using Distributions: Binomial, DiscreteNonParametric, Poisson,
    UnivariateDistribution, mean, ntrials, succprob
using EpiAwareADTools: Constant, forward_differentiated, nondifferentiable,
    primal
import ModifiedDistributions: thin
using ModifiedDistributions: apply_date_effects
using PrecompileTools: @compile_workload, @setup_workload
using Random: AbstractRNG, default_rng
using SpecialFunctions: loggamma
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS,
    TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

export Convolution, as_of, changed_on, complete, delay_on, final_totals,
    released_on, report_date_effect, reported_by, reporting_table, thin,
    weekday_effect
public DelayByDay, ReportingTable, known_counts, report_dates

include("delay_by_day.jl")
include("masses.jl")
include("effects.jl")
include("changed_on.jl")
include("released_on.jl")
include("thin.jl")
include("reported_by.jl")
include("reporting_table.jl")
include("as_of.jl")
include("score.jl")
include("complete.jl")
include("final_totals.jl")
include("precompile.jl")

end # module ReportingDelays
