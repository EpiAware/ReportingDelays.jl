@doc raw"""
Reporting delays that change with the date, for infectious disease modelling,
built from Distributions.jl objects.

# Examples

```julia
using ReportingDelays, Distributions, Dates
days = Date(2026, 1, 5):Day(1):Date(2026, 2, 1)
weekend = [0, 0, 0, 0, 0, -1, -1]
delay = weekday_effect(LogNormal(1.0, 0.5), weekend; days)
expected(delay, fill(100, length(days)))
```
"""
module ReportingDelays

# Module-scope `using` and `import` statements live here, not in the
# included files.
# CensoredDistributions is loaded for the masses `delay_masses` gives a
# continuous delay, which come from double interval censoring it.
using CensoredDistributions: CensoredDistributions
import ComposableRecurrences: Convolution
using ComposableRecurrences: Primary, TimeVarying, delay_lags, delay_masses
using Dates: Date, Day, dayofweek
using Distributions: DiscreteNonParametric
using ModifiedDistributions: apply_hazard_effects, thin
using PrecompileTools: @compile_workload, @setup_workload
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS,
    TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

export changed_on, delay_on, expected, report_date_effect, weekday_effect,
    weekly_batch
public DelayByDay, report_dates

include("delay_by_day.jl")
include("masses.jl")
include("effects.jl")
include("changed_on.jl")
include("weekly_batch.jl")
include("expected.jl")
include("precompile.jl")

end # module ReportingDelays
