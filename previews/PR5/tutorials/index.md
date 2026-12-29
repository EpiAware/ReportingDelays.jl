# Tutorials

These pages are for people who analyse case counts or line lists and know some Julia. You don't need to have used the other EpiAware packages. If you know EpiNow2 or epinowcast, the ideas will be familiar: a delay from case to report, effects by day of the week, and recent days that are still filling in.

## Set up

Each page names the packages it loads. The docs environment of the repository has them all, at versions that work together:

```sh
git clone https://github.com/EpiAware/ReportingDelays.jl
cd ReportingDelays.jl
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs
```

## Where to start

With daily counts, start with [fitting daily counts with weekend effects](/tutorials/counts#counts), which works back from the reports to the cases on each day. With a row for each person, start with [fitting a delay to a line list](/tutorials/linelist#linelist), which estimates a delay and its weekend effects while reports are still coming in. To say how many cases there will be once all the reports are in, go to [nowcasting from a line list](/tutorials/nowcast#nowcast).

The other pages each show one pattern, in any order:
- [Fewer reports at weekends](/tutorials/weekend#weekend) looks at a weekend effect up close and adds a public holiday.

- [A delay that changed on a date](/tutorials/changed#changed) switches to faster reporting part of the way through.

- [Counts published once a week](/tutorials/batch#batch) holds reports for a weekly release, and for an office that closes at weekends.

- [Reports that are later withdrawn](/tutorials/withdrawn#withdrawn) works out the reports added and removed on each day.

For more:
- Full interface: [Public API](/lib/public#public-api).

- The packages underneath, and those in R: [Related packages](/index#Related-packages).

- Problems and questions: open an issue on the [GitHub repository](https://github.com/EpiAware/ReportingDelays.jl).
