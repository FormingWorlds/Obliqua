# Benchmarking

The benchmarks in `bench/` measure the cost of the models on fixed inputs, so that a change can be checked for speed
as the tests check it for correctness. Their conventions are in `bench/rules.md`.

## Layout

`bench/bench_<name>.jl` mirrors `test/test_<name>.jl`:

| Suite | What is timed |
| :--- | :--- |
| `solid1d`, `solid1d_relax`, `solid1d_mush`, `solid1d_mush_relax` | the model on the whole interior, one mode (2, 2, 1) |
| `fluid1d_relax` | the whole column, one mode, at grid spacings 300 to 3000 m and 30 to 300 m |
| `veitchii` | the whole column, one mode, both profiles, cold (new output folder) and warm (grid of the previous call) |
| `hansen` | the Hansen coefficients of the degree-2 forcing at e = 0.1, 0.5 and 0.9 |
| `response` | the adaptive spectrum at e = 0.5 with frequency tables on and off, cold and warm |
| `obliqua` | `run_tides` end to end with `test/test.toml`, adaptive spectrum at e = 0.1 and 0.5 |

The inputs are the interiors of `res/interior_data/` and `test/test.toml`; `--quick` uses one interior.

## Running

```bash
julia --project=. bench/runbench.jl                     # every suite
julia --project=. bench/runbench.jl veitchii response --quick
julia --project=. bench/report.jl run bench/results/<file>.json    # Markdown table of a run
```

Each case is called once untimed (compilation), then repeatedly for about one second (three to ten calls). The run
records the median and minimum time, the memory, and at least one result per case (a Love number, the power, the
number of solves), together with the machine, the commit and a hash of the sources.

## Comparing two versions

```bash
julia --project=. bench/abba.jl --a=main --b=. --rounds=3 --quick
```

`--a` and `--b` are git refs (checked out once under `bench/nogit_trees/`) or project directories. Each round runs
A, B, B, A, every run in a fresh Julia process with its own sources and the benchmark files of the current checkout.
The comparison gives, per case, the ratio B/A of the median times for each round, its median and range, and calls a
case faster or slower only when every round lies beyond the noise (5 % by default). Results that differ between A and
B are listed separately. Running a version against itself shows the noise of the machine.

## Reading the times

An absolute time holds only for the machine it was measured on. Every run therefore also times two calibration
kernels, a dense complex LU and a scalar loop, and reports the cost of each case in calibration units (the median time
over the geometric mean of the two kernels). This removes most of the speed of the machine but not all of it, so costs
from different machines agree only to within a factor of about 1.5. A statement that a change is faster or slower
needs an A/B comparison on one machine.

## Continuous integration

The workflow `.github/workflows/bench.yml` runs the quick suites and an A/B comparison (two rounds) against the base of
the change: on every push to `main` that touches `src/` or `bench/`, on pull requests with the label `benchmark`, and
by hand. The tables appear in the summary of the job, and the files are kept as the artifact `bench-results`.

After a push to `main` the job also adds one entry to the performance history on the branch `bench-data`
(`bench/history.jl`): per suite, the cost of the quick run and the A/B step against the previous state of `main`. The
documentation is then rebuilt, and its page [Benchmark results](@ref) plots the history: the time of each suite
relative to its first entry (the product of the A/B steps), and the cost in calibration units. Each step is measured
on one runner, so the chained curve does not depend on the runner; its noise adds up along the chain, so a drift of a
few per cent over many changes is not by itself a slow-down.
