# Benchmarking

The benchmarks in `bench/` measure the cost of the models on fixed inputs, so that a change can be checked for speed
as the tests check it for correctness. Their conventions are in `bench/rules.md`.

### Layout

`bench/bench_<name>.jl` mirrors `test/test_<name>.jl` (`stages` has no test file):

| Suite | What is timed |
| :--- | :--- |
| `solid1d`, `solid1d_relax`, `solid1d_mush`, `solid1d_mush_relax` | the model on the solid segment of the interior, one mode (2, 2, 1) |
| `fluid1d_relax` | the whole column, one mode, at grid spacings 300 to 3000 m and 30 to 300 m |
| `hansen` | the Hansen coefficients of the degree-2 forcing at e = 0.1, 0.5 and 0.9 |
| `stages` | the parts of `run_tides` one by one, from the configuration to the output |
| `obliqua` | `run_tides` end to end with `test/test.toml`, adaptive spectrum at e = 0.1 and 0.5 |

```@raw html
<!-- Restore with the Veitchii code:
| `veitchii` | the whole column, one mode, both profiles, cold (new output folder) and warm (grid of the previous call) |
| `response` | the adaptive spectrum at e = 0.5 with frequency tables on and off, cold and warm | -->
```

The inputs are `test/test.toml` and three interiors of `res/interior_data/` (two for the `solid1d` suites, none for `hansen`); with `--quick` a suite uses at most one interior.

### Running

```bash
julia --project=. bench/runbench.jl                     # every suite
julia --project=. bench/runbench.jl fluid1d_relax hansen --quick
julia --project=. bench/report.jl run bench/results/<file>.json    # Markdown table of a run
```

Each case is called once untimed (compilation), then timed repeatedly for about one second (3 to 30 times; with
`--quick` 0.3 s and at most 20 times). A short case is timed over many calls at once. The time of a case is its fastest one, as load on the machine only adds time. The run records the
minimum and median time, the memory, and at least one result per case (for example a Love number or the
power), together with the machine, the commit and a hash of the sources.

### Comparing two versions

```bash
julia --project=. bench/abba.jl --a=main --b=. --rounds=3 --quick
```

`--a` and `--b` are git refs (checked out once under `bench/nogit_trees/`) or project directories. Each round runs
A, B, B, A, every run in a fresh Julia process with its own sources and the benchmark files of the current checkout.
The comparison gives, per case, the ratio B/A of the fastest times, its range over the rounds, and calls a
case faster or slower only when every round lies beyond the noise (5 % by default, or the spread between equal runs if that is larger). Results with a relative difference above 1e-8 between A and
B are listed separately. Running a version against itself shows the noise of the machine.

### Reading the times

An absolute time holds only for the machine it was measured on. Every run therefore also times two calibration
kernels, a dense complex LU and a scalar loop, and reports the cost of each case in calibration units (its time
over the geometric mean of the two kernels). This removes most of the speed of the machine but not all of it, so costs
from different machines agree only to within a factor of about 1.5. A statement that a change is faster or slower
needs an A/B comparison on one machine.

### Continuous integration

The workflow `.github/workflows/bench.yml` runs the quick suites and an A/B comparison (two rounds) against the base of
the change (on `main`: the newest entry of the performance history). It runs on every push to `main` that touches `src/`,
`bench/`, `Project.toml` or the workflow file, on pull requests with the label `benchmark`, and
by hand. The tables appear in the summary of the job, and the files are kept as the artifact `bench-results`.

After a push to `main` the job also adds one entry to the performance history on the branch `bench-data`
(`bench/history.jl`): per suite, the cost of the quick run and the A/B step against the previous state of `main`. The
documentation is then rebuilt, and its page [Latest results](@ref) shows the tests and benchmarks of each part of the code.

Its charts give the time of a suite relative to its first entry, as the product of the A/B steps. Each step is measured
on one runner, so the curve does not depend on the runner. The error bars are the range over the A/B rounds, added in
quadrature along the curve: a drift of a few per cent over many changes is not by itself a slow-down. A suite without
an A/B step at a change counts as unchanged there.

The documentation preview of a pull request shows the tests and benchmarks of that pull request, with the history of
`main`. It takes the latest successful benchmark run and the latest finished test run: to include later ones, re-run the workflow `Docs` after them.

### Previewing the results page

```bash
TEST_RESULTS=$PWD/bench/results/tests.json julia --project=. test/runtests.jl
julia --project=. bench/runbench.jl --quick --out=bench/results/latest.json
```

Then build the documentation with `TEST_RESULTS` and `BENCH_RESULTS` set to these files, and `BENCH_ABBA` and
`BENCH_HISTORY` to the directories of an A/B comparison and of history entries if there are any.
