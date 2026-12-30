# Testing and profiling

### Quick start

Run the fast tests from the root of the repository before you open a pull request.
For the full set of solver and reference cases, run all four tiers.

```bash
julia --project=. test/runtests.jl fast
julia --project=. test/runtests.jl all
```

With no argument, the runner selects `all`.
It prints the number of checks and the elapsed time for each file.
A failed check, a file with no checks or a time above the limit gives a nonzero exit code.

| Tier | What to check | Limit per file |
|:---|:---|---:|
| `unit` | Individual functions and their physical limits | 30 s |
| `smoke` | One small calculation with each tidal solver | 60 s |
| `integration` | Interactions between layers and solvers | 300 s |
| `slow` | Long calculations with two phases | 3600 s |

The fast suite runs the smoke and unit tests.
Their file times must add up to less than 150 s.
These times include compilation during each test.

### Run a single test file

Pass a tier name or the part of the filename between `test_` and `.jl`.
For example, the first command selects `test/test_fluid_heating.jl` and the setup checks.
The second command runs all unit tests in reverse order to expose any dependence on shared state.

```bash
julia --project=. test/runtests.jl fluid_heating
REVERSE_TESTS=true julia --project=. test/runtests.jl unit
```

The `model_inputs` selection runs the timed smoke tests after setup so that Julia compiles the solvers before the input checks.
Use `0` or `none` for setup alone.

### Add a test

Place the file in `test/` and declare its tier once, for example `const TIER = :unit`.
The runner includes each file in its own module.
Import the packages you use and group related checks in a Julia `@testset`.
For a physical quantity, compare the result with an independent calculation or a known limit.
State the units and choose a tolerance that distinguishes the expected result from a plausible error.

### Coverage

Run both commands from the same directory.
The first records which lines ran and saves the checks for [Latest results](@ref).
The second reads the counters and writes the report to `coverage.md` and the line counts to `coverage.info`.

```bash
TEST_RESULTS=tests.json julia --project=. --code-coverage=user test/runtests.jl all
TEST_RESULTS=tests.json julia --project=. test/runcoverage.jl
```

Each test run clears the old coverage counters.
Read the report before you start another run.
For a complete set of results, the coverage check uses the higher of the minimum in `test/coverage_floor.toml` and the one in `badges/coverage_floor.toml`, if present.
The automatic increase stops at 90%.

### Profiling

Use the profiler to locate expensive calls in a tidal calculation.
With no arguments, it reads `test/test.toml` and writes the flame graph to `profile_report/profile.html`.

```bash
julia --project=. test/runprofiler.jl
```

### CI/CD pipeline

The pull request job in `.github/workflows/runtests.yml` has 10 minutes for setup, fast tests and reports.
It rejects a decrease in the minimum set by the base commit.
Codecov labels this run `unit-tests`.

Pushes to `main` and the nightly workflow run all tiers with the Codecov flag `nightly`.
The schedule in `.github/workflows/nightly.yml` requests a run at 03:00 UTC each day.
You can also start it by hand.
For the current commit on `main`, the workflow publishes the test counts and coverage minimum on the `badges` branch.
Each count includes the passed assertions in nested test sets once.
