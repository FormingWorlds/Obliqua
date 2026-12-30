# Testing and profiling

Use the fast tests to check a change to a tidal solver.
The full suite also checks how the solvers interact and compares their results with reference calculations.
Use the profiler to find where a calculation spends most of its time.

### Quick start

!!! warning
    Save any files you need from `out/` before you run the tests.
    The runner deletes this directory and creates it again.
    It also removes all `.cov` files in the repository and every file that matches `coverage.*` in the repository root.
    Save the coverage report before you start another run.

From the repository root, install the project dependencies and run the fast tests before you open a pull request.
For the full set of solver and reference cases, run all four tiers.

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl fast
julia --project=. test/runtests.jl all
```

With no argument, the runner selects `all`.
It prints the number of checks and the elapsed time for each file.
A failed check, a file with no checks or a time above the limit gives a nonzero exit code.

| Tier | What the tests cover | Limit per file |
|:---|:---|---:|
| `unit` | Short checks of functions, physical limits and solver inputs, including small `run_tides` cases | 30 s |
| `smoke` | One small calculation with each tidal solver | 120 s |
| `integration` | Interactions between layers and solvers | 300 s |
| `slow` | Long calculations with two phases | 3600 s |

The fast suite runs the smoke and unit tests.
It fails if the sum of the file times reaches 240 s.
The time limits reflect the speed of the GitHub runner and also apply to local runs.
Each file time includes the time Julia spends compiling code while the file runs.

### Select a tier or a file

Pass a tier name or the part of the filename between `test_` and `.jl`.
For example, the first command selects `test/test_fluid_heating.jl` and the setup checks in `test/test_setup.jl`.
The second command runs all unit tests in reverse order to expose any dependence on shared state.

```bash
julia --project=. test/runtests.jl fluid_heating
REVERSE_TESTS=true julia --project=. test/runtests.jl unit
```

Set `REVERSE_TESTS=true` to reverse `all`, `fast` or any one tier.
A named file keeps its prerequisites in order.
For `model_inputs`, the runner loads `test/test_smoke.jl` after setup and before `test/test_model_inputs.jl`.
Julia then compiles the solvers during the smoke tests.
Use `0` or `none` for setup alone.

### Add a test

Name the file `test/test_<name>.jl` so the runner can find it.
Declare the tier on a line of its own, for example `const TIER = :unit`.
Use the spacing shown, with no indentation or trailing comment.
Each file must declare exactly one of the four tiers in the table.
The runner includes each file in its own module.
Import the packages you use and group related checks in a Julia `@testset`.
For a physical quantity, compare the result with an independent calculation or a known limit.
State the units and choose a tolerance that distinguishes the expected result from a plausible error.

### Coverage

Run both commands from the root of the repository.
The first records which lines ran and saves the test results in `tests.json`.
The documentation build uses a file in this format for [Latest results](@ref).
The second command reads the coverage counters and writes the report to `coverage.md`.

```bash
TEST_RESULTS=tests.json julia --project=. --code-coverage=user test/runtests.jl all
TEST_RESULTS=tests.json julia --project=. test/runcoverage.jl
```

Run the second command before another test run clears the counters.
The other coverage files are `coverage.total` (percentage), `coverage.info` (LCOV) and `coverage.json` (Codecov).

The full suite must meet the minimum in `test/coverage_floor.toml`.
If `badges/coverage_floor.toml` sets a higher minimum, that value applies.
After a successful check, the script writes the counts to `badges/tests-*.json` and the minimum to `badges/coverage_floor.toml`.
It rounds coverage down to two decimal places and raises the minimum up to 90%.
It never lowers the minimum.

### Profiling

Use the profiler to locate expensive calls in a tidal calculation.
With no arguments, it reads `test/test.toml` and writes the flame graph to `profile_report/profile.html`.

```bash
julia --project=. test/runprofiler.jl
```

To use a different input file, pass its path after the script name.
A second argument sets the directory for the report.
The terminal lists up to ten source locations ranked by sample count.

### Continuous integration (CI)

If you change the dependencies in `Project.toml`, copy `.github/ci-manifest.toml` to `Manifest.toml` in a clean checkout of your branch.
Run `julia --project=. -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'` with Julia 1.13.5, then copy `Manifest.toml` back to `.github/ci-manifest.toml` and commit it with `Project.toml`.

The pull request job in `.github/workflows/runtests.yml` has 10 minutes for setup, fast tests and reports.
It rejects a decrease in the minimum set by the base commit.
It reports fast coverage with the Codecov flag `unit-tests`.
Only the full suite compares measured coverage with the minimum.

Pushes to `main` and the nightly workflow run all tiers with the Codecov flag `nightly`.
The schedule in `.github/workflows/nightly.yml` requests a run at 03:00 UTC each day.
You can also start it by hand.
For the current commit on `main`, the workflow publishes the test counts and coverage minimum on the `badges` branch.
Each count includes the passed assertions in nested test sets once.
