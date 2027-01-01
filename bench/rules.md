# Benchmark conventions

Rules for the benchmarks in `bench/`. They keep the numbers comparable between changes and honest about what a time
on one machine means.

## Layout

- `bench/bench_<name>.jl` mirrors `test/test_<name>.jl`: it measures the code that the test of the same name checks.
  Not every test file needs a benchmark; a new benchmark file takes the name of the test file it mirrors.
- `bench/runbench.jl` runs suites, as `test/runtests.jl` does:
  `julia --project=. bench/runbench.jl [suite ...] [--quick] [--out=FILE] [--label=NAME]`.
- `bench/harness.jl` holds the measuring and recording code, `bench/fixtures.jl` the inputs. A suite file only
  defines cases.
- `bench/abba.jl` compares two versions of the code (A/B, Sect. "Comparing versions"); `bench/report.jl` turns
  results into Markdown for the summary of a CI job and for the documentation.
- Results go to `bench/results/` (not tracked; `nogit*` or an explicit `--out`).

## Inputs

- Only inputs in the repository: the interiors of `res/interior_data/` and the configuration `test/test.toml`, changed
  in the case itself. No local fixtures, no downloads.
- Fixed orbits and frequencies. Random inputs only with a fixed seed.
- Except for the parts of `run_tides` (`bench_stages.jl`), every case runs through a public entry point (`run_tides`, or a
  function a test also calls), so that the same case
  can run on an older version of the code in an A/B comparison (`legacy_keys!` in `bench/fixtures.jl` sets the phase viscosities that
  versions without interfaces read). The parts of `run_tides` exist only since the split into stages. A case that a version cannot run is recorded as an
  error, not skipped silently.

## Measuring

- One Julia thread and one BLAS thread, unless the case measures threading (its name says so).
- The first call of a case compiles and is not timed.
- A case is repeated until about one second of timed calls, with at least three and at most 30 calls (`--quick`:
  0.3 s, at most 20 calls). The time of a case is its fastest call: load on the machine only adds time, so the minimum
  varies least between runs. Recorded: the minimum and the median time, the allocated memory and the GC share.
- Cases start cold: a new output folder, so no table of an earlier call. A case that starts warm (the output folder of
  the earlier call, as in a coupled PROTEUS run) says so in its name.
- A case that runs Veitchii also records the solver storage `storage_MiB`: the bytes held by its largest solve
  (node matrices, gap rows, elimination storage, node states) and by its largest error estimate (coarse solution,
  halved-grid rows, band matrix), from the array sizes (`Veitchii.storage_peaks`). It is the same in every call and on
  every machine, so a change between A and B is a change of the code, listed with the results. It does not count the
  memory of concurrent calls, the compiler or garbage between collections; `Sys.maxrss` holds those, for the whole
  process. A rise between A and B needs its reason in the pull request.
- Each case also records at least one result (a Love number, a power, a number of solves). A speed-up that changes the
  result beyond rounding is a change of the result, and the comparison reports it.

## Reporting times

- An absolute time holds only for the machine it was measured on. Every result file stores the host, the CPU, the
  Julia version, the commit and a hash of the sources.
- Every run also times two calibration kernels (dense complex LU, a scalar loop). The cost of a case is given in
  calibration units: its time over the geometric mean of the two kernels. This removes most of the speed of
  the machine, not all of it (cache size, memory bandwidth). Treat it as a guide within a factor of about 1.5 between
  machines.
- A claim that a change is faster or slower rests on an A/B comparison on one machine, never on two separate runs.
  Separate runs on a shared node differ by 15 to 80 % with its load.

## Comparing versions (A/B)

- `bench/abba.jl` runs A and B in alternating order, A B B A per round, each in a fresh Julia process with its own
  sources. Load that changes slowly then falls on both alike.
- The result per case is the ratio B/A of the fastest times of all rounds, with its range over the single rounds. A change counts as
  faster or slower only when the whole range lies below or above 1 by more than the noise; otherwise the
  verdict is "no change".
- The noise of a case is the largest difference between the two runs of one version in a round, and at least 5 %: a
  disturbed case needs a larger change for a verdict.
- Run A against itself once to see the noise of the machine.
- Results that differ between A and B by more than 1e-8 relative, or that are NaN or infinite in one of them only, are
  listed separately.

## Budget

- `--quick` runs every suite in a few minutes on a laptop (the CI benchmark job uses it). Without `--quick`, the whole
  set takes about 15 to 30 minutes on one core.
- A new case should cost less than 10 s per call; longer cases belong in a study, not in the benchmarks.
