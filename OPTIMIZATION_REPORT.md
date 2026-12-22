# Optimization Review

## Scope and method

This is a static review of the tracked repository (87 Python files, 27 notebooks, and 30 tracked JSON files). No representative ORB5 inputs, runtime profiles, or project-level test/build configuration were available, so the performance impact of each item should be confirmed with real workloads before refactoring.

## Findings

### 1. Reduce Python overhead in constants-of-motion grid scans — high priority

[`scripts/CoM_general.py`](scripts/CoM_general.py#L208) and [`scripts/CoM_trajectories_universal.py`](scripts/CoM_trajectories_universal.py#L216) iterate over 500 `P_phi` values and, on every iteration, allocate and scan a full geometry-grid `val` array to obtain extrema. The `const_mu` branches repeat the same full-grid pattern ([`CoM_general.py`](scripts/CoM_general.py#L243), [`CoM_trajectories_universal.py`](scripts/CoM_trajectories_universal.py#L235)). Work scales with the number of grid cells times the scan length, with Python-loop and temporary-array overhead on top.

**Recommendation:** benchmark a chunked NumPy broadcast over `P_phi` (rather than materializing all 500 grids at once) and reduce extrema across grid axes per chunk. Keep the existing clipping behavior for minima, and compare all returned arrays against the current implementation on representative `.npz` and `.h5` inputs. These two scripts contain near-identical calculation blocks, so a shared implementation could also prevent optimization drift.

### 2. Make ad-hoc flux integration linear-time — medium priority

The ad-hoc branches in [`scripts/CoM_general.py`](scripts/CoM_general.py#L68) and [`scripts/CoM_trajectories_universal.py`](scripts/CoM_trajectories_universal.py#L77) compute each integral by re-integrating the entire prefix of `integrand`. This is quadratic in the radial-grid length.

**Recommendation:** compute adjacent trapezoid areas once and take a cumulative sum, reducing the integration to linear work while retaining the same trapezoidal rule. Check the full profile and endpoint against the existing calculation; the current fixed grid has only 500 points, so this may be a modest speedup until the resolution grows.

### 3. Replace nested Python summation in `tot_P` — medium priority

[`scripts/gamma_MPR.py`](scripts/gamma_MPR.py#L45)–[`scripts/gamma_MPR.py`](scripts/gamma_MPR.py#L48) sum `jdote[it, imu, iv]` with three nested Python loops. NumPy can perform the same unweighted per-time sum in compiled code with a reduction over the `mu` and velocity axes.

**Recommendation:** benchmark a reduction such as `jdote.sum(axis=(1, 2))`, after confirming the array axis order from the HDF5 dataset. Preserve the current unweighted sum; introducing coordinate-spacing weights would change results, not just performance.

### 4. Lower fallback overhead in frequency calculation — conditional priority

[`sandbox/DTT_3345/frequency_calc_DTT_new.py`](sandbox/DTT_3345/frequency_calc_DTT_new.py#L100)–[`sandbox/DTT_3345/frequency_calc_DTT_new.py`](sandbox/DTT_3345/frequency_calc_DTT_new.py#L112) falls back to [`process_chunk_safe`](sandbox/DTT_3345/frequency_calc_DTT_new.py#L36) after a bulk chunk fails. That path writes per-point JSON input/output files and launches the external CLI separately for every point ([`frequency_calc_DTT_new.py`](sandbox/DTT_3345/frequency_calc_DTT_new.py#L13), [`frequency_calc_DTT_new.py`](sandbox/DTT_3345/frequency_calc_DTT_new.py#L62)). The overhead can dominate when chunks contain many points, but this only affects runs that hit the fallback.

**Recommendation:** measure fallback frequency and cost first. If material, isolate failures by recursively splitting failed chunks and run successful subchunks in bulk, retaining single-point execution only for irreducible failures. Verify that failed points still map to `null` at the correct original indices.

### 5. Review tracked generated JSON volume — low priority (storage/I/O)

The repository tracks 30 JSON files totaling about 11.4 MB; several frequency and initialization datasets are hundreds of kilobytes each. [`.gitignore`](.gitignore#L235) ignores `*.json`, but that does not remove files already tracked.

**Recommendation:** identify which generated results are reproducible and which are required inputs before changing storage. Consider keeping small canonical inputs in version control and compressing or externally archiving reproducible result sets with provenance and regeneration instructions. This mainly reduces checkout and repository-history size; it is not an in-run compute optimization.

## Suggested order

1. Profile the two constants-of-motion scans with representative geometry sizes, then implement chunked vectorization if they are a material runtime cost.
2. Replace the repeated-prefix integration and nested `tot_P` loops; both are localized changes with straightforward numerical-equivalence checks.
3. Optimize the frequency fallback only if measurements show it is used often enough to matter.
4. Treat generated-data cleanup as a separate reproducibility/storage decision.

For each computation change, compare outputs against the current version using real input files and explicit numerical tolerances. No speedup percentages are claimed because the repository does not include benchmark inputs or timings.
