# Package construction plan: import, static-test calibration, trimming

Status: draft for discussion · Branch: `plan/import-calibration-roadmap`

This plan covers the first part of the pipeline:

1. **Import** data from any GPS logger: built-in loggers plus loggers the user defines.
2. **Calibrate**: analyse static and movement tests recorded on the same devices, giving an error estimate per device.
3. **Flag**: feed those error estimates into the existing quality flags. Nothing is deleted.
4. **Trim**: mark fixes before and after the real deployment of each individual.

Each task is sized for one working slot of about 1–3 hours. Each one ends in a small, testable piece: a function, a test or a doc page. Task IDs (e.g. `L3`) are used for dependencies.

---

## 0. Design decisions (agree on these before coding)

| # | Decision | Proposal |
|---|---|---|
| D1 | Canonical fix schema | Every reader returns the same columns:<br>• Required: `track_id`, `device_id`, `logger`, `datetime` (POSIXct, **UTC**), `lat`, `lon` (WGS84 decimal degrees), `hdop`<br>• Optional: `height_m`, `n_sat`, `speed_mps`, `heading_deg`, `fix_ok`, `lock_time_s`, `record_n`<br>• `source_file`<br>Missing optional columns are `NA`, never absent. |
| D2 | Logger definitions | A **logger spec** is a YAML file (or the matching R list) that describes one device format. Built-in specs live in `inst/loggers/` (Columbus P-10 Pro, CatLog, ArcTrack). Users write their own with `define_logger()`. There is one generic reader and no per-device code. |
| D3 | Time | Every timestamp is converted to UTC on import, using the time zone in the logger spec. Trim windows the user types are read in the site's local time zone (given in the deployment table) and converted to UTC. |
| D4 | Identity | A **deployment table** links each data file (or device ID plus a time span) to an individual and site. This replaces relying on the filename alone, which ArcTrack files can't support (they are named `deviceID-downloadtime.csv`). The current filename convention stays as one way to build the table automatically. |
| D5 | Error estimates | An **error table** (one row per device, or per device model and site) holds the estimate, the method, the test design and where it came from (`static_test`, `pooled`, `user_override`). The flags read from this table, so overriding a value is just editing a row. |
| D6 | Flag, don't delete | Unchanged. Trimming and failed fixes get flags too (`flag_trim`, `flag_nofix`), so nothing is removed until the user filters. |
| D7 | Reference point in static tests | Default: the **median centre**, computed in local metres. It is robust to the occasional wild fix, which pulls a mean centroid off. The mean centroid stays available as an option. A surveyed reference coordinate can be supplied instead (see design `known_point`). |
| D8 | Which statistic drives flags | Report several statistics per device: median, mean, RMSE, CEP50, R95. The **median deviation** is the headline "device error". The distance gate in `filter_angle()` currently uses a p95. Proposal: the user picks the statistic used for gating (`error_stat = "p95"` by default), and the report always shows all of them. *Needs your decision.* |

---

## Milestone 0: Foundations

- [ ] **F1. Make the package build again.**
  - Remove the stray `}` in `R/contact_probabilities.R` and move that file to `dev/` for now. Do the same with `risk_assessment.R`, `base_raster.R` and `base_rasters.R`: they are outside this plan's scope and currently break the build.
  - Add `dev/` to `.Rbuildignore`.
  - Done when `devtools::check()` runs without errors.
- [ ] **F2. Set up the test infrastructure.**
  - Run `usethis::use_testthat(3)`.
  - Add a small anonymised fixture for each logger in `tests/testthat/fixtures/`: about 50 rows each of Columbus, CatLog and ArcTrack. The ArcTrack fixture should include `LAT = 0` rows and a timestamp in 2080.
  - Add one static-test fixture with 3 devices × 24 h, thinned.
- [ ] **F3. Write the canonical schema helper.** Internal `.as_fixes()` checks a tibble against D1: types, required columns, adds missing optional columns as `NA`, sorts by track and time. Include unit tests.
- [ ] **F4. Rename the package** (see the naming section at the end). Change the `Package:` field, `README.md`, `CITATION`, the vignette and the GitHub repo name (GitHub redirects the old URL). Add a NEWS entry.
- [ ] **F5. Investigate the CatLog datetime issue.** In the Chad run, 38.4M of 39.2M fixes had "duplicate datetime" and NA speed, which suggests `datetime` is `NA` for CatLog files. Check this on one raw file and write a regression test. (The generic reader in L4 replaces this code, but the test should carry over.)

## Milestone 1: Logger specifications (import)

- [ ] **L1. Write the logger spec format.** Document every field in `vignettes/logger-specs.Rmd`. Fields:
  - `name`, `manufacturer`, `model`
  - File layout: `format` (csv/tsv/txt), `delim`, `decimal_mark`, `encoding`, `skip` (or `header_row_pattern` for files with a banner)
  - `signature`: how to recognise the file for auto-detection (e.g. first cell matches `Name:CatLog`, or the header contains `DT,LAT,LNG`)
  - `columns`: maps canonical names to the file's column names. Either `datetime`, or `date` + `time`.
  - `time`:
    - `format`: lubridate orders such as `"ymd HMS"`, or one of `"unix_s"`, `"unix_ms"`, `"compact_yymmdd_hhmmss"`
    - `tz`: e.g. `"UTC"` or `"Africa/Kampala"`
  - `coords`: `style` (`decimal`, `hemisphere_suffix` like `12.34N`, `nmea_ddmm`) and `datum`
  - `units`: speed (km/h, m/s, knots), height (m/ft) and height reference (ellipsoid/MSL)
  - `no_fix`: how failed fixes are encoded, e.g. `lat == 0 & lon == 0`, or a status column value
  - `device_id`: a column name, a regex on the filename, or `NULL` (taken from the deployment table)
- [ ] **L2. Write the spec parser and validator.** `read_logger_spec(path)` and an internal `.validate_spec()`. Error messages should say exactly which field is wrong or missing. Unit tests cover valid and broken specs.
- [ ] **L3. Write `define_logger()`.** An R function with the same fields as arguments that returns a spec object, with `write_logger_spec(spec, path)` to save it as YAML. This is the "add your own logger" entry point. Required: datetime (or date + time), lat, lon, hdop, tz, time format.
- [ ] **L4. Write the generic reader** `read_fixes(file, logger)`, which applies a spec to one file: skip the banner → rename columns → parse time to UTC → convert coordinates → convert units → set `fix_ok` → `.as_fixes()`. Unit tests use the three fixtures.
- [ ] **L5. Add built-in specs.** `inst/loggers/columbus_p10pro.yml`, `catlog.yml` and `arctrack.yml`, written from the current reader code and the ArcTrack manual. Check each against its fixture, and check Columbus and CatLog output against the current loaders on the same files.
- [ ] **L6. Add the logger registry.** `list_loggers()` shows the built-in ones plus any registered this session. `register_logger(spec)` adds a user spec. `detect_logger(file)` finds the matching spec by its `signature`. Ambiguous or no match gives an informative error.
- [ ] **L7. Write `preview_logger(file, logger)`.** A dry run on the first ~20 rows that prints the parsed table, the time range in UTC and local time, the coordinate range and warnings. Users check a new spec with this before running on everything.
- [ ] **L8. Write the batch importer** `import_fixes(dir_or_files, logger = "auto" | name | spec, deployments = NULL)`. It replaces the reading part of `load_dog_data()`:
  - recursive file discovery
  - skip empty files (with a warning)
  - progress bar
  - an import log: file, logger, number of rows, number of no-fix rows, time range, warnings
- [ ] **L9. Add ArcTrack-specific QC**, as generic spec options that ArcTrack happens to use:
  - Gaps in `record_n` → an incomplete-download warning
  - `lock_time_s` equal to the timeout → `fix_ok = FALSE`
  - Timestamps on no-fix rows are untrustworthy → `datetime_trusted = FALSE`
- [ ] **L10. Make `load_dog_data()` a thin wrapper** around `import_fixes()` plus the filename-based deployment builder (M2). Existing scripts should keep working, with a deprecation message pointing to the new functions.

## Milestone 2: Deployment table

- [ ] **P1. Define the deployment table schema.**
  - Required: `track_id`, `individual_id`, `site`, `logger`, and either `device_id` or `source_file`
  - Optional: `deploy_start`, `deploy_end` (local time), `tz_local`, `home_lat`, `home_lon`, plus any free metadata columns
  - Write a validator.
- [ ] **P2. Build deployments from filenames.** Move the current filename parsing (core key, session letters, version, comment) into `deployments_from_filenames(files, pattern = ...)`. It returns a deployment table, so the existing convention becomes one option among several.
- [ ] **P3. Build deployments from metadata.** `deployments_from_metadata(meta, ...)` builds the table from the Excel metadata (`load_metadata()` output), including collar-on/off times if those columns exist.
- [ ] **P4. Join fixes to deployments.** Join by file, or by `device_id` with the fix time inside the deployment span. That handles one device being reused on several individuals. Warn about fixes that match no deployment, or more than one.

## Milestone 3: Static tests and error estimation

Static-test files are imported with exactly the same logger specs as the tracking data (L4/L8). The user also writes a small **test sheet** describing the test: `test_id`, `device_id` or `source_file`, `design`, `start`, `end`, and `ref_lat`/`ref_lon`/`habitat` where the design needs them.

**Built-in designs** (the user picks one per test, and every default can be overridden):

| Design | Setup | Reference point | What it measures |
|---|---|---|---|
| `spaced_static` *(your current design)* | Several devices placed apart, each still for ~24 h | Each device's own median centre | Precision per device; differences between devices |
| `colocated_static` | Several devices at the same spot | Shared median centre of all devices | Precision, plus bias of each device relative to the others |
| `known_point` | Device(s) on a surveyed point | Surveyed coordinate supplied by the user | True accuracy (bias + precision) |
| `habitat_static` | Devices in different settings, e.g. open sky, under a roof, indoors, under trees | Median centre within each habitat | Error and fix success by habitat. This matters for animals that rest under roofs. |

- [ ] **S1. Write the test-sheet schema and `read_static_sheet()`.** Include a template generator `static_sheet_template(design)` that writes an empty sheet with the right columns.
- [ ] **S2. Write `import_static_tests(files, sheet, logger)`.** Import the files, attach `test_id`/`design`, and cut each recording to the start/end in the sheet. Fixes recorded while the device was carried to its spot shouldn't count.
- [ ] **S3. Project to local metres.** Write `.to_local_metres(lat, lon, lat0, lon0)`, an equirectangular projection around the reference point, accurate enough at these scales. It returns east/north offsets in metres. Unit test it against `haversine_m()`.
- [ ] **S4. Compute the reference point for each design**, giving `ref_lat`/`ref_lon` per device (or per group): median centre (default), mean centroid, or user-supplied.
- [ ] **S5. Write the error statistics** `summarise_static_error(tests, by = "device_id", min_fixes = ...)`. For each device it returns:
  - n fixes, fix success rate
  - median, mean, RMSE, CEP50, R95, 2DRMS
  - bias (distance from the reference point to the mean of the fixes; only for `known_point` and `colocated_static`)
  - median error by HDOP bin
  - height p99.9 (keeps the current height threshold)
  - Devices with too few fixes get a warning and are left out of pooled estimates.
- [ ] **S6. Write `estimate_error(tests, design = NULL, error_stat = "p95", pool_by = c("logger", "site"))`.** It returns the error table (D5):
  - one row per device
  - pooled rows (per logger model and site, as the median across devices) for devices or sites without their own test
  - `method`, `design`, `n_devices`, `source`
- [ ] **S7. Write `override_error(error_table, ...)`.** It sets or replaces values for given devices, loggers or sites, records `source = "user_override"` with an optional `note`, and prints what changed. This takes over from `height_overrides` / `force_height_overrides` / `baseline_dist_noise_m`.
- [ ] **S8. Plot: scatter of offsets.** `plot_static_scatter()`: east/north offsets (m) around the reference point, one panel per device, with CEP50 and R95 circles drawn. This is the main overview plot.
- [ ] **S9. Plot: comparison across devices.** `plot_static_error()`: the distribution of error per device as boxplots or strips, ordered by median, coloured by logger model, with the pooled estimate as a reference line.
- [ ] **S10. Plot: error vs. HDOP and vs. time of day.** `plot_static_diagnostics()`. Errors that change over 24 h (changing satellite geometry) or don't track HDOP are worth seeing before HDOP is used as a filter.
- [ ] **S11. Optional HDOP calibration.** Fit error ≈ UERE × HDOP for each logger model, to get an error estimate for each fix. This follows the calibration approach in **ctmm** (`uere.fit`; Fleming et al. 2020, *Methods Ecol Evol*), and it lets downstream analyses use error per fix instead of one number per device. Mark it as experimental.
- [ ] **S12. Write the static-test report.** `static_report(tests, error_table, file = "static_report.html")`: a parameterised R Markdown/Quarto report containing the S5 table, the S8–S10 plots, the final error table and any overrides. Users can attach it to a paper's supplement.

## Milestone 4: Movement tests

A person or a vehicle carries the device along a known path. This checks error while moving, and **whether the speed/angle filters wrongly flag real movement**.

| Design | Setup | Reference | Output |
|---|---|---|---|
| `known_route` | Walk a fixed route (a GPX/GeoJSON line supplied) | The route line | Distance from each fix to the route (median, p95) |
| `paired_track` | Carry the test device alongside a reference device (high-grade GNSS or phone) | Reference track, matched in time | Distance between the two tracks at matching times |
| `waypoint_stops` | Walk between marked waypoints and stand still at each for N minutes | Waypoint coordinates + stop times | Error while still vs. moving; how quickly fixes settle after a stop |

- [ ] **V1. Write the movement-test sheet and import**, reusing the logger specs and S1/S2. Read routes with `sf::st_read()`.
- [ ] **V2. Write the distance-to-route metric** (`known_route`): the perpendicular distance from each fix to the route line, in metres.
- [ ] **V3. Write the paired-track metric** (`paired_track`): interpolate the reference track to the test-device timestamps and compute the distance. The allowed time offset is a parameter.
- [ ] **V4. Write the waypoint metric** (`waypoint_stops`): per stop, error and how long until fixes are within R95 of the waypoint.
- [ ] **V5. Check the filters on movement tests.** Run `filter_hdop/speed/angle` on the movement test and report the false-flag rate (movement that was real but got flagged). This gives evidence for the 5.556 m/s and 150° defaults on each logger.
- [ ] **V6. Add movement results to the error table** as extra rows with `context = "moving"`, plus a plot (`plot_movement_test()`), and add both to the report from S12.

## Milestone 5: Using the error estimates in flags

- [ ] **E1. Join the error table to fixes.** `attach_error(fixes, error_table)` adds `error_m` (and `height_threshold`) per fix. It picks the most specific row available: device → logger + site → logger → user baseline. A `error_source` column records which one was used.
- [ ] **E2. Point `filter_angle()` at `error_m`** instead of `thresholds$dist_noise_m`, keeping the old argument as a deprecated alias.
- [ ] **E3. Point `filter_height()` at the error table's height threshold.** Skip it cleanly, with a message, for loggers without height (ArcTrack).
- [ ] **E4. Add `flag_nofix`** from `fix_ok`. Make `flag_summary()` handle any set of `flag_*` columns, not just the four it knows today.
- [ ] **E5. Remove `derive_site_thresholds()`.** Replace it with E1 plus S6, keeping a compatibility wrapper for one release.

## Milestone 6: Trimming to the real deployment

Every method only **flags** fixes (`flag_trim = TRUE`, with `trim_reason`) and writes a trim log of the cut-off applied to each track and why.

| Method | Argument example | Use case |
|---|---|---|
| `window` | `start = "2026-11-19 07:00", end = "2026-11-20 20:00"` | Same field window for every track |
| `per_track` | A table of `track_id, start, end` (or the `deploy_start`/`deploy_end` columns in the deployment table) | Collar-on/off times recorded in the field |
| `offset` | `skip_first = "60 min", skip_last = "30 min"` | "Always drop the first hour after the first fix" |
| `home_arrival` | `radius_m = 100` | Start at the first fix within X m of the household. Needs `home_lat/lon`. |
| `stationary_ends` | `radius = error_m, min_duration = "30 min"` | Detect a device lying still (on a desk, in a bag) at the start or end of a track, using the error estimate from M3 |

- [ ] **T1. Write the trim engine** `trim_tracks(fixes, method, ..., tz = NULL)`. A single entry point that dispatches to the methods, interprets times in the local time zone, adds `flag_trim`/`trim_reason`, and attaches a trim log as an attribute. Methods can be combined (e.g. `window` then `offset`); the most restrictive cut-off wins and the log records which method set it.
- [ ] **T2. Implement the `window` and `per_track` methods**, with tests for time-zone edge cases (a window crossing midnight; a track with no fixes inside the window → warning).
- [ ] **T3. Implement the `offset` method** (skip_first / skip_last, relative to each track's first/last *valid* fix).
- [ ] **T4. Implement the `home_arrival` method.**
- [ ] **T5. Write `suggest_trim(fixes, error_table)`** using the `stationary_ends` idea. It only *proposes* cut-offs in a table, which the user reviews or edits before passing it to `trim_tracks(method = "per_track")`. It never applies them automatically.
- [ ] **T6. Write `plot_trim(fixes)`**, a timeline per track showing fixes over time, the proposed or applied cut-offs, and failed fixes. It's the visual check before accepting a trim.
- [ ] **T7. Add a minimum-duration check.** After trimming, warn about tracks shorter than `min_duration` or with fewer than `min_fixes`.

## Milestone 7: Pipeline, outputs, documentation

- [ ] **R1. Write a config file and `run_pipeline(config)`.** The YAML names the logger specs, data folders, deployment table, static-test sheet, error overrides, trim settings and filter thresholds. `run_pipeline()` runs import → calibrate → attach error → filters → trim. Keep the current argument interface as a wrapper.
- [ ] **R2. Record provenance.** The result carries the package version, config, error table, trim log, import log and session info (`attr(x, "provenance")`). `write_provenance()` saves it as YAML next to the outputs.
- [ ] **R3. Write the exports.**
  - `export_fixes()`: CSV/Parquet, with flags kept and UTC + local time columns
  - `export_error_table()`
  - `as_move2()`, for using the results in move2, amt, ctmm or wildlifeDI
- [ ] **R4. Write the vignettes.**
  - "Adding your own GPS logger" (L1–L7)
  - "Static and movement tests" (M3–M4)
  - "Trimming deployments" (M6)
  - "Full pipeline" (R1)
- [ ] **R5. Update the README and pkgdown site.** Include a function index grouped by pipeline stage (import / calibrate / flag / trim / export).

---

## Suggested order

F1 → F2 → F3 → F5 → **L1–L8** → P1–P4 → **S1–S9** → E1–E4 → **T1–T3, T6** → R1–R2.
The rest (L9–L10, S10–S12, M4, T4–T5, T7, R3–R5) can be fitted in whenever there's a slot.

## Open questions

1. **D8**: should the flag gate use the median (your headline error) or a high percentile (p95, as now)? Reporting both is easy. The flag needs one.
2. Minimum static-test duration and fix count before a device's own estimate is trusted over the pooled one (proposal: ≥ 12 h and ≥ 500 valid fixes).
3. Should data from devices without their own static test use the pooled logger + site estimate automatically (with a warning), or should that be an error unless the user confirms it?
4. Keep `height` filtering as part of the static test, or make it a separate optional module, given that ArcTrack has no height?

---

## Package name

The package now covers any GPS logger and any tracked subject: dogs, people (the Chad joint-observation tracks) or wildlife. Candidates, all checked as **not on CRAN** (2026-11-25). GitHub was not checked yet.

| Name | Reading | Comment |
|---|---|---|
| **`trackprep`** | "track preparation" | **Recommended.** Says exactly what it does, matches "prepare, not clean", easy to remember. |
| `trackcal` | "track calibration" | Highlights what's unusual about the package (static/movement-test calibration), but undersells the import part. |
| `fixwise` | "wise about each GPS fix" | Catchy; less obvious to new users. |
| `gpsprep` | "GPS preparation" | Very plain; "GPS" excludes other GNSS systems in name only. |
| `loggerprep` | "logger data preparation" | Puts the multi-logger focus first. |

Avoid `fixr`, which is already on CRAN.
