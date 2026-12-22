# Changelog

Notable changes to this project are documented here. Each release has its own [documentation](https://donders-institute.github.io/PRESTUS/): pick the version in the selector at the top of the page, or open [main](https://donders-institute.github.io/PRESTUS/main/) (the latest release) or [development](https://donders-institute.github.io/PRESTUS/development/) (release candidates and unreleased changes).

---

## v0.7.0 (development)

### Since v0.7.0-rc1

#### Placement
- A transducer found deeper in the head than `placement.max_head_overlap_mm` is moved back along its beam axis until its exit plane sits on the scalp, with a warning, instead of stopping the run (`placement.head_overlap_action: 'shift'`, the new default; `'error'` restores the stop). The focus moves with it, and `state.head_clearance_shift_mm` records the shift. Overlaps deeper than `placement.max_head_shift_mm` (15 mm) and matrix arrays still stop the run.

#### Fixed
- Combining async runs works for acoustic results saved by `matlab_gpu` runs: the combine job, which has no GPU, no longer fails on their GPU arrays
- Runs that convert the same volume to MNI space at the same time (e.g. two sessions of one subject) no longer overwrite or half-read each other's file

### v0.7.0-rc1
*(release candidate)*

Adds the PRESTUS Nexus, an app to configure, check, and run simulations; a library of calibrated transducers with ISPPA targeting by default; and new placement modes. BabelBrain and jwave join k-Wave as backends. Reports gain a Methods section and an ITRUSST reporting overview, and uncertainty runs bracket results with variants based on the ITRUSST tissue-property bounds. Each area lists its fixes under **Fixed**; the migration note at the end lists changed defaults and settings.

#### PRESTUS Nexus
- Set up, check, and run studies locally or on a cluster, also over SSH (see [doc_nexus.md](doc_nexus.md))
- QuickStart from a T1 and an MNI target
- Free-water demo to check the installation
- Run-time and CO₂e prediction
- Live progress during runs
- Updates from within the app
- Interactive access to every module: transducer modeling and calibration, Localite read-in, and transducer placement
- Views of the transducer and its beam, of the placement on the T1 and segmentation, and of the simulated sonication

#### Transducers / Calibration
- Transducer library: 12 calibrated device models, selected by `transducer.serial` (see [doc_transducer_library.md](doc_transducer_library.md))
- **Fixed:**
    - Calibration: the Rayleigh model integrates over the ring area, and the O'Neil model is evaluated at the focus
    - Axisymmetric grids place the rings of multi-ring transducers correctly
    - Matrix transducers defined with `define_here` use mm, the correct width and height, and the correct cap curvature
    - 2D annular sources use the full aperture

#### Placement
- MNI placement mode
- TUS_entry placement mode (*experimental*)
- PlanTUS 2.0 (*experimental*)
- Time reversal to rank candidate poses (*experimental*)
- Updated Localite read-in with batch ingestion
- Placement report for every mode
- All placement modes assume the same gap between scalp and exit plane (`placement.skin_gap_mm`, 5 mm)
- **Fixed:**
    - RAS-to-voxel and native-to-MNI conversions map positions to the correct voxel
    - Localite placement reads the instrument matrix in the correct orientation, and places the focus at the correct depth with `tracker_to_bowl_mm`, `reference_distance_mm`, or PlanTUS

#### Head pipeline
- Defacing
- Measured CTs as input (*experimental*)
- More pseudo-CT skull mappings (*experimental*)
- Air-cavity check (*experimental*)
- **Fixed:**
    - Oblique T1s not stored in RAS+ orientation keep their rotation, and Localite exports keep left and right
    - T1s and segmentations with anisotropic voxels are scaled by each voxel dimension
    - Layered head models: the skull fill accounts for brain and skin and sets its radius in mm, filled skull holes keep the correct label, and the crop around the CSF dilates by the full `csf_expansion`
    - Pseudo-CTs: corrected skull HU offset for `treeby`, correct width crossings for the `kosciessa` fit, and the UTE soft-tissue peak at the bin centre
    - The skull mappings `aubry` and `mueller` take their densest-bone reference from the skull over the whole head (99.9th percentile, `pct.hu_reference_percentile`)

#### Acoustic/Thermal
- BabelBrain backend (*experimental*; see [doc_backend.md](doc_backend.md))
- jwave backend (*experimental*)
- k-Wave elastic backend (*experimental*)
- Multi-transducer sonication with several frequencies and firing schedules (async firing *experimental*)
- Partial acoustic field of view
- Separate thermal grid dimensions
- Temperature time courses
- **Fixed:**
    - The default run time allows one full pass of the wave across the grid diagonal at the slowest sound speed before recording starts (`grid.steady_state_transits`), so that head simulations approach steady state, the point at which the pressure field no longer changes from cycle to cycle
    - MI uses the peak negative (rarefaction) pressure
    - With kWaveArray sources (the default), the grid extends 8 voxels behind the transducer apex and 4 beyond the bowl, so it holds the whole source
    - Coherent multi-transducer runs use each transducer's own drive, phases, geometry, and frequency, and async runs apply each transducer's intensity only while it fires
    - With `pct.mapping_density: k-plan`, the fixed thermal skull density enters only the heat capacity and diffusion; the heat source uses the mapped density, as in k-Plan
    - With `headmodel.smooth_properties: true`, the heat source uses the absorption map smoothed as one

#### Reporting
- Methods section to copy into a manuscript
- ITRUSST reporting overview
- Cranial thermal index (TIC)
- Uncertainty variants from the ITRUSST tissue-property bounds (ITRUSST Tissue Properties Database v0.2.3) (*experimental*)
- Uncertainty bound variants in the partial acoustic field of view, for faster uncertainty runs (`simulation.uncertainty_fov: partial`; the report shows only bounds the partial FOV estimates reliably) (*experimental*)
- Study manifests
- Targeting accuracy
- Group MNI maps (*experimental*)
- **Fixed:**
    - Uncertainty variants keep separate medium caches with `io.save_medium_cache: 1`
    - A dotted `io.output_affix` keeps full NIfTI names, and `io.overwrite_files: never` or `ask` keeps the outputs of separate runs apart

#### Telemetry
- New fields: the simulated grid, time steps, and stage durations, and medians of the modelled skull properties, which are sent only with consent to the updated notice (see [doc_telemetry.md](doc_telemetry.md))
- Records name the build of the running code: release, release candidate, or development version, with its commit (`telemetry_schema` 5)
- Category fields copied from the configuration are sent only as values PRESTUS accepts; any other value as `other`
- `PRESTUS_TELEMETRY` (`off` or `on`) sets the telemetry decision for the current process
- The [usage statistics](doc_usage_statistics.md) page shows the last three months by default and groups runs by build
- **Fixed:**
    - `matlab -batch` and SLURM or PBS sessions no longer prompt for consent; they print the notice and send nothing

#### Installation
- `prestus_setup` puts PRESTUS on the MATLAB path and fetches missing required submodules; `prestus_check_install` reports what is installed and what is missing
- Every output records the PRESTUS version and commit

#### ⚠️ Migration note
If you used v0.6.x, check these points before your first v0.7 run. [Upgrade PRESTUS](doc_installation.md#upgrade-prestus) gives the steps.

- **Intensity**: PRESTUS now scales all results to a free-water ISPPA of 30 W/cm², or to the target you set in `transducer.target_isppa_wcm2`. To get results at the transducer's drive level, as before, set it to `[]`.
- **Grids**: the simulation grid now follows the beam, is sized automatically, and keeps all tissue up to the skin (`headmodel.crop_region: skin`), so grids differ from v0.6.x. To crop around the CSF as before, set `crop_region: csf_expansion` and halve any `headmodel.csf_expansion` value you set.
- **Pseudo-CTs**: PRESTUS uses a new skull definition and settings for your UTE sequence (`pct.ute_sequence`). Regenerate existing pseudo-CTs. The skull mappings `kosciessa` and `carpino` are deprecated.
- **Heating of pulsed protocols**: the new `train_averaged` model heats a pulse train as one step, which is faster than simulating every pulse. `thermal.pulse_model: auto` (the default) chooses between `train_averaged` and `pulse_resolved` to balance efficiency and accuracy; set `pulse_resolved` to simulate every pulse, as v0.6.1 did.
- **Configs**: PRESTUS always reads its own `config_default.yaml` first, and your configs change only the settings they name. If your project keeps its own copy of `config_default.yaml`, update it with `prestus_config_upgrade`. Old setting names are converted with a warning; configs older than v0.5.0 no longer run.
- **Output folders**: placement results now go to `path.placement` and pseudo-CTs to `path.pct`. Update scripts that read them from the old folders.
- **Software**: segmentation needs SimNIBS 4 (charm); the BabelBrain backend needs BabelBrain 0.8.8.
- **Removed**: `prestus_gui` and the browser alignment viewer (use the Nexus instead), and older calibration and plotting functions.

Every change: [v0.6.2…v0.7.0-rc1 on GitHub](https://github.com/Donders-Institute/PRESTUS/compare/v0.6.2...v0.7.0-rc1).

---

## v0.6.2
*(2026-12-22)*

Bug-fix release for v0.6.1. Simulation results are unchanged.

#### Fixed
- Outputs: an `io.output_affix` set in a YAML config file was dropped, so runs wrote their outputs and caches without it and could reuse the caches of another run; outputs now carry the affix. Rerun simulations that set the affix in a config file
- Telemetry: a first run under `matlab -batch` in a session that can show figures could stop at the consent prompt with `MATLAB:services:MissingRequiredCapability`; such sessions now print the notice and send nothing, as other batch jobs do. The notice links to the existing telemetry page
- Pseudo-CT generation stopped with `MATLAB:strjoin:InvalidCellType` when `startup.fsl_bin_path`, `startup.ants_bin_path`, or `startup.simnibs_bin_path` was set and `startup.modules_to_load` was empty; local runs with `startup.modules_to_load` set could build an invalid command
- Head models: the CSF-based crop (`headmodel.csf_expansion`) dilates with one moving maximum per axis instead of a 3D convolution with a solid cube, with the same result: on a head-sized 0.5 mm grid (280 × 340 × 300 voxels) at the default 40 mm it takes under 1 s instead of about 100 s
- Head models: the rubber-wrap skull fill builds its balloon mask only where it can change the result, with the same output: for a layered head on the same grid it takes about 20 s instead of about 6 min. Known issue: in v0.6.1 and v0.6.2 the fill finds no brain or skin layer, so it only closes one-voxel gaps along z in the skull. The next release fixes this, which changes head models

---

## v0.6.1
*(2026-05-22)*

Extends the calibration pipeline with a unified entry point, parametric model store, and HPC dispatch. Introduces async multi-transducer simulations, a sequential simulation dispatcher, PlanTUS-based automated placement, and RAS as the canonical coordinate space. Drops the Image Processing Toolbox requirement.

#### Core / Config
- MATLAB Image Processing Toolbox no longer required — morphological ops and resampling use base-MATLAB equivalents
- `transducer.target_isppa_wcm2` migrated from calibration struct to transducer struct
- Optional `transducer.name` field added to transducer config

#### Calibration
- Unified `fit_source_parameters` entry point with HPC dispatch, multi-intensity mode, and parametric model store
- Geometric steering mode with per-element hardware correction
- Multiple analytical forward models — O'Neil and Rayleigh
- Transducer library (draft)
- Free-water correction moved post-analytical to make optional
- Free-water validation can be deactivated or limited to first/last target ISPPA
- Pluggable analytical forward model interface
- Option to use manufacturer phases to initiate global search (`opt_use_initial_phases`)
- ⚠️ **Fixed:** amplitude scaling bug present since early PRESTUS versions — correction factor is the square root of intensity ratios, not the ratio itself

#### Placement
- PlanTUS placement mode wraps the external PlanTUS optimiser for automated transducer targeting — **experimental** (see [doc_placement_plantus.md](doc_placement_plantus.md))
- T1 overlay plot auto-generated after heuristic and PlanTUS placement
- Browser-based transducer alignment viewer (*experimental*)

#### Acoustic/Thermal
- Async multi-transducer pipeline — **experimental** (see [doc_multitransducer.md](doc_multitransducer.md))
- Sequential simulation dispatcher: runs multiple parameter configurations in series, chains thermal simulations, and produces a consolidated multi-run report (see [doc_advanced.md](doc_advanced.md))
- ⚠️ **Fixed:** sequential simulation produced incorrect outputs prior to this release due to mismatching grid->T1w transforms and back of the adopted heatmaps; the heatmaps were not interpolated with the baseline free-water value leading to interpolation artefacts
- Uncertainty pipeline produces uncertainty bands across sequential multi-run parameter sweeps
- Complex pressure field optionally saved (`save_p_complex`) (*experimental*)

#### Head pipeline
- RAS established as canonical entry-point coordinate space; RAS+ orientation enforced at NIfTI load time; `ras_plus` grid mode rescales without rotation
- `tissuemask_binary` exposes a `water` mask field
- `smooth_img` gains an `off` method (no smoothing); exposed in GUI

#### Phantom
- `trans_pos_mm` / `focus_pos_mm` config fields allow resolution-independent transducer and focus position specification
- ⚠️ **Fixed:** phantom NIfTI outputs used incorrect voxel dimensions and inconsistent world-space orientation across pipeline stages

#### NIfTI / Transform
- Batched `tformarray` with optional parallel workers for MNI transforms
- Explicit FOV mask used in MNI outputs instead of zero sentinel (unreliable for pCT Hounsfield values)
- ⚠️ **Fixed:** pCT path layout corrected; NaN padding used instead of zero fill

#### Telemetry
- System resources reported at run start: OS, CPU model/cores, RAM, GPU, CUDA version

#### Reporting
- Public usage statistics (see [doc_usage_statistics.md](doc_usage_statistics.md))
- Group HTML report — `prestus_group_report_start` / `generate_group_report` aggregate per-subject CSVs and PNGs (across all subjects sharing a `medium` + `output_affix`) into a self-contained HTML with a mean ± SD exposure dashboard, subject roster, split acoustic (Intensity, MI) and thermal (maxT, riseT, CEM43) box plots, per-subject cards, and a client-side subject filter. Subjects are auto-discovered via `discover_group_subjects`; generated iteratively after each subject finishes when `modules.generate_group_report = 1`, or on demand. See [doc_group.md](doc_group.md#group-html-report).

---

## v0.6.0 
*(2026-04-30)*

Introduces matrix transducer support, an uncertainty quantification pipeline, and a rudimentary GUI. The pipeline is further integrated with automated pCT generation, placement dispatch, multi-ISPPA targeting, and a BIDS-inspired output structure. Parameter names and output paths have changed throughout.

> ⚠️ **Migration note:** Several parameter names and all output paths have changed in this release. Existing configs and post-processing scripts will need updating.
>
> **Parameters:**
>
> - `parameters.submit_medium` renamed to `parameters.platform`
> - Segmentation smoothing now specified in FWHM mm (parameter name changed)
> - Transducer field suffixes renamed consistently — check transducer config fields
> - Further parameter renames throughout — consult `config_default.yaml` for current names
>
> **Output paths:**
>
> - `parameters.io` fields renamed: `*_dir` → `dir_*`, `*_filename` → `filename_*`
> - Preprocessing cache files follow a consistent `res_N_descriptor` naming scheme
> - `space-` prefix removed from all NIfTI output filenames
> - `output_affix` now appended at the end of all output filenames
> - HPC log directory renamed: `hpc_log/` → `log_hpc/`
> - Outputs reorganised into BIDS-inspired typed subdirectories (`acoustic/`, `thermal/`, `cache/`, `debug/`, etc.)
>
> **Directory and config naming:**
>
> - `toolboxes/` directory renamed to `external/`
> - Config files consistently prefixed with `config_`

#### Added

- [**feature**] Uncertainty quantification pipeline (see [doc_uncertainty.md](doc_uncertainty.md))
    - Three-variant simulation workflow (default / liberal / conservative medium properties) producing a unified HTML report with per-metric safety cards colour-coded against ITRUSST non-significant risk limits, acoustic and thermal range tables, side-by-side intensity and temperature maps, and an SVG temperature timeseries with uncertainty band
    - Supports MATLAB (sequential) and HPC (parallel, scheduler-dependent) execution with automatic resumption from partial runs
- [**feature**] Matrix transducer support (see [doc_transducer.md](doc_transducer.md), [PR #117](https://github.com/Donders-Institute/PRESTUS/pull/117))
    - Flexible element layout options: rectangular grid, Fibonacci, Fermat spiral, and Clover multi-array configuration
    - Element positions can be defined inline or loaded from file
- [**pCT**] pCT generation fully automated inside the pipeline; a T1w image, UTE image, and mapping algorithm are sufficient — pre-generation remains possible for debugging; pCT section included in HTML report when used
- [**calibration**] In-pipeline amplitude calibration to target ISPPA
- [**feature**] Multi-ISPPA targeting — run acoustics once, scale to N independent thermal targets via post-hoc pressure scaling (see [doc_multiintensity.md](doc_multiintensity.md))
- [**thermal**] Dual CEM43 output: both kWave and ISO formulations propagated through pipeline, CSV, NIfTIs, and report
- [**report**] ISO CEM43 shown in Exposure Dashboard and methods section when enabled
- [**feature**] Placement dispatch — unified entry point for manual, Localite, and heuristic transducer positioning (see [doc_placement.md](doc_placement.md))
- [**feature**] `prestus_config_init` — bootstraps a project-specific config directory and `config_default.yaml`; `load_parameters` now resolves the project config automatically so PRESTUS can be called from any working directory
- [**neuronav**] Unified Localite pipeline via `localite_matrix_to_positions`; `InstrumentMarker` support added; `tracker_to_bowl_mm` parameter
- [**feature**] PRESTUS GUI — tabbed parameter editor and simulation launcher (see `doc_gui.md`)
- [**feature**] `prestus_group_start` — new entry point for group-level MNI-space analysis
- [**feature**] `segmentation_only` pipeline mode
- [**report**] MItc (mechanical index transcranial) reported across all intracranial tissues
- [**thermal**] `simulation.log_thermal_updates` — suppress verbose per-step k-Wave progress output (default: off)
- [**refactor**] `simulation_nifti` split into per-pipeline-stage calls; bone mask separated from pseudoCT NIfTIs
- [**telemetry**] Opt-in anonymous usage telemetry (disabled by default; see [doc_telemetry.md](doc_telemetry.md))

#### Changed

- [**I/O**] Subject-specific output subfolders enforced
- [**output**] Intensity output naming cleaned up: redundant `max` labels removed; naming aligned with standardised pressure and intensity metric conventions
- [**grid**] `pml_size` defaults to `'auto'`; effective PML size resolved and tracked in log
- [**config**] `simulation.debug` defaults to `0`; property-map and MNI NIfTI export flags added to `config_default.yaml`
- [**validation**] Function inputs consistently validated via MATLAB `arguments` blocks; `help <function>` exposes header information inline
- [**report**] Safety Dashboard renamed to **Exposure Dashboard**; water-medium limits now populated; pressure units corrected; dynamic pressure display added; CEM and temperature removed from water-medium report

#### Fixed

- [**paths**] `load_parameters` resolves `config_default.yaml` via an absolute path, preventing stray output folders
- [**paths**] Cross-platform SimNIBS path compatibility
- [**transducer**] Annular array element format and default thickness corrected
- [**nifti**] Property map export: corrected datatype mismatch, scalar `alpha_power` handling, and `FillValue` assignment
- [**hpc**] Transducer index suffix omitted from positioning filenames for single-transducer runs
- [**plots**] T1 intensity overlay orientation corrected using NIfTI sform; deprecated `LineSmoothing` property removed
- [**logging**] Post-hoc water simulation writes to its own independent log file; PPW warning no longer emits a backtrace
- [**debug**] Debug directory creation and plots skipped when `simulation.debug = 0`

---

## v0.5.0
*(2026-02-27)*

Major restructuring of the pipeline into discrete processing stages. Adds parallel multi-transducer support, an HTML simulation report, C++ backend, skull rubber-wrap, and heuristic transducer placement. Parameter names have changed and existing configs will need updating.

> ⚠️ **Migration note** — configs from v0.4.x will need updating:
>
> - `layer_labels` renamed to `layers`
> - Transducer and focus position fields renamed to `trans_pos` / `focus_pos` consistently
> - `grid_step_m` and `default_grid_size` removed
> - Grid expansion parameter renamed
> - Attenuation parameters renamed — consult `config_default.yaml`
> - Layer indexing field migrated from `layers` to `medium` throughout
> - Pipeline refactored into discrete processing stages — consult the documentation for current function entry points

#### Added

- [**feature**] C++ backend CPU & GPU support by @jkosciessa
- [**feature**] Parallel multi-transducer support for layered simulations by @dreamstimlab (see [PR #100](https://github.com/Donders-Institute/PRESTUS/pull/100))
- [**feature**] HTML simulation report — self-contained per-subject summary of acoustic and thermal outputs by @sirmrmarty
- [**feature**] Heuristic transducer placement — automated skull-surface search with configurable positioning criteria and ear exclusion (see [PR #109](https://github.com/Donders-Institute/PRESTUS/pull/109))
- [**skull**] Rubber-wrap skull mask inflation by @meijer-s (see [PR #103](https://github.com/Donders-Institute/PRESTUS/pull/103))
- [**thermal**] Flexible and standardised protocol timing specification aligned with TUSCalculator; protocol plot output
- [**thermal**] Additional thermal timeseries outputs (max per tissue, heating at focus)
- [**feature**] Per-step pipeline benchmarking: wall time, peak RAM, and disk usage logged at each stage
- [**grid**] Minimum PPW validation at source setup (`grid.min_ppw`, default 6); warns with the maximum `resolution_mm` that would satisfy the requirement
- [**calibration**] `calibration.opt_phase_precession` — optional constraint on element phases during amplitude/phase optimisation
- [**neuronav**] Updated Localite GUMMarkers parsing
- [**doc**] GitHub Pages [documentation](https://donders-institute.github.io/PRESTUS/) — parameters, functions, installation, quick start, and processing steps

#### Changed

- [**refactor**] Pipeline and core processing steps refactored; functions organised by processing stage
- [**axisymmetric**] Axisymmetric acoustic simulations now default to 3D thermal output

#### Fixed

- [**pCT**] kPlan skull density and sound speed regularised to water minimum
- [**acoustic**] GPU array correctly moved to CPU before NIfTI export
- [**calibration**] Unoptimized parameters no longer passed to Oneil recomputation
- [**savemat**] k-Wave source matrix saving can now be correctly deactivated; water simulations force-save matrix outputs

#### Deprecated/Removed

- [**feature**] Explicit `skull`-only simulation mode removed; equivalent behaviour is achieved by removing layers from the simulation setup

---

## v0.4.2 
*(2025-12-04)*

Refactors the calibration and acoustic profiling pipeline and introduces multi-element axisymmetry support.

#### Added

- [**calibration**] Acoustic profiling refactor with documented standalone calibration pipeline (see [doc_calibration.md](doc_calibration.md))
- [**calibration**] Multi-element axisymmetry support (experimental)

#### Changed

- [**default**] kWaveArray used by default

---

## v0.4.1 
*(2025-08-26)*

Post-release additions to v0.4.0: heat trace outputs, Localite neuronavigation integration, and 3D thermal as the default for axisymmetric runs.

#### Added

- [**thermal**] Heat trace saving
- [**logging**] MATLAB log written to output directory
- [**neuronav**] Localite coordinate processing

#### Changed

- [**axisymmetric**] 3D thermal simulation is now the default for axisymmetric acoustic runs

---

## v0.4.0 
*(2025-06-04)*

This release features major updates. Please consult the documentation for current parameter choices. Some features remain unstable and new bugs may pop up. Let's remain vigilant and try to quickly introduce hotfixes in those cases.

- [**Feature**] Acoustic profiling (beta) @MaCuinea
- [**Feature**] pCT->acoustic skull medium incl. multiple mapping algorithms (beta, doc) @eleonoracarpino @jkosciessa
- [**Feature**] Run consecutive simulations @KTZ228
- [**Feature**] GPU updates (doc) @jkosciessa
- [**Feature**] CEM43 ISO definition, see doc @jkosciessa
- [**Feature**] Modeling of absorption (as fraction of attenuation) and perfusion @jkosciessa. Be advised that this renders the heating estimates more liberal than in the past. See the documentation. Also see some comments in the issue.
- [**Feature**] axisymmetry simulations with 2D input grids (doc) @jkosciessa
- [**Feature**] simulations with computational phantoms (doc) @jkosciessa
- [**Documentation**] Initial draft of documentation (e.g., parameters) (see links above and here) @jkosciessa
- Many smaller bug fixes and QOL improvements (e.g., ability to disable .mat saving, more debugging outputs)
- DOC: minor typo in README.md by @mekman in #58
- Run simnibs segmentation code also supports SLURM by @MaCuinea in #62
- Prepare acoustic_profiling for merge by @MaCuinea in #69
- Semi-automated acoustic profiling by @MaCuinea in #71
- Added note to default config regarding ld_library_path in slurm by @KTZ228 in #70
- Merge pull request #70 from KTZ228/development by @MaCuinea in #77
- Fixed tutorial by @MaCuinea in #73
- Feature: consecutive simulations by @KTZ228 in #79
- Documentation, pCT, HCP updates & more, see above by @jkosciessa in #59
- The last one summarizes more than half a year of updates to code and documentation.

---

## v0.3.0

- PseudoCT feature by @eleonoracarpino and @jkosciessa
- Clean-up repository by @jkosciessa
- Incorrect allocation of attenuation values bug fix by @jkosciessa
- Improve correct labeling of tissue by @jkosciessa
- Improvement of 3D plots by @jkosciessa
- Check simulation stability and adjust time step accordingly by @MaCuinea and @jkosciessa
- Enable tissue-specific temp_0 specification by @jkosciessa
- Fix heating plot bug by @jkosciessa

---

## v0.2.0

- DOC: add GNU license by @mekman in #17
- Documentation changes and bug fixes by @KTZ228 in #14
- Disabled masking of neural tissue in skin in smooth_and_crop_layered by @KTZ228 in #19
- Adjusted create_Group_MNI_plots by @KTZ228 in #22
- Documentation changes by @KTZ228 in #24
- Minor changes to comments for heating setup by @jkosciessa in #29
- Figure saving updates, some bug fixes by @jkosciessa in #8
- Kenneth master by @KTZ228 in #33
- Group plots fixes and improvements by @KTZ228 in #26
- FIX: revert to working version by @mekman in #35
- DOC: reworked installation instructions by @mekman in #36

---

## v0.1.0

Initial in-house development version by @achetverikov

- Dedicated segmentation path option, minor bug fixes, updated simnibs call by @jkosciessa in #2
- fix small errors by @jkosciessa in #3
- adjusted skull values by @eleonoracarpino in #4
- Bug fixes and documentation changes by @KTZ228 in #6
- DOC: simplify readme.md wording regarding requirements by @mekman in #7
