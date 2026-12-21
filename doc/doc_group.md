# Group Analysis

A study simulates many subjects or conditions, and comparing them needs the same settings applied to every run and the results collected in one place. PRESTUS runs every row of a study table with its own settings, measures per run how well the focus hits the target, and summarises the runs in group MNI maps and a group report. The report and the maps never run simulations; they read the per-run outputs that already exist on disk.

On this page:

- [Targeting Accuracy](#targeting-accuracy): how far each simulated focus lies from the planned focus, an MNI target, and an MNI ROI.
    - [Region Metrics](#region-metrics): exposure in the target ROI, the off-target brain, and a control ROI, and their contrasts.
- [Group MNI Maps](#group-mni-maps): focal-volume overlap, mean and SD intensity, and mean heating per condition.
- [Group HTML Report](#group-html-report): one interactive report across runs, with a one-row-per-run CSV.

!!! note "At a glance"
    - **When you need it:** For studies with more than a handful of runs.
    - **Before you start:** A study config that works for one subject.

Running many subjects or conditions from a study manifest is described in [Study Setup](doc_group_study-setup.md).

## Targeting Accuracy

With `modules.run_targeting_analysis: 1` (default, layered or phantom media, `run_nifti_creation` on), each run writes `sub-XXX_<medium><affix>_targeting.csv` next to its per-subject CSV. The analysis reads the focal-mask [NIfTIs](https://nifti.nimh.nih.gov/) and never fails the pipeline; unavailable measures are `NaN`. Targets and ROIs can differ per run: set `analysis.target_mni_mm` or `analysis.target_roi_mni` as manifest columns. With several transducers, the focal volume is their combined field: when they aim at one target (planned foci within 2 mm), it is compared with their mean planned focus; when they aim at several targets, one centroid has no planned counterpart and the focus errors are `NaN`. Per-transducer accuracy comes from the per-transducer runs of an [asynchronous](doc_multitransducer.md) setup. The centroid is that of the −3 dB volume. A device whose focal depth setting marks the −6 dB FLHM centre (see [focal depth convention](doc_calibration.md#focal-depth-convention-flhm)) shows a negative axial error with a long focal zone even in free water: about −7 mm for Imasonic + IGT 32 ch at 80 mm. For such devices, the `*_6dB` columns compare the −6 dB centroid with the planned focus.

??? note "Targeting CSV columns"
    | Columns | Meaning |
    |---|---|
    | `condition`, `placement_mode`, `target_label`, `transducer_name`, `n_transducers`, `focal_distance_ep_planned_mm`, `target_isppa_wcm2` | The run's settings, shown in the report's study design table. |
    | `focal_centroid_ras_*`, `peak_ras_*` | Centroid of the −3 dB focal volume (brain-masked) and the intensity peak inside it, in T1 RAS mm. |
    | `focus_reference`, `n_planned_targets` | What the centroid is compared with: `planned focus` (one transducer), `common planned focus` (several transducers, one target), `several targets` (focus errors `NaN`), or `none`; and the number of distinct planned foci. |
    | `planned_focus_ras_*`, `planned_trans_ras_*` | Focus and transducer positions resolved by placement, recorded before the grid stage, in RAS mm. For a common target the focus is the mean of the transducers' foci; the transducer position is that of `transducer(1)`. |
    | `focus_error_mm` | Distance between the focal centroid and the planned focus. |
    | `focus_error_axial_mm`, `focus_error_lateral_mm` | That error along and across the planned beam axis (transducer → planned focus); axial `> 0` means the simulated focus is deeper than planned. `NaN` with several transducers (no single beam axis). |
    | `peak_error_mm` | Distance between the peak and the planned focus. |
    | `focal_vol_6dB_T1w_mm3`, `focal_centroid_6dB_ras_*`, `focus_error_6dB_mm`, `focus_error_6dB_axial_mm`, `focus_error_6dB_lateral_mm` | The same for the [ITRUSST](https://itrusst.org/) −6 dB focal volume (intensity ≥ peak / 4, i.e. pressure ≥ peak / 2): volume, centroid, and its error against the planned focus. With a long focal zone this centroid lies deeper than the −3 dB one; use it for devices whose focal depth setting marks the −6 dB FLHM centre. |
    | `focal_centroid_mni_*`, `peak_mni_*` | The same positions in MNI mm (needs `io.save_MNI`). |
    | `target_mni_*`, `target_mni_source` | The intended MNI target: `analysis.target_mni_mm`, else the MNI target of the placement mode (`placement.heuristic` / `placement.plantus` `.mni_target_mm`, `placement.mni.focus_pos_mm`). |
    | `target_error_mni_mm`, `peak_target_error_mni_mm` | Distance from the MNI focal centroid (or peak) to the MNI target. |
    | `roi_volume_mm3`, `roi_overlap_mm3`, `roi_focal_fraction`, `roi_coverage`, `roi_mean_intensity`, `roi_max_intensity`, `roi_centroid_dist_mm` | With `analysis.target_roi_mni` (an MNI NIfTI mask, any grid): ROI volume, overlap with the focal volume, fraction of the focal volume inside the ROI, fraction of the ROI covered, intensity in the ROI (`intensity_quantity` = Ipa, else Itp), and the distance between the centroids. |

The same analysis runs post hoc with `targeting_analysis(parameters, 'PlannedFocus', f, 'PlannedTrans', t)` (T1 voxel positions).

### Region Metrics

A peak in the brain says little about whether the target, rather than its surroundings, received the energy. The targeting CSV therefore also summarises the exposure in three MNI regions and contrasts them:

- **Target ROI** (`roi_`): `analysis.target_roi_mni`.
- **Off-target brain** (`offtgt_`): brain voxels of the MNI tissue map (`medium_masks`) farther than `analysis.offtarget_margin_mm` (default 5 mm) from the target ROI. It needs the target ROI.
- **Control ROI** (`ctrl_`): `analysis.control_roi_mni`, for example a homologous region in the other hemisphere.

For each region and map the CSV holds the mean, the maximum, and the near-maximum: the lowest value within the hottest `analysis.near_max_mm3` (default 1 mm³) of the region. The near-maximum is not set by a single voxel, and, unlike a percentile, it does not depend on how much of a tissue the grid holds. Radiotherapy reports dose the same way (D2cc). All columns are always written and are `NaN` when their input is missing.

??? note "Region metric columns"
    | Columns | Meaning |
    |---|---|
    | `<region>_<q>_mean`, `<region>_<q>_max`, `<region>_<q>_nearmax` | Region `roi`, `offtgt`, or `ctrl`; map `q`: `I` intensity (Ipa, else Itp; see `intensity_quantity`) [W/cm²], `P` peak pressure [Pa], `MI` mechanical index, `riseT` temperature rise above baseline [°C], `CEM43` thermal dose, k-Wave form [min]. Thermal maps need a heating run. `roi_I_mean` and `roi_I_max` equal `roi_mean_intensity` and `roi_max_intensity`. |
    | `roi_dice` | Dice coefficient of the target ROI and the −3 dB focal volume: 2 · overlap / (ROI volume + focal volume). Low whenever the two differ much in size; `roi_coverage` and `roi_focal_fraction` are easier to read. |
    | `offtgt_volume_mm3` | Volume of the off-target brain. |
    | `ctrl_volume_mm3`, `ctrl_overlap_mm3`, `ctrl_focal_fraction`, `ctrl_coverage` | As the `roi_` columns, for the control ROI. |
    | `roi_vs_skin_P` | `roi_P_mean` / `P_nearmax_skin` of the metrics CSV. The skin term comes from the simulation grid, the ROI term from the MNI map, whose resampling lowers peaks slightly. |
    | `roi_vs_offtgt_P`, `roi_vs_offtgt_I` | ROI mean / off-target near-maximum. Above 1: the target receives more on average than the hottest 1 mm³ of the rest of the brain. |
    | `roi_vs_ctrl_I`, `roi_vs_ctrl_P`, `roi_vs_ctrl_riseT` | ROI mean / control mean. |
    | `coverage_diff_ctrl` | `roi_coverage` − `ctrl_coverage`: how much more of the target than of the control the focal volume covers. |

    Ratios are `NaN` when the denominator is missing or not positive.

## Group MNI Maps

!!! warning "Experimental"
    The group maps and the [group report](#group-html-report) are experimental: their layout, file names, and summary statistics may change between releases. Check group values against the per-run outputs before you report them.

`prestus_group_report_start` builds these by default (`'Maps', false` to skip), for layered media only (`simulation.medium` containing `layered` in the study or subject config); other media get the report without maps. They use each run's MNI NIfTIs and are computed per condition, or across all runs when there are no conditions. `<out>` is `<path.sim>/group/<study.name>/` for a study and `<path.sim>/group/<medium><affix>/` otherwise.

| File in `<out>/maps/` | Content |
|---|---|
| `group_<cond>_focal_overlap_3dB.nii.gz` | Fraction of runs whose −3 dB focal volume covers each voxel (0–1). |
| `group_<cond>_<Ipa\|Itp>_mean.nii.gz`, `…_sd.nii.gz` | Voxelwise mean and SD intensity (Ipa when every run has it, else Itp when every run has that; no intensity maps otherwise). |
| `group_<cond>_heatrise_mean.nii.gz` | Mean temperature rise (when every run has heating maps). |

`<out>/plots/group_<cond>_focal_overlap.png` shows three orthogonal MNI slices through the overlap peak, with the ROI outline, the per-run focal centroids, and the targets. The background is the mean MNI-space T1 of the subjects (`<parent of path.seg>/mni/sub-XXX/T1_to_MNI_post-hoc.nii.gz`, or the copy inside `m2m_sub-XXX/toMNI/` of earlier outputs, when present). Runs whose MNI grid differs from the first run's are skipped with a warning.

## Group HTML Report

```matlab
prestus_group_report_start('config/config_pilot.yaml');           % study: runs from the manifest
prestus_group_report_start('config/config_single.yaml');            % no manifest: auto-discover subjects
prestus_group_report_start('config/config_single.yaml', [1 2 3 5]); % explicit subject list
prestus_group_report_start(cfg, [], 'Maps', false);                 % report only
```

| Mode | Runs | Written to |
|---|---|---|
| Study (`study.manifest` set) | Included manifest rows | `<path.sim>/group/<name>/group_<name>_report.html`, `group_<name>_runs.csv`, `plots/`, `maps/` |
| Subjects | All subjects in `path.sim` with `sub-XXX_<medium><affix>.csv` (or the given list) | `<path.sim>/group_<medium>_report<affix>.html`, `group_<medium>_runs<affix>.csv`, `group_plots/` |

With `modules.generate_group_report: 1`, `prestus_pipeline` rebuilds the subject-mode report after each subject (best-effort, without group maps). Runs started by `prestus_study_start` skip this and build one study report at the end.

The report reads each run's `sub-XXX_<medium><affix>.csv` (last row) and, when present, the targeting sidecar and the per-subject PNGs. Runs without a CSV are listed as missing. It opens with a banner for runs above the configured [ITRUSST](https://itrusst.org/) non-significant-risk criteria, the group NSR assessment, and a per-run filter; condition comparison and targeting sections appear when the study has conditions or targeting sidecars.

??? note "Report sections"
    - **Header**: study, manifest, runs, subjects, conditions, missing runs, medium, and a link to the one-row-per-run CSV.
    - **NSR banner**: runs above the level of a configured ITRUSST criterion (`report.nsr_mechanical`, `report.nsr_thermal`), with links to their rows. The roster flags the same runs.
    - **Filter**: checkboxes per run and per-condition buttons. The dashboard, roster, and cards update live; box plots and figures show the full set.
    - **Group NSR assessment and other metrics**: mean ± SD, range, and N for the metrics of the configured criteria, with the border set by the worst run; tick boxes show the other thermal criteria. Other exposure metrics (MI definitions not applied, MI in brain, I<sub>SPPA</sub>) follow in groups with tick boxes (`report.other_metrics`); they stay cards because the run filter recomputes them.
    - **Study design** (study, or more than one condition): runs per condition, the manifest keys and how many values each takes, and each run's placement mode, target, transducer, planned depth, target intensity, and manifest settings.
    - **Condition comparison** (more than one condition): mean ± SD (n) of the key metrics per condition, plus box plots. It is descriptive only: runs of one subject under several conditions are not independent.
    - **Targeting accuracy** (targeting sidecars present): focus and MNI-target errors, ROI measures per condition and per run, and a figure of the MNI centroids and the axial/lateral error.
    - **Group MNI maps** (when built): overlap figures and links to the NIfTIs.
    - **Outliers**: runs whose value lies far from their condition's median (modified z-score 0.6745·(x − median)/MAD, |z| > 3.5; Iglewicz & Hoaglin, 1993), for conditions with at least 5 runs. They are also flagged in the roster.
    - **Data analysis**: client-side distribution, correlation, and by-group views (group by subject, condition, placement mode, target, or transducer when they vary).
    - **Roster**: one sortable row per run with key metrics, NSR and outlier flags, and a link to the run's own report.
    - **Group acoustic and thermal summaries**: box plots (I<sub>SPPA</sub> per tissue, MI per tissue; maximum temperature, temperature rise, and CEM43 when thermal results exist).
    - **Per-run cards**: the run's settings and figures.
    - **Configuration summary**: of the loaded (study) config. Per-run settings are in the study design table.

??? note "Older entry point (`prestus_group_start`)"
    `prestus_group_start(subject_list, config)` runs `prestus_group_report_start` (group MNI maps + report). Plot options of earlier versions are ignored; for an ROI, set `analysis.target_roi_mni`. ROI statistics (intensity in the ROI, overlap, centroid distance) are part of the [targeting analysis](#targeting-accuracy).
