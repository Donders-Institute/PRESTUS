# PlanTUS: How It Works

![Pipeline steps; this page belongs to 3 Placement](assets/figures/fig_stage-strip-placement_diagram.svg){ .stage-strip }

PlanTUS scores every position on the scalp and places the transducer at the best one. This page follows a run step by step: what it reads, how each criterion and the composite score are computed, and how the chosen position becomes the PRESTUS placement.

On this page:

- [Step-by-Step Pipeline](#step-by-step-pipeline): inputs, avoidance mask, criteria, composite score, evaluation, and placement geometry.
- [Coordinate Conventions](#coordinate-conventions): the frames PlanTUS and PRESTUS exchange.

!!! note "At a glance"
    - **When you need it:** To understand or tune a PlanTUS placement, or to check why a position was chosen.
    - **Before you start:** A PlanTUS run set up as in [PlanTUS Placement](doc_placement_plantus.md).

## Step-by-Step Pipeline

### 1  Parse Inputs

PRESTUS writes a flat transducer YAML for PlanTUS.

**The skin–target distance window**

`position_transducer_plantus.m` derives the skin–target distance window from the transducer calibration, unless `placement.plantus.min_distance_mm`, `max_distance_mm`, and `optimal_distance_mm` are set:

| Field | Value written by PRESTUS (when not set) |
|-------|--------------------------|
| `min_distance` | `max(0, min(focal_distance_list) − max(flhm_list))` |
| `max_distance` | `max(focal_distance_list) + max(flhm_list)` |
| `optimal_distance` | `mean(focal_distance_list)`, the desired skin–target distance |

If `max(flhm_list)` is NaN or ≤ 0, a 10 mm margin is used instead. For a steerable array, list the steering depths in `focal_distance_list` and set the window to the steering range. The default margin (the largest [FLHM](doc_glossary.md#flhm), often > 50 mm) otherwise admits skin spots the focus cannot reach.

**Launcher inputs and the FLHM fit**

| Input | Description |
|-------|-------------|
| `t1_filepath` | Subject T1.nii.gz (SimNIBS output) |
| `simnibs_mesh_filepath` | Head mesh `sub-XXX.msh` ([charm](https://simnibs.github.io/simnibs/build/html/documentation/command_line/charm.html) output) |
| `target_mask_filepath` | Binary [NIfTI](https://nifti.nimh.nih.gov/) sphere centred on the target |
| `tx_config_yaml` | Transducer + placement parameters (written by PRESTUS) |

The YAML is flat. Key fields: `max_distance`, `min_distance`, `optimal_distance`, `transducer_diameter`, `plane_offset`, `additional_offset`, `focal_distance_list`, `flhm_list`, five `weight_*` scalars. Without `optimal_distance` in the YAML, the launcher uses `(min_distance + max_distance) / 2`.

PlanTUS fits FLHM against focal distance with a cubic, which needs at least 4 points. With fewer (e.g. the single O'Neil estimate when no axial profile CSV is given), the launchers (`plantus_compat.py`) interpolate linearly and hold FLHM constant outside the calibrated range. Non-finite pairs are dropped.

### 2  Convert SimNIBS Mesh to Surfaces

`PlanTUS.convert_simnibs_mesh_to_surfaces` extracts `.surf.gii` surfaces from the `.msh` mesh. The skin surface is then smoothed with `placement.plantus.skin_smoothing_iterations` Taubin passes (default 2, as in PlanTUS) before any criterion is computed; this reduces mesh noise in the normals and so in the angle maps.

**Surfaces extracted**

| Surface | SimNIBS tags | File |
|---------|-------------|------|
| Skin | 1005 | `skin.surf.gii` |
| Skull | 1007, 1008 | `skull.surf.gii` |

SimNIBS also produces `skull.stl`, used for the skull-entry angle (4d).

### 3  Build the Avoidance Mask

Skin vertices over air cavities and near the eyes and ears are excluded from the composite score.

**Excluded vertices and required tools**

Skin vertices over air cavities and sinuses, within 30 mm of each eye centre and within 15 mm of the tragus are excluded from the composite score (`avoidance == 0`), and the mask is eroded by `transducer_radius` mm as a safety margin. The step needs `final_tissues.nii.gz` and `eeg_positions/Fiducials.csv` from the m2m folder, and PlanTUS builds the mask in Python. If any of these is missing, the step is skipped with a warning and all vertices remain eligible.

**How the mask is built (`create_avoidance_mask`)**

1. **Air cavities / sinuses**: vertices whose outward normal ray hits air in `final_tissues.nii.gz` (holes filled and the air surface extracted in Python).
2. **Eyes**: vertices within 30 mm of each eye centre (tag 1006, centres by k-means on x).
3. **Ears (tragus)**: vertices within 15 mm of LPA/RPA from `eeg_positions/Fiducials.csv`, shifted 1.5 cm posterior.
4. **Erosion**: the mask is eroded by `transducer_radius` mm.

#### Hemisphere Restriction

With `placement.plantus.hemisphere` set, PRESTUS also excludes skin vertices on the wrong side of the midline. It sets them to 0 in `avoidance_skin.func.gii` before the maps are masked. The restriction then applies to every map, the composite score, the vertex summary and `plantus_metrics.mat` (field `hemisphere_ok`). A vertex placed directly (`placement.plantus.vertex`, or the Workbench pick) is refused on the wrong side, although it may lie in the avoidance mask.

The midline plane comes from `eeg_positions/Fiducials.csv`. It contains the nasion–inion axis, and its normal is the LPA→RPA direction made orthogonal to that axis. A vertex qualifies when its signed distance from the plane, on the required side, exceeds `hemisphere_margin_mm`. `'target'` takes the side of the target centre and stops if that centre lies within 3 mm of the plane. The fiducials are warped from MNI by charm, so the plane carries their error of a few millimetres. For targets near the midline, name the side with `'left'` or `'right'`.

The straight path from a qualifying vertex to a target on the same side stays on that side up to the focus. The beam beyond the focus, and a focus wider than the target's distance from the midline, can still reach the other hemisphere; check the simulated pressure field.

#### Electrode-Position Exclusion

With `placement.plantus.avoid_electrodes` set, PRESTUS also excludes the skin around chosen electrode positions, for example the temporal sides of the head. A zone is the skin within `avoid_electrodes_radius_mm` (default 15 mm, straight-line distance) of a listed position. PRESTUS erodes the area outside the zones by the transducer radius, measured along the scalp with the erosion PlanTUS applies to its own mask, so no part of the transducer face covers a zone. With 15 mm zones and a 30 mm transducer radius, the transducer centre therefore stays about 45 mm or more from each position: 15 mm in a straight line to the zone border, then 30 mm along the scalp. The excluded vertices are set to 0 in `avoidance_skin.func.gii` before the maps are masked, as for the hemisphere restriction. This gives the mask PlanTUS would build with the zones added before its own erosion, up to the accuracy of the surface distances PlanTUS computes for the erosion. The exclusion applies to every map, the composite score, the vertex summary and `plantus_metrics.mat` (field `electrode_ok`). A vertex placed directly (`placement.plantus.vertex`, or the Workbench pick) is refused when the transducer would cover a zone.

```yaml
placement:
  plantus:
    avoid_electrodes: [F7, FT7, T7, FT9, T9, F8, FT8, T8, FT10, T10]   # both temporal sides
    avoid_electrodes_radius_mm: 15
```

The positions come from `m2m_sub-XXX/eeg_positions/<avoid_electrodes_cap>.csv`. charm warps every SimNIBS electrode cap from MNI space onto the subject's scalp, so the positions follow each head. The default cap, `EEG10-10_UI_Jurak_2007`, holds the 10-10 positions that SimNIBS built on the MNI template skin with the "unambiguously illustrated" (UI) 10-10 procedure of [Jurcak et al. 2007](https://doi.org/10.1016/j.neuroimage.2006.09.024). Names are matched case-insensitively. An unknown name stops the run and lists the names the cap holds.

In a 10-10 name, the letters give the region underneath: Fp frontopolar, AF anterior frontal, F frontal, FT fronto-temporal, FC fronto-central, T temporal, C central, TP temporo-parietal, CP centro-parietal, P parietal, PO parieto-occipital, O occipital. The number gives the side: odd = left, even = right, z = midline. 1 and 2 lie next to the midline, and 7 and 8 on the side of the head. On the template, T8 lies about 4 cm above the right preauricular point (RPA), and FT8 and F8 lie at the same height, 3 and 6 cm further forward. 9 and 10 lie one ring lower, at the height of the preauricular points; T10 sits just in front of the ear.

![10-10 positions of the SimNIBS cap EEG10-10_UI_Jurak_2007 on the MNI template: top view with the 7/8 and 9/10 rings, and right-side view with 15 mm zones around T8, FT8, F8, T10 and FT10](assets/figures/fig_EEG-10-10-positions_diagram.svg)

The figure shows the `EEG10-10_UI_Jurak_2007` positions on the MNI template, with the temporal example above in red. The top view is an azimuthal projection about the vertical axis: the solid circle is the 7/8 ring, and the dashed circle the 9/10 ring, which lies lower on the head. The side view shows the right side with the 15 mm zone around each example position; the ear outline is schematic. `tests/docs/gen_doc_electrodes.py` draws it from the SimNIBS cap file. To keep the front of the temple free, drop F7 and F8; to exclude further back, add TP7, TP8, TP9 and TP10.

??? note "References"
    Jurcak, V., Tsuzuki, D. & Dan, I. 10/20, 10/10, and 10/5 systems revisited: their validity as relative head-surface-based positioning systems. *NeuroImage* **34**, 1600–1611 (2007). https://doi.org/10.1016/j.neuroimage.2006.09.024

### 4  Score Each Vertex

PlanTUS scores every skin vertex on five metrics: 4a to 4d here, 4e below.

**Metrics 4a to 4d**

| Metric | Definition | Better |
|---|---|---|
| 4a Skin–target distance `d_i` | Euclidean distance from vertex *i* to the target mask's centre of mass (`PlanTUS.roi_center_of_gravity`). The score uses the absolute deviation from `optimal_distance`; vertices outside `[min_distance, max_distance]` are excluded (see 5a). | Lower deviation |
| 4b Skin–target angle `α_i` | Angle (degrees) between the skin normal and the vector to the target centre. | Lower |
| 4c Skin–target intersection `x_i` | Path length of the 200 mm outward-normal ray inside the target mask STL (`PlanTUS.stl_from_nii`); chords are summed for several entry–exit pairs. | Higher |
| 4d Skin–skull angle `β_i` | Angle between the skin normal and the skull normal where the 40 mm ray meets the skull. NaN (worst) where it meets no skull. | Lower |

#### 4e  Skull Thickness

Bone path length (mm) along the 4d ray.

**Sampling and missing values**

`final_tissues.nii.gz` (next to the SimNIBS mesh) is sampled every 0.25 mm (nearest voxel) up to 50 mm from the skin. Bone samples (labels 4, 7, 8: bone, compact, spongy) are counted until the first intracranial sample (labels 1–3: WM, GM, CSF). Lower is better.

`t_i` is NaN (worst) where the ray meets no bone or reaches no intracranial tissue within 50 mm (face, neck, skull base). Without `final_tissues.nii.gz`, `t_i` is NaN everywhere, a warning is logged, and `weight_skull_thickness` is ignored.

A few vertices get implausibly thin values (≤ 1 mm): neck rays reaching the spinal canal, and skin next to the ear where charm places bone or CSF directly under the skin. These vertices also have large skin–target angles and are rarely chosen unless thickness dominates the weights.

### 5a  Combine and Evaluate Scores

PlanTUS combines the normalised metrics into a weighted composite score; headless mode places the vertex with the minimum score.

**The composite score**

Each metric is min–max normalised to **[0, 1]** over its finite values. NaN or infinite values are set to 1 (worst), also for the inverted intersection metric.

```
score_i = ( w_dist  × norm(|d_i − optimal_distance|)
          + w_ang   × norm(α_i)
          + w_inter × (1 − norm(x_i))
          + w_skull × norm(β_i)
          + w_thick × norm(t_i) )
        ÷ (w_dist + w_ang + w_inter + w_skull + w_thick)
```

If `t_i` is unavailable (all NaN, or an older `plantus_metrics.mat` without it), `w_thick` is dropped from numerator and denominator. Vertices with `avoidance == 0`, `d_i < min_distance` or `d_i > max_distance` get `score = inf`. Headless mode places the vertex with the **minimum** score. Interactive mode reports that optimum before `wb_view` opens, and the score and rank of each placed vertex. A few outlying vertices (e.g. 40 mm skull-base rays for `t_i`) compress the spread and weaken that criterion below its nominal weight.

**Criteria evaluation** (`placement.plantus.evaluate`) re-scores the placement under 12 weight sets and flags settings under which a criterion cannot discriminate.

**Criteria evaluation**

**Criteria evaluation** (`placement.plantus.evaluate`, default `true`; needs `save_metrics`) re-scores the placement under 12 weight sets (configured, equal, one criterion at 0.55 with the rest sharing 0.45, and each criterion alone) and writes, next to the metrics file:

| File | Contents |
|------|----------|
| `plantus_evaluation.json` | Placed vertex (rank, each criterion's value, and % of eligible vertices that are better), per-criterion ranges over eligible vertices, the weight sweep, and diagnostics; read by the [placement report](doc_placement.md#placement-report) |
| `plantus_weight_sensitivity.csv` | One row per weight set: chosen vertex, its criteria, distance to the placed vertex |
| `plantus_criteria_maps.png` | Each criterion and the composite score on the skin (4 views) |
| `plantus_weight_sensitivity.png` | Criteria at the placed spot and at each weight set's choice; all chosen spots on the skin |

Diagnostics flag settings under which a criterion cannot discriminate between positions:

| Code | Condition |
|------|-----------|
| `distance_range_unconstrained` | `[min_distance, max_distance]` excludes < 5% of the skin outside the avoidance mask (e.g. a large `flhm_list` value) |
| `intersection_sparse` | Beam–target intersection non-zero at < 2% of eligible vertices (small target mask) |
| `<criterion>_unavailable` / `_nan` | Criterion undefined at all / > 25% of eligible vertices |
| `placed_ineligible` | Placed vertex excluded under the configured scoring (interactive selection) |
| `placed_not_optimum` | Placed vertex is not the composite optimum (interactive selection) |
| `tradeoff_<criterion>` | At the placed vertex a weighted criterion is worse than at > 50% of eligible vertices |
| `weight_sensitive` | A single-criterion-heavy weight set moves the chosen spot > 20 mm |

Warnings also go to the placement log. Evaluation failures never abort a placement.

**`plantus_metrics.mat` and offline re-scoring**

`plantus_metrics.mat` (`placement.plantus.save_metrics`, default `true`) is written to `<output_dir>/plantus_metrics.mat`. It holds skin coordinates, normals and faces, the target centre, `d_i`, `α_i`, `x_i`, `β_i`, `t_i` (`skull_thickness`), the avoidance mask, `hemisphere_ok` (1 on the side `hemisphere` allows; all 1 without it), `electrode_ok` (0 where the transducer would cover an `avoid_electrodes` zone; all 1 without it), the composite score, `best_vertex` (composite optimum), `selected_vertex` (vertex placed), `selection_mode` (`auto` headless, `gui` interactive, `manual` after `--do_only_trajectory`), `min_distance`, `max_distance`, `optimal_distance`, and the weights. Vertex indices and faces are 0-based. Each run deletes an existing `plantus_metrics.mat` first, even with `save_metrics: false`.

Use `compute_composite_score` in `plantus_common.py` to re-score under other weights without new ray casts. The evaluation runs `plantus_evaluation.py` on the metrics; to evaluate an existing metrics file, run `python functions/neuronav/plantus_evaluation.py <plantus_metrics.mat>`.

### 5b  Select a Vertex Interactively

With `placement.plantus.interactive = 1`, `wb_view` opens a scene with the maps 4a–4d, one per tab. The skull-thickness map (`skull_thickness_skin.func.gii`) is loaded too and can be chosen as an overlay in any tab. Each click replaces the selection and prints the vertex's criteria, composite score, and rank (and the composite optimum) to the log.

**Review dialog and requirements**

Closing `wb_view` places the last selected vertex (step 6) and opens its placement scene (transducer and focus on skin and T1) in a second `wb_view`. A review dialog then offers *Use this position*, *Choose another vertex* (the planning scene reopens; metrics are not recomputed) or *Cancel* (the launcher exits non-zero and PRESTUS stops). Closing the planning scene without a click reviews the previous vertex, or aborts if there is none.

Interactive mode requires:

- A graphical display (desktop or VNC session; not a batch/HPC job). The MATLAB desktop is not needed: `placement.plantus.interactive = 1` also works under `matlab -batch` and from the Nexus
- `pynput` (mouse listener); on Linux it needs an X display, on macOS Accessibility permission for the terminal/MATLAB
- Connectome Workbench `wb_view`, on `PATH` or via `placement.plantus.connectome_wb_path`
- PyQt5 for the review dialog (part of SimNIBS)

**The `--selection` launcher option**

`--selection` sets how a vertex is confirmed: `review` (the dialog above; PRESTUS uses it), `prompt` (`Generate transducer placement for vertex N? (yes/no)` after each click, for a terminal), `last_click` (no review), and `auto` (default: `prompt` when stdin is a terminal, else `review` if PyQt5 is available, else `last_click`). If no vertex is confirmed, the launcher exits non-zero. If `wb_view` exits at once without a click, the planning scene is reopened without the skull-thickness map.

### 6  Compute the Placement Geometry

For the selected vertex, PlanTUS computes the beam direction and the transducer centre (`prepare_acoustic_simulation`) and writes a 4 × 4 [Localite](https://www.localite.de/en/) position matrix (RAS mm).

**Output files**

Outputs go to `<output_dir>/vtx<N>/`, where `<output_dir>` is the per-target [placement run folder](doc_outputs.md#where-outputs-live) `<path.placement>/sub-XXX/plantus/<target_name>/`:

| File | Contents |
|------|----------|
| `*_Localite.mat` | `position_matrix` (4×4, RAS mm), **used by PRESTUS** |
| `*_Localite.txt` | Plain-text copy |
| `*_kPlan.mat` | Same matrix in [k-Plan](https://brainbox-neuro.com/products/k-plan) convention (m, axes permuted) |
| `*_Localite_XML.txt`, `*_Localite_dummyXML.txt` (2.x) | Fake Localite XML snippet (rewritten on each run) |
| `*_Trajectory_Brainsight.txt`, `*_Trajectory_BabelBrain.txt` | Trajectory for Brainsight and BabelBrain |
| `*Focus*`, `*TransducerModel*.surf.gii` | Focus and transducer surface models at the position |
| `scene.scene` | Workbench placement scene (all modes; opened only by the Workbench picker) |

PlanTUS names the files `<mask>_vtx<N>_…`.

`<output_dir>` itself holds the skin/skull surfaces, the metric maps (`distances_skin`, `distances_skin_thresholded`, `angles_skin`, `target_intersection_skin`, `skin_skull_angles_skin`, `skull_thickness_skin`, `avoidance_skin`; `.func.gii`), the planning `scene.scene`, and `plantus_metrics.mat`.

**Beam direction and transducer centre**

For the selected vertex *v*:

1. **Beam direction**: PlanTUS aims from the skin vertex at the target centre (its default `target_centered` orientation), as a unit vector pointing into the head; the PlanTUS page draws this axis.
2. **Transducer centre**: `transducer_centre = skin_coordinate_v − (plane_offset + additional_offset) × beam_direction`. `plane_offset` is the distance from the bowl apex to the [exit plane](doc_glossary.md#exit-plane) (`curv_radius_mm − dist_geom_ep_mm`); `additional_offset` is `placement.skin_gap_mm`, the gap between skin and exit plane.
3. **Localite position matrix** (`PlanTUS.create_Localite_position_matrix`): column 3 = `transducer_centre`, column 0 = `beam_direction`, columns 1–2 by Gram–Schmidt.

### 7  Read the Output into PRESTUS

`position_transducer_plantus.m` loads the most recent `*Localite.mat` under `<path.placement>/sub-XXX/plantus/<target_name>/` written during the current run. If there is none, it errors (`PRESTUS:plantus:noOutput`). `localite_matrix_to_positions` converts `position_matrix` into `trans_pos` and `focus_pos` in voxel coordinates. A T1 overlay plot (`plot_placement_t1_overlay`) of the transducer and target is written to the subject output folder.
## Coordinate Conventions

| Frame | Units | Description |
|-------|-------|-------------|
| Voxel / grid | integer indices | PRESTUS simulation grid |
| RAS+ (subject) | mm | T1 image world space; used by Localite matrix |
| MNI | mm | Template space; target specified here, mapped to RAS via SimNIBS |
| k-Plan | m, permuted axes | Not used by PRESTUS |
