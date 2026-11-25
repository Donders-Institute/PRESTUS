# Heuristic Transducer Placement

![Pipeline steps; this page belongs to 3 Placement](assets/figures/fig_stage-strip-placement_diagram.svg){ .stage-strip }

When only a target is known, the transducer position still has to be chosen, and it decides how much skull lies in front of the transducer. `placement.mode: 'heuristic'` searches the skull surface for a transducer position whose geometric focus reaches an MNI target, keeps candidates whose [exit plane](doc_glossary.md#exit-plane) intersects little skull and selects the one closest to the target. Besides the target and the focal depth (`transducer.focal_distance_ep` or `focal_distance_bowl`), which sets the search radius, no manual input is needed, which suits automatic end-to-end workflows.

On this page:

- [Candidate Table](#candidate-table): the metrics computed for every candidate position.
- [Avoiding the Ears](#avoiding-the-ears): dropping candidates whose transducer would cover the outer ear.
- [Position Selection](#position-selection): the selection criteria and the coordinate output.
- [Placement Figures](#placement-figures): the overview and T1 overlay figures.
- [Localite Planning Image](#localite-planning-image): a header-adjusted T1 for [Localite](https://www.localite.de/en/).

!!! note "At a glance"
    - **When you need it:** When you have a target but no planned transducer position, e.g. for many subjects at once.
    - **Before you start:** A [SimNIBS](https://simnibs.github.io/simnibs/) segmentation, an MNI target, and the focal depth (`transducer.focal_distance_ep`).

```yaml
placement:
  mode: 'heuristic'
  heuristic:
    mni_target_mm: [-29, -6, 7]   # target in MNI mm
    target_name: 'target'         # used in output file names
```

The search converts the target to subject space with SimNIBS tools, finds candidate positions on the skull by expanding a sphere, scores each candidate (target distance, intersection with skin, mean and variance of the distances to skin and skull), optionally removes positions over the ears, and selects one position by the criteria below. Candidates and the selected position are written to the [placement run folder](doc_outputs.md#where-outputs-live), `<path.placement>/sub-XXX/heuristic/<target_name>/`; a copy of the selected position also goes to `path.localite_export` when set. All parameters: [overview](doc_parameters_placement.md#heuristic-placement-placementheuristic).

`transducer_positioning` runs the search; `transducer_positioning_start` calls it. Candidate positions come from an expanding sphere on the skull. For each candidate it computes the intersection proportion between the transducer and skin, mean and variance of the distances to skin and skull, and the geometric focus and exit plane positions. Each candidate's exit plane lies `placement.skin_gap_mm` (default 5 mm) off the scalp.

## Candidate Table

`tpars_sub-XXX_target.csv` lists every candidate with the columns below. Use it to pick a candidate yourself, e.g. one with `prop_intersect < 0.05` and minimal distance to the target, supported by visual inspection.

| Metric          | Description                                    | Interpretation  |
|-----------------|------------------------------------------------|-----------------|
|`idx`            | index                                          | |
|`trans_x`        | Transducer x-coordinate (voxels)               | |
|`trans_y`        | Transducer y-coordinate (voxels)               | |
|`trans_z`        | Transducer z-coordinate (voxels)               | |
|`targ_x`         | Target x-coordinate (voxels)                   | |
|`targ_y`         | Target y-coordinate (voxels)                   | |
|`targ_z`         | Target z-coordinate (voxels)                   | |
|`dist_to_target` | Euclidean distance transducer-to-target (voxels)| |
|`prop_intersect` | Fraction of voxels in the transducer’s orthogonal plane that intersect with the skull mask. | Low values (≈ 0) indicate minimal skull obstruction; high values (> 0.3) indicate significant bone interference. |
|`mean_dist_skin` | Mean distance from **non‑intersecting** voxels to the skin boundary. | Average proximity of the plane to the skin surface. |
|`var_dist_skin`  | Variance of distances from non‑intersecting voxels to the skin boundary. | Higher variance: surface curvature or oblique intersection. |
|`mean_dist_skull`| Mean distance from **all** voxels in the plane to the nearest skull boundary. | Average clearance between the plane and skull. |
|`var_dist_skull` | Variance of distances to the skull boundary. | Irregularity of skull spacing within the beam footprint. |

## Avoiding the Ears

A transducer over the ear would rest on the pinna, not on the scalp. PRESTUS marks the outer ear automatically, from the SimNIBS fiducials and the shape of the head (see [how the outer ear is found](doc_placement.md)). A candidate covers the ear when outer-ear tissue lies inside its aperture, from 10 mm behind the bowl apex to 20 mm in front of the exit plane. With `placement.ears.avoid_in_heuristic` (default on), such candidates are dropped before the position is selected; the candidate table lists the covered ear volume as `ear_ml`. Without the fiducials (segmentations from before SimNIBS 4), no candidate is dropped and the log says why.

## Position Selection

The accepted intersection with the skull is set by `placement.heuristic.criterion_intersection`. If no candidate meets it, the criterion is expanded by `expand_step` (default: 1%) until one does, up to 0.3; if none qualifies then, placement stops with an error. The keys below sit under `placement.heuristic`; an empty value (`[]`, the default) switches a criterion off.

Optionally, candidates whose beam path crosses internal air (sinuses, nasal cavity, mastoid cells) are then dropped: `criterion_air` (off by default; for example 0.1) is the largest share of a beam cross-section, between the exit plane and the target, that may lie in air. The beam is approximated by a cone from the transducer aperture to the target, and the air comes from [`headmodel.air_cavities`](doc_head-model.md#air-cavity-check) (by default the SimNIBS charm air label). When every candidate exceeds the criterion, those with the least air are kept, with a warning. The candidate table lists each candidate's `air_frac_max` and, for the whole path, `air_frac_vol`, also when the criterion is off.

!!! warning "Experimental"
    The air criterion is not validated: the cone is a geometric stand-in for the beam, and a candidate it accepts can still be flagged by the [air-cavity check](doc_head-model.md#air-cavity-check) after simulation.

Four further criteria, off by default, keep the candidates whose mean distance from the exit plane to skin or skull is short (`criterion_skin_mean`, `criterion_skull_mean`) or whose distance varies little across the exit plane (`criterion_skin_var`, `criterion_skull_var`), each as a quantile. See [Heuristic placement parameters](doc_parameters_placement.md#heuristic-placement-placementheuristic).

Among the candidates that meet the criteria, the one closest to the target is selected. To place another candidate instead, set `placement.heuristic.candidate` to its `idx` in the candidate table; the criteria are then not applied (an `idx` the table does not hold stops the run). The Nexus *Heuristic* sub-tab sets it: it plots and lists the candidates of the last run, and *Place here* places the one you click, reusing the candidate table rather than recomputing it. The output table gives its coordinates in **voxel (grid space)**, **mm (Localite space)**, and **mm (RAS+ space)**, based on the image header of the segmentation image.

!!! warning
    Localite mm coordinates assume that the Localite planning image has `canonical_affine_transform` applied (see [Localite planning image](#localite-planning-image)). They are the 0-based voxel indices ([MATLAB](https://www.mathworks.com/products/matlab.html) index − 1) rescaled by the voxel sizes in the header, with no affine transformation. Always verify coordinates visually.

??? note "Example coordinate output table"
    ```
    trans_x	161
    trans_y	138
    trans_z	246
    targ_x	117
    targ_y	139
    targ_z	161

    <...>

    LOCALITE_Transducer_mm	Inf
    loc_trans_x_mm	144.9
    loc_trans_y_mm	123.09
    loc_trans_z_mm	221.02

    LOCALITE_Target_mm	Inf
    loc_targ_x_mm	105.3
    loc_targ_y_mm	124.88
    loc_targ_z_mm	144.65

    RAS_Transducer_mm	Inf
    ras_trans_x_mm	43.35
    ras_trans_y_mm	-16.17
    ras_trans_z_mm	82.3

    RAS_Target_mm	Inf
    ras_targ_x_mm	5.45
    ras_targ_y_mm	-20.71
    ras_targ_z_mm	5.19
    ```

## Placement Figures

PRESTUS generates an overview of the selected transducer placement:

![Heuristic placement result: target and transducer on a coronal segmentation slice, and the transducer on the 3D scalp surface](https://github.com/jkosciessa/PRESTUS_bin/raw/main/img/ex_heuristic_placement.png)

If `path.localite_export` is set, a copy of the plot and the position table is also written to `<path.localite_export>/sub-XXX/` (`io.dir_localite_export`).

A T1 overlay plot (`plot_placement_t1_overlay`) is generated after the position is selected. It shows the transducer position and target on orthogonal T1 slices and is written to the subject output folder next to the standard placement figure.

## Localite Planning Image

Optional. Localite can struggle with images that contain affine matrices in the image header. With `placement.heuristic.save_localite_t1: true`, PRESTUS writes a header-adjusted T1 planning image for Localite, based on the `T1.nii.gz` in the SimNIBS m2m directory. `path.localite_export` must be set; the image is written as `<path.localite_export>/sub-XXX/sub-XXX_T1_forneuronav.nii`.
