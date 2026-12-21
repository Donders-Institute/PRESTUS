# CT-Based Skull Mapping

![Pipeline steps; this page belongs to 4 Grid & medium](assets/figures/fig_stage-strip-medium_diagram.svg){ .stage-strip }

By default each skull layer of a `layered` simulation takes one value per property, although skull bone properties can vary within and between individuals. A CT gives the skull subject-specific properties instead. With `pct.enabled: 1`, PRESTUS maps the Hounsfield units (HU) of a CT to density, sound speed, and attenuation within the skull layer. The CT is one of two images:

- a **measured CT** of the subject (`path.ct_pattern`), or
- a **pseudo-CT** that PRESTUS generates from a UTE/PETRA MR image, used when `path.ct_pattern` is empty.

Both feed the same HU-to-property mapping; only the pseudo-CT needs the UTE-to-HU step first.

On this page:

- [Setting Up a Pseudo-CT Run](#setting-up-a-pseudo-ct-run): the scan, the tools, the minimum config, and the outputs.
- [Using a Measured CT](#using-a-measured-ct): the CT's requirements and the minimum config.
- [Skull from the CT](#skull-from-the-ct): taking the skull from an HU threshold instead of the segmentation, as BabelBrain does.
- [Soft Tissue from the CT](#soft-tissue-from-the-ct): letting an HU threshold separate soft tissue from water, as planning tools that segment the CT by density do.

!!! note "At a glance"
    - **When you need it:** When you want skull properties that follow the individual skull, and have a CT or a UTE/PETRA scan.
    - **Before you start:** A CT co-registered to the T1w, or a UTE/PETRA image per subject plus [FSL](https://fsl.fmrib.ox.ac.uk/fsl/docs/) and [ANTs](https://github.com/ANTsX/ANTs).

Subpages:

- [From UTE to Pseudo-HU](doc_pseudoCT_generation.md): for choosing `pct.skull_mapping` and the matching `pct.density_calibration`; read it whenever you change either from the default.
- [Skull Property Mappings](doc_pseudoCT_property-mappings.md): for choosing how pHU become skull density, sound speed, and attenuation, with the equations and references.

![Pseudo-CT: a UTE image converted to pseudo-HU, then to a skull property such as density](https://github.com/jkosciessa/PRESTUS_bin/raw/main/img/ute_pct_density.png)

!!! warning "Experimental"
    (pseudo-)HU mapping is an experimental feature in active development. The most suitable mapping remains an active area of research; treat all mappings as experimental. See [PRESTUS issue #43](https://github.com/Donders-Institute/PRESTUS/issues/43).

## Setting Up a Pseudo-CT Run

1. Acquire an MR sequence with detailed bone contrast (PETRA UTE; example parameters below).
2. Run [SimNIBS](https://simnibs.github.io/simnibs/build/html/index.html) with the T1w and the PETRA UTE scan (instead of the T2w) as inputs, either in PRESTUS (**default**) or in the SimNIBS GUI. The UTE image is the one in `path.t2_pattern`, which SimNIBS registers to the T1 as `m2m_sub-XXX/T2_reg.nii.gz` (`UTE_reg.nii.gz` is also read).
3. Set `pct.enabled: 1`. PRESTUS runs `pct_create_pseudoCT.sh` after segmentation if `pseudoCT.nii.gz` does not exist yet. This needs **FSL** (`fslmaths`), **ANTs** (`N4BiasFieldCorrection`, `SmoothImage`), and **[MATLAB](https://www.mathworks.com/products/matlab.html)** on `PATH`; set `startup.fsl_bin_path` and `startup.ants_bin_path` so PRESTUS can prepend them. On HPC, also set `startup.matlab_bin_path`.

Minimum config:

```yaml
path:
  t2_pattern: 'sub-%1$03d_UTE.nii.gz'  # UTE image (used for both SimNIBS and pseudoCT)

startup:
  fsl_bin_path: '/opt/fsl/bin'           # prepended to PATH for fslmaths
  ants_bin_path: '/opt/ants/bin'          # prepended to PATH for N4BiasFieldCorrection, SmoothImage
  matlab_bin_path: '/opt/matlab/R2024a/bin/matlab'  # required on HPC; local falls back to matlabroot

pct:
  enabled: 1
  ute_sequence: 'auto'       # petra / zte; 'auto' reads it from the UTE image's JSON sidecar or file name
  debug: 1                   # keep intermediate images in the debug_pct/ subfolder
  mapping_density: 'k-plan'
  density_calibration: ''    # HU->density table for k-plan; '' = k-Plan default (see Matching the CT Calibration)
  mapping_soundspeed: 'k-plan'
  mapping_attenuation: 'k-plan'
```

Outputs go to `<path.pct>/sub-XXX/`, or to `<parent of path.seg>/pct/sub-XXX/` when `path.pct` is empty:

| File / folder | Content |
|---|---|
| `pseudoCT.nii.gz`, `tissues_mask.nii.gz` | pseudo-CT and tissue mask |
| `pseudoCT.json` | sidecar: skull mapping, segmentation folder, PRESTUS version |
| `debug_pct/` | intermediate images and the log |
| `log_hpc/` | cluster job logs |

**Reuse.** An existing `pseudoCT.nii.gz` is used and not regenerated. Its `pseudoCT.json` must record the current `pct.skull_mapping`; otherwise the run stops with `prestus:cache:signatureMismatch` (see `io.cache_signature_check`). To regenerate, move the folder aside or set `path.pct` to another folder. A pseudo-CT without a sidecar is used with the warning `prestus:cache:unverified`. A pseudo-CT inside `m2m_sub-XXX/` is used with the warning `PRESTUS:pct:legacyLocation`; move it to the pseudo-CT folder. See [Starting from earlier stage outputs](doc_outputs_reuse.md#starting-from-earlier-stage-outputs).

**Manual.** You can also run `pct_create_pseudoCT.sh` in bash before starting PRESTUS. Its fourth argument, the skull mapping, is required; the UTE inversion and normalisation are separate arguments (8 and 9). Left empty, the image is not inverted and the normalisation is the one published with the line, as `pct.ute_sequence` sets it: `image_histogram_peaks` for `cph2025` (PETRA), `brain_percentile` for `miscouridou` (ZTE), and `soft_tissue_peak` for the other mappings. An example wrapper is at `examples/createPseudoCT.sh`. Required modules: SimNIBS, FSL, ANTs.

??? note "Example PETRA UTE parameters"
    From Carpino et al. (2024):

    - TR: 3.32 ms
    - TE: 0.07 ms
    - voxel size: 0.8 mm3
    - 352 sagittal slices
    - flip angle: 2°
    - FoV: 294 mm

## Using a Measured CT

Set `path.ct_pattern` to the subject's CT and `pct.enabled: 1`. The run then needs no UTE image and generates no pseudo-CT.

```yaml
path:
  ct_pattern: 'sub-%1$03d_CT.nii.gz'  # relative to path.anat, like t1_pattern

pct:
  enabled: 1
  density_calibration: ''  # this CT's HU->density table; '' = k-Plan default
  mapping_density: 'k-plan'
  mapping_soundspeed: 'k-plan'
  mapping_attenuation: 'k-plan'
```

- **Units.** The CT must hold Hounsfield units (NIfTI scaling is applied).
- **Registration.** The CT must be co-registered to the T1w: PRESTUS resamples it onto the segmentation grid through both images' world coordinates and does not register it. Voxels outside the CT are set to air (-1000 HU). The run logs the median HU of the skull voxels and warns (`PRESTUS:pct:ctMisregistered`) when it is below 300 HU.
- **Skull voxels.** The skull layer comes from the SimNIBS segmentation, built as for the pseudo-CT, unless `pct.bone_source` is `segmentation_bone`, `hu`, or `mask` ([Skull from the CT](#skull-from-the-ct)). No files are written to the pseudo-CT folder.
- **Calibration.** HU depend on scanner, kVp, and kernel. Set `pct.density_calibration` to this CT's HU-to-density table when you have one; with the k-Plan default, PRESTUS warns (`prestus:pct:ctDefaultCalibration`).
- **Reuse.** Grid and medium caches record the CT's name, size, and date, so replacing the CT rebuilds them.

## Skull from the CT

By default the skull layer is the segmentation's skull, and the (pseudo-)CT only sets its properties. With a pseudo-CT or a measured CT, this skull is the segmentation's bone dilated by one voxel, so it includes a shell of soft-tissue HU on both sides of the bone, which is mapped with bone properties.

With `pct.bone_source: segmentation_bone`, the skull is the segmentation's own bone labels (compact and spongy bone), without that dilation. Bone HU below `pct.bone_hu_threshold` are raised to it, so low-density bone inside the segmentation stays bone with the properties of the threshold, and the shell takes the medium of the nearest soft tissue. It works the same for a pseudo-CT and a measured CT, and needs both a CT and the SimNIBS segmentation.

Low-HU voxels in the segmentation's bone sit mostly at its surface, where a voxel holds bone and soft tissue together. With `pct.bone_low_hu: soft`, bone at or below the threshold leaves the skull instead and joins the nearest soft tissue, so the segmentation limits where bone can be and the CT decides within it. Enclosed low-HU pockets, such as marrow, stay bone when `bone_fill_cavity_ml` covers their volume.

```yaml
pct:
  enabled: 1
  bone_source: 'segmentation_bone'
  bone_hu_threshold: 300   # floor for bone HU
```

With `pct.bone_source: hu`, the skull is instead where the HU exceed `pct.bone_hu_threshold` on the simulation grid. This reproduces how [BabelBrain](doc_babelbrain.md) defines bone on its CT path, so a PRESTUS run can use the same skull as a BabelBrain plan.

```yaml
pct:
  enabled: 1
  bone_source: 'hu'
  bone_hu_threshold: 300   # BabelBrain's values
  bone_median_mm: 2.6
  bone_close_mm: 5
  limits:
    hu_max: 2100
```

The steps run after the pseudo-CT is resampled onto the simulation grid and limited to `limits.hu_*` ([Limits and Interpolation](doc_pseudoCT_property-mappings.md#limits-and-interpolation)): threshold, median-filter the bone mask, open it with a cube of `bone_open_mm` edge (removing specks and spurs), close holes with a cube of `bone_close_mm` edge, keep the largest connected component, and fill enclosed cavities up to `bone_fill_cavity_ml`. Bone voxels below the threshold, which the closing or the cavity filling added, are raised to it. Bone outside the segmentation's skull becomes skull. Segmentation skull voxels outside this bone take the medium of the nearest voxel outside both skull definitions, so the outer side joins the skin and the inner side the brain or CSF (`bone_soft_layer: nearest`); a layer name assigns one layer to all of them. `headmodel.skull_fill_method` is not used.

With `pct.bone_source: mask`, the bone comes from a file instead, for example the bone of another planning tool (`path.bone_mask_pattern`; nonzero voxels are bone, co-registered to the T1w). It is carried onto the simulation grid with the segmentation and then treated as the HU bone above: the same filter, closing and largest component, the same HU floor at `bone_hu_threshold`, and the same handling of segmentation skull outside it. Without a CT, the skull keeps the homogeneous properties of its layer.

??? note "Differences from BabelBrain"
    BabelBrain resamples the CT with a cubic spline onto its own grid (6 points per wavelength); PRESTUS resamples onto `grid.resolution_mm` with `pct.interpolation` (`spline` as BabelBrain). BabelBrain also quantises bone HU into steps for its material table; PRESTUS keeps the continuous HU. BabelBrain first sets segmentation skull outside its bone to brain and then median-filters the label map, which leaves skin on the outer side; `bone_soft_layer: nearest` reaches that result directly. BabelBrain's split into cortical and trabecular bone has no effect on its CT path, so PRESTUS does not reproduce it.

## Soft Tissue from the CT

By default the segmentation decides where tissue ends and water begins. With `pct.soft_hu_threshold`, the CT decides instead, on the simulation grid and outside the skull: tissue below the threshold becomes water (for example air spaces), and water at or above it takes the medium of the nearest soft tissue. This includes tissue that the CSF-based crop (`headmodel.csf_expansion`) turned into water, such as the face and neck. Outside the CT's field of view the segmentation decides. Combined with `bone_source: hu`, the whole head model then follows CT thresholds, as in planning tools that segment the CT by density. `headmodel.fill_enclosed_water: 1` also gives water enclosed by the head, such as sinus air, the medium of the nearest soft tissue.

```yaml
pct:
  enabled: 1
  bone_source: 'hu'
  bone_hu_threshold: 240     # 1150 kg/m3 with the k-Plan calibration
  soft_hu_threshold: -99     # 900 kg/m3 with the k-Plan calibration
  bone_fill_cavity_ml: 0.6   # estimated on one k-Plan case (0.50-0.74 mL); k-Plan does not publish it
headmodel:
  fill_enclosed_water: 1
```
