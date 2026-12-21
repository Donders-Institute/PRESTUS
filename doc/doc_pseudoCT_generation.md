# From UTE to Pseudo-HU

![Pipeline steps; this page belongs to 4 Grid & medium](assets/figures/fig_stage-strip-medium_diagram.svg){ .stage-strip }

The pseudo-CT is only as good as the line that turns UTE intensity into pseudo-Hounsfield units (pHU), and that line returns HU on the scale of the CT it was fitted to. This page describes the available UTE-to-HU mappings, how the UTE is normalised before the mapping, how PRESTUS generates the pseudo-CT, and how to pair each mapping with the HU-to-density calibration of the same CT.

On this page:

- [UTE Sequence Defaults](#ute-sequence-defaults): `pct.ute_sequence` and the default settings for PETRA and ZTE.
- [Choosing the UTE-to-HU Mapping](#choosing-the-ute-to-hu-mapping): the `pct.skull_mapping` options and the generation steps.
- [Normalising the UTE](#normalising-the-ute): `pct.ute_normalisation` and `pct.ute_invert`.
- [Defining the Skull](#defining-the-skull): air cells next to bone, the floor in bone, and the boundary smoothing.
- [Matching the CT Calibration](#matching-the-ct-calibration): pairing `pct.skull_mapping` with `pct.density_calibration`.

!!! note "At a glance"
    - **When you need it:** When PRESTUS cannot tell PETRA from ZTE, when you change `pct.skull_mapping` from the sequence default, use your own UTE-to-HU line, or set `pct.density_calibration`.
    - **Before you start:** A pseudo-CT run set up as in [Setting Up a Pseudo-CT Run](doc_pseudoCT.md#setting-up-a-pseudo-ct-run).

## UTE Sequence Defaults

`pct.skull_mapping`, `pct.ute_normalisation`, and `pct.ute_invert` are empty by default. PRESTUS then uses the published line and normalisation for the UTE sequence in `pct.ute_sequence`:

| `ute_sequence` | `skull_mapping` | `ute_normalisation` | `ute_invert` |
|---|---|---|---|
| `petra` | `cph2025` ([petra2density](https://github.com/simnibs/petra2density)) | `image_histogram_peaks` ([petra-to-ct](https://github.com/ucl-bug/petra-to-ct)) | `0` |
| `zte` | `miscouridou` ([Miscouridou et al., 2022](https://doi.org/10.1109/TUFFC.2022.3198522)) | `brain_percentile` (Miscouridou et al., 2022) | `0` |

With `ute_sequence: 'auto'` (default), PRESTUS reads the sequence from the UTE image in `path.t2_pattern`. It searches the image's JSON sidecar (as written by dcm2niix: `SequenceName`, `PulseSequenceName`, `PulseSequenceDetails`, `ProtocolName`, `SeriesDescription`), then the file name, for `petra` or `zte`. The run log and the Nexus name the sequence found and where. When neither or both names occur, set `ute_sequence` to `petra` or `zte`. Alternatively set `skull_mapping`: `cph2025` or `miscouridou` then also selects its sequence's normalisation, and any other line uses `soft_tissue_peak`. With neither set, pseudo-CT generation stops. Every key you set yourself is kept, so all three settings can be chosen independently.

The lines expect bone darker than soft tissue, as PETRA and ZTE images show it when acquired, so neither setting inverts the image. If your image was exported with bone brighter than soft tissue (an inverted, CT-like display), set `pct.ute_invert: 1`.

## Choosing the UTE-to-HU Mapping

`pct.skull_mapping` sets the linear UTE→pHU mapping of the skull; empty, it follows the [UTE sequence](#ute-sequence-defaults). Soft tissue is set to 42 HU and air to -1000 HU for every mapping.

| `skull_mapping` | pHU |
|---|---|
| `kosciessa` (deprecated) | individualised: a line fitted per subject through three UTE histogram points set to 1900, 700, and 300 HU (see below). Warns `prestus:pct:deprecatedSkullMapping`; to keep a subject's fit, use `custom` with the slope and intercept in `debug_pct/pCT_skull_mapping.txt` |
| `miscouridou` | pHU = −2085 UTE + 2329 ([Miscouridou et al., 2022](https://doi.org/10.1109/TUFFC.2022.3198522); fitted on GE ZTE) |
| `cph2025` | pHU = −2080.02 UTE + 2133.23 ([petra2density](https://github.com/simnibs/petra2density); fitted on Siemens PETRA: use with `density_calibration: cph2025`) |
| `carpino` (deprecated) | pHU = -2194 UTE + 2236. Warns `prestus:pct:deprecatedSkullMapping`; the same line is `custom` with `custom_slope: -2194`, `custom_intercept: 2236` |
| `wiesinger` | pHU = -2000 (UTE-1) + 42 |
| `treeby` | pHU = -2929.6 UTE + 3274.9 ([ucl-bug/petra-to-ct](https://github.com/ucl-bug/petra-to-ct); fitted to 80 kVp CT: use with `density_calibration: ucl_lowdose_80kvp`, see [below](#matching-the-ct-calibration)) |
| `custom` | pHU = `pct.custom_slope` UTE + `pct.custom_intercept` (any other linear map) |

??? note "The generation steps"
    - UTE: threshold at 0, optional inversion (`pct.ute_invert`), bias field correction, then division by the reference intensity of `pct.ute_normalisation` (normalised UTE intensity = 1; see [Normalising the UTE](#normalising-the-ute)). `pct_ute_normalisation` finds it.
    - pHU soft tissue (normalised UTE intensity = 1): 42 HU ([Wiesinger et al., 2018](https://doi.org/10.1002/mrm.27134)).
    - pHU air: -1000 HU (Wiesinger et al., 2018; [Miscouridou et al., 2022](https://doi.org/10.1109/TUFFC.2022.3198522)).
    - pHU skull: the linear mapping set by `pct.skull_mapping` (table above).
    - `kosciessa` (`pct_skullmapping_fit`) fits a least-squares line through three points from the UTE histograms of charm cortical and trabecular bone: the lower quarter-max crossing of the cortical histogram → 1900 HU, the crossover of the two histograms → 700 HU, and the upper quarter-max crossing of the trabecular histogram around its x-weighted peak → 300 HU. Bins 0.9–1.1 are replaced by a spline against soft-tissue partial volume. The anchors, width level, and interpolation window are options of `pct_skullmapping_fit`.
    - Skull: charm bone (labels 7 and 8) dilated once with a 3×3×3 box; this is bone (label 4) in the pseudo-CT's tissue mask. See [Defining the Skull](#defining-the-skull).
    - 3D Gaussian smoothing (`pct.smoothing_sigma_mm`, 0.5 mm, ANTs SmoothImage) of the composite gives graded values in the one-voxel rim around charm bone and at the scalp. Values in charm bone stay unsmoothed.

## Normalising the UTE

A UTE→HU line holds on the UTE scale it was fitted on, so each line comes with a normalisation. `pct.ute_normalisation` divides the bias-corrected UTE by one of these reference intensities:

| `ute_normalisation` | Reference intensity (= 1 after normalisation) | Used by |
|---|---|---|
| `soft_tissue_peak` | peak of the log-intensity histogram of grey and white matter | `kosciessa`; Wiesinger et al. |
| `head_histogram_peak` | fullest of 100 equal bins over the head voxels that are not bone | petra2density |
| `image_histogram_peaks` | right-most of the two largest peaks of the image histogram, with voxels outside the head (charm label 0) set to 0 and the first bin dropped (unit-wide bins, at least `pct.ute_peak_distance` apart) | ucl-bug/petra-to-ct; PETRA default |
| `brain_percentile` | `pct.ute_normalisation_percentile` (95) of brain and CSF intensities | Miscouridou et al.; ZTE default |

`image_histogram_peaks` bins raw scanner intensities, so it needs an intensity range below 2^16 and a peak spacing on that scale.

Every rule refers to brain or soft tissue, so after normalisation grey and white matter lie near 1. PRESTUS checks this: when the median of grey and white matter divided by the reference intensity falls outside 1/3 to 3, pseudo-CT generation stops (`prestus:pct:normalisationImplausible`). This happens, for example, when the two largest peaks of a histogram are background noise, which would map the skull to air. PETRA images often have a noisy background rather than a zero one, which is why `image_histogram_peaks` sets voxels outside the head to 0 first: on the whole image, two of our PETRA images peaked on the background (divisor 278 against brain near 9400). Choose another `pct.ute_normalisation`, such as `soft_tissue_peak`, and check `pct.ute_invert`.

The lines expect bone darker than soft tissue. For an image delivered with bone brighter than soft tissue, set `pct.ute_invert: 1`: the UTE becomes its maximum minus its value before bias correction.

`pct.ute_normalisation` and `pct.ute_invert` follow the [UTE sequence](#ute-sequence-defaults) when empty. With a `skull_mapping` set and the sequence unknown, `cph2025` and `miscouridou` take their own sequence's normalisation, other lines `soft_tissue_peak`; the image is not inverted.

## Defining the Skull

The skull of the pseudo-CT is charm bone plus a one-voxel rim around it. The line sets the HU in charm bone; the rim gets graded values between bone and the neighbouring soft tissue or air.

| Key | Default | Effect |
|---|---|---|
| `pct.air_touching_bone` | `'air'` | Air voxels touching charm bone (sinus and mastoid air cells) are air (-1000 HU) and enter the smoothing as air. `'bone'` gives them the line's value (about 1800 HU, since air has almost no UTE signal) and adds one more voxel of skull beyond them |
| `pct.bone_floor` | `1` | Line values in charm bone below the soft-tissue value (42 HU) are raised to it |
| `pct.smoothing_sigma_mm` | `0.5` | Width (sigma) of the boundary smoothing [mm], the same at every grid resolution; `0` leaves the boundaries as steps. On measured CTs at 1 mm, smoothing wider than about 0.5 mm overestimates the HU next to bone |

Pseudo-CTs made before v0.7 used another skull definition: a run that finds one stops with a signature mismatch, so regenerate it.

## Matching the CT Calibration

A UTE→HU line returns HU on the scale of the CT it was fitted to. That scale depends on scanner, tube voltage (kVp), and reconstruction kernel: at 80 kVp, bone has about 1.35 times the HU it has at about 120 kVp. The simulation needs density, and turning HU into density needs the calibration of that same CT. **Set `pct.skull_mapping`, `pct.mapping_density: k-plan` and `pct.density_calibration` together:**

| `skull_mapping` | CT the line was fitted to | `mapping_density` | `density_calibration` |
|---|---|---|---|
| `kosciessa` (deprecated), `miscouridou`, `carpino` (deprecated), `wiesinger` | clinical CT, about 120 kVp (assumed; for `kosciessa` the anchors 1900/700/300 HU are assumed on this scale) | any | `''` ([k-Plan](https://k-plan.io/) default) |
| `treeby` | low-dose CT, 80 kVp, BONEPLUS kernel (UCL) | `k-plan` | `ucl_lowdose_80kvp` |
| `cph2025` | the cph2025 phantom calibration | `k-plan` | `cph2025` |
| `custom` with your own line | your CT (any scanner and kVp) | `k-plan` | path to that CT's phantom table |

```yaml
pct:
  skull_mapping: 'treeby'
  mapping_density: 'k-plan'
  density_calibration: 'ucl_lowdose_80kvp'   # the 80 kVp CT treeby was fitted to
  mapping_soundspeed: 'k-plan'               # follows from density
  mapping_attenuation: 'k-plan'
```

`pct.density_calibration` values:

| Value | Table |
|---|---|
| `''` (default) | k-Plan default (`config/ct_calibration/kplan_default.csv`) |
| `'ucl_lowdose_80kvp'` | UCL low-dose CT (GE Revolution, 80 kVp, BONEPLUS; CIRS 062M phantom): the CT behind `skull_mapping: treeby`. Bone has about 1.35× the default's HU for the same density |
| `'cph2025'` | petra2density's phantom calibration, the CT behind its line −2080.02·UTE + 2133.23 (`skull_mapping: cph2025`). Bone has about 0.85× the default's HU |
| a path | any CSV with two columns, HU and density [kg/m³] (lines starting with `#` are comments), e.g. a phantom scan of your own scanner or a table that goes with a study-specific `custom` line |

Tables are applied piecewise linearly and extrapolated linearly beyond their end points. For a line fitted at another kVp, scan a density phantom with the same protocol and pass its table; no HU conversion between kVp is needed. `medium_setup` prints the resolved table and records it in the medium statistics.

Only `k-plan` reads the calibration; with another density mapping it is ignored, with a warning. The other mappings assume a fixed, clinical HU scale. Use them with lines on the clinical scale only; otherwise use `k-plan` with the matching calibration. PRESTUS warns when `skull_mapping: treeby` or `cph2025` is used without `mapping_density: k-plan` and its own table (`ucl_lowdose_80kvp`, `cph2025`).

??? note "HU scale assumed by the other mappings"
    - `k-wave`: [Schneider et al.](https://doi.org/10.1088/0031-9155/41/1/009); `marsac`: 300–2000 HU; `air-tissue` (needed by `pichardo` and `mcdannold`): about −1000 to 1000 HU.
    - `webb` sound speed and attenuation: GE 120 kVp, B kernel by default; scanner-specific values via `pct.webb_*`.
    - `aubry` and `mueller` rescale by the skull's own minimum and maximum HU. They are insensitive to the HU scale but remove between-subject differences in density level.
