# Metrics Table Columns

![Pipeline steps; this page belongs to 7 Outputs](assets/figures/fig_stage-strip-outputs_diagram.svg){ .stage-strip }

The metrics CSV holds every number a run reports: intensities, pressures, mechanical indices, focal volumes, and, with heating, temperatures and thermal doses. Each column has a precise definition and unit, and several are checked against the ITRUSST non-significant risk limits, so the column you quote decides what your reported value means.

On this page:

- [Metrics Table](#metrics-table): the file and where targeting accuracy is written.
    - [Intensity nomenclature](#intensity-nomenclature): how IPA, I<sub>SPPA</sub>, and the mechanical index are computed.
    - [Acoustic metrics](#acoustic-metrics): global and tissue-specific acoustic columns.
    - [Thermal metrics](#thermal-metrics): global and tissue-specific thermal columns.
    - [Non-significant risk limits](#non-significant-risk-limits): the reference levels the report flags against.

!!! note "At a glance"
    - **When you need it:** To report a value from the CSV, or to check what a column measures.
    - **Before you start:** A finished run; see [Simulation Outputs](doc_outputs.md) for where the CSV is written.

---

## Metrics Table

Filename: `sub-XXX_<simulation_medium><affix>.csv`

One CSV holds all quantitative metrics: acoustic metrics first, then thermal metrics if heating was simulated. Tissue-specific columns exist for layered and phantom simulations.

Targeting accuracy (`modules.run_targeting_analysis`, layered or phantom media) goes to `sub-XXX_<simulation_medium><affix>_targeting.csv`; see [Targeting accuracy](doc_group.md#targeting-accuracy).

### Intensity Nomenclature

All intensity values are **pulse-average intensity (IPA)**, computed from the steady-state peak pressure amplitude:

```
I = p² / (2ρc)   [W/cm²]
```

`p` is the peak pressure amplitude, `ρ` density, and `c` sound speed. The factor 2 averages over the sinusoid's cycle. The result is the temporal-peak intensity (ITP). IPA, the time-average intensity *during* the pulse, is ITP times the ramp factor of `timing.pulse_ramp_dur` and `timing.pulse_ramp_shape`; for pulses without a ramp IPA = ITP. The average over the repetition interval (I<sub>SPTA</sub>) also applies the duty cycle PD/PRI: it is the average within a pulse train, without the pulse-train duty cycle PTD/PTRI.

The **spatial peak** of IPA is [I<sub>SPPA</sub>](doc_glossary.md#isppa). IPA at a specific location (target point, radius average) is labelled IPA.

The **[mechanical index](doc_glossary.md#mi)** per voxel is MI = p⁻ / √f, with p⁻ the peak rarefaction (negative) pressure in MPa and f the centre frequency in MHz (IEC 62359 / FDA). PRESTUS uses the absolute value of `p_min_all` from [k-Wave](https://github.com/ucl-bug/k-wave). For multi-transducer async combinations it uses the per-voxel most-negative pressure across transducers (`p_min_async`).

[Darmani et al. (2022, Clinical Neurophysiology)](https://doi.org/10.1016/j.clinph.2021.12.010) give an overview of the nomenclature.

![Ultrasound intensity nomenclature (Darmani et al., 2022, Figure 2)](https://ars.els-cdn.com/content/image/1-s2.0-S1388245721008920-gr2.jpg)

??? note "References"
    Darmani, G., Bergmann, T. O., Butts Pauly, K., Caskey, C. F., de Lecea, L., Fomenko, A., Fouragnan, E., Legon, W., Murphy, K. R., Nandi, T., Phipps, M. A., Pinton, G., Ramezanpour, H., Sallet, J., Yaakub, S. N., Yoo, S. S., & Chen, R. (2022). Non‑invasive transcranial ultrasound stimulation for neuromodulation. *Clinical Neurophysiology, 135*, 51–73. https://doi.org/10.1016/j.clinph.2021.12.010

### Acoustic Metrics

Focal distances come in two references: columns ending in `_ep_mm` count from the [exit plane](doc_glossary.md#exit-plane), as `focal_distance_ep` does; columns ending in `_bowl_mm` from the bowl apex (`trans_pos`). Group and comparison reports read the earlier `real_focal_distance_mm` as `real_focal_distance_bowl_mm`. See [Transducer-Target Distance](doc_transducer.md#transducer-target-distance).

??? note "Global acoustic columns"
    | Column | Unit | Description |
    |---|---|---|
    | `subject_id` | none | Subject identifier |
    | `freq_Hz` | Hz | Transducer centre frequency |
    | `Isppa` | W/cm² | I<sub>SPPA</sub>: maximum pulse-average intensity across the entire simulation grid |
    | `Isptp` | W/cm² | Spatial-peak temporal-peak intensity across the grid |
    | `Ispta` | W/cm² | Spatial-peak temporal-average intensity across the grid |
    | `Isppa_after_exitplane` | W/cm² | Maximum IPA beyond the transducer exit plane (or within brain if modelled) |
    | `real_focal_distance_bowl_mm` | mm | Distance from the bowl apex (`trans_pos`) to the location of maximum IPA |
    | `real_focal_distance_ep_mm` | mm | Distance from the exit plane to the location of maximum IPA; compare with `focal_distance_ep` |
    | `Ipa_target` | W/cm² | IPA at the specified target coordinate |
    | `Ipa_target_radius` | W/cm² | Mean IPA within a cube of half-width `analysis.focus_area_radius` mm centred on the target, over all voxels (not tissue-masked) |
    | `trans_pos_vox` | voxels | Transducer position in simulation grid coordinates |
    | `focus_pos_vox` | voxels | Target focus position in simulation grid coordinates |
    | `TIC` | none | Cranial thermal index, W<sub>0</sub>/(40 mW/cm · D<sub>eq</sub>) (IEC 62359, with the ITRUSST inputs). W<sub>0</sub> is modelled from the source pressure, not measured, and averaged over the exposure with a window of at most 30 s |
    | `TIC_Deq_mm` | mm | D<sub>eq</sub> of the TIC: diameter of the cone from the aperture rim to the focus where the beam axis enters the skull; the aperture diameter when the axis meets no skull |
    | `TIC_limit` | none | Highest TIC within the ITRUSST exposure-time levels for the protocol's exposure (`timing.ptrd`, else `timing.ptd` for a single train); Inf when the exposure is unknown |
    | `TIC_max_exposure_s` | s | Longest exposure ITRUSST allows at this TIC; Inf up to TIC 1.5, 0 above 6 |
    | `freefield_isppa_wcm2` | W/cm² | Free-water I<sub>SPPA</sub> of the reported results (the `transducer.target_isppa_wcm2` level when results are scaled; layered and phantom simulations); its origin is in `freefield_source` |
    | `freefield_isppa_drive_wcm2` | W/cm² | Free-water I<sub>SPPA</sub> at the simulated drive, before scaling to the target; equals `freefield_isppa_wcm2` when no scaling was applied |
    | `freefield_source` | text | Origin of the free-water I<sub>SPPA</sub>: a free-water simulation (`kwave_simulation`, `jwave_water_sim`, `babelbrain_water_sim`), a reused pressure map (`acoustic_input`), a library drive calibrated against k-Wave (`library_kwave`) or fitted to the analytical model only (`library_analytical`), or, without any of these, the analytical prediction (`rayleigh_annular`, `rayleigh_matrix`); `none` when no value is available |
    | `freefield_isppa_predicted_wcm2` | W/cm² | Free-water I<sub>SPPA</sub> predicted from the Rayleigh integral at the simulated drive: on-axis peak for annular arrays, peak in the focal plane for matrix arrays. Compare with `freefield_isppa_drive_wcm2` to check the source model; never used for scaling. NaN for several transducers, clover layouts, and calibrated matrix phases |

    Water/free-field simulations also include `Psptp` (spatial peak temporal peak pressure), `Ptp_target` (temporal peak pressure at the target) and `MI` (global mechanical index from peak rarefaction pressure, unitless; [ITRUSST](https://itrusst.org/) limit 1.9, labelled "MI (free water)" in the report). They also include the ITRUSST focal metrics (`focal_vol_3dB_mm3`, `focal_vol_6dB_mm3`, `focal_centroid_3dB_bowl_mm`, `focal_centroid_3dB_ep_mm`, `focal_flhm_center_bowl_mm`, `focal_flhm_center_ep_mm`, `focal_fwhm_axial_mm`, `focal_fwhm_lateral_min_mm`, `focal_fwhm_lateral_max_mm`, `focal_6dB_axial_mm`, `focal_6dB_lateral_min_mm`, `focal_6dB_lateral_max_mm`), computed beyond the transducer exit plane.

??? note "Tissue-specific acoustic columns (layered and phantom simulations)"
    | Column | Unit | Description |
    |---|---|---|
    | `Isppa_brain` | W/cm² | Maximum IPA within brain tissue (GM + WM) |
    | `Isppa_skull` | W/cm² | Maximum IPA within skull bone |
    | `Isppa_skin` | W/cm² | Maximum IPA within skin |
    | `Psptp_brain` | Pa | Spatial peak temporal peak pressure within brain tissue |
    | `Psptp_skull` | Pa | Spatial peak temporal peak pressure within skull bone |
    | `Psptp_skin` | Pa | Spatial peak temporal peak pressure within skin |
    | `Psptp` | Pa | Global spatial peak temporal peak pressure across the entire grid (also written for water/free-field runs) |
    | `Ptp_target` | Pa | Temporal peak pressure at the target coordinate |
    | `MI_brain` | none | Maximum mechanical index within brain tissue (GM + WM) |
    | `MI_skull` | none | Maximum mechanical index within skull bone |
    | `MI_skin` | none | Maximum mechanical index within skin |
    | `MI_tc` | none | **Transcranial MI**: maximum mechanical index across all intracranial voxels (WM, GM, CSF, blood; skull bone excluded). Primary safety metric for cavitation risk at the sonication target. ITRUSST limit: 1.9 |
    | `Ix_brain_vox`, `Iy_brain_vox`, `Iz_brain_vox` | voxels | Grid coordinates of peak IPA within brain |
    | `halfmax_ISPPA_volume_brain_mm3` | mm³ | Volume of the −3 dB intensity region within brain (IPA ≥ 50 % of `Isppa_brain`); equals `focal_vol_3dB_mm3` |
    | `focal_vol_3dB_mm3` | mm³ | Volume of the −3 dB focal zone within brain (IPA ≥ 50 % of peak; 10·log₁₀(0.5) = −3 dB) |
    | `focal_vol_6dB_mm3` | mm³ | Volume of the −6 dB focal zone within brain (IPA ≥ 25 % of peak, equivalent to pressure ≥ 50 % of peak) |
    | `focal_centroid_3dB_bowl_mm` | mm | Distance from the bowl apex to the geometric centroid of the −3 dB focal region |
    | `focal_centroid_3dB_ep_mm` | mm | Distance from the exit plane to the geometric centroid of the −3 dB focal region |
    | `focal_flhm_center_bowl_mm` | mm | Distance from the bowl apex to the FLHM centre on the beam axis (`calibration.focal_reference`) |
    | `focal_flhm_center_ep_mm` | mm | Distance from the exit plane to the FLHM centre; the manufacturer-style focal distance |
    | `focal_fwhm_axial_mm` | mm | −3 dB focal width (FWHM of IPA) through the brain peak along the transducer axis (`trans_pos` to `focus_pos`); crossings of half the peak interpolated between grid points. Empty when the focal lobe reaches the grid edge |
    | `focal_fwhm_lateral_min_mm`, `focal_fwhm_lateral_max_mm` | mm | Narrowest and widest −3 dB focal width through the brain peak in the plane perpendicular to the transducer axis, measured every 5°; equal for a round focus |
    | `focal_6dB_axial_mm`, `focal_6dB_lateral_min_mm`, `focal_6dB_lateral_max_mm` | mm | As the `focal_fwhm_*` widths, at the −6 dB level (IPA ≥ 25 % of peak, equivalent to pressure ≥ 50 % of peak). With them, the table holds the −3 dB and −6 dB axial lengths and lateral widths that the [ITRUSST reporting consensus](https://doi.org/10.1016/j.brs.2024.04.013) asks for |
    | `MI_global` | none | Maximum mechanical index over the whole grid, skull and skin included (layered and phantom runs; the free-water MI of water runs is `MI`) |
    | `Ipa_nearmax_brain/skull/skin`, `P_nearmax_brain/skull/skin`, `MI_nearmax_brain/skull/skin` | W/cm², Pa, none | Near-maximum: lowest IPA, peak pressure, or MI within the hottest `analysis.near_max_mm3` (default 1 mm³) of the tissue. Not set by a single voxel and independent of the grid extent. NaN on 2-D grids |
    | `Ipa_mean_brain/skull/skin`, `P_mean_brain/skull/skin`, `MI_mean_brain/skull/skin` | W/cm², Pa, none | Mean over the tissue voxels in the simulated volume\* |
    | `Ipa_mean_global`, `P_mean_global`, `MI_mean_global` | W/cm², Pa, none | Mean over the whole simulated volume\* |

    \* Means cover only the part of a tissue inside the simulation grid, which the crop to the head, `headmodel.brain_margin_mm`, and a partial FOV decide. They are not comparable between runs with different grids; the near-maximum is.

??? note "Air-cavity columns (with `headmodel.air_cavities`)"
    Written for layered simulations when the [air-cavity check](doc_head-model.md#air-cavity-check) is on.

    | Column | Unit | Description |
    |---|---|---|
    | `aircav_n_vox` | voxels | Internal air-cavity voxels on the simulation grid |
    | `Psptp_aircav` | Pa | Spatial peak temporal peak pressure inside the cavities |
    | `aircav_rel_db` | dB | `Psptp_aircav` relative to `Psptp_brain` |
    | `aircav_beam_frac_max` | 0–1 | Largest share of the −6 dB beam cross-section inside the cavities at any depth between the exit plane and the focus |
    | `aircav_beam_frac_depth_mm` | mm | Depth of that share from the exit plane |
    | `aircav_beam_frac_vol` | 0–1 | Share of the prefocal −6 dB beam volume inside the cavities |
    | `aircav_flag` | 0/1 | 1 when `aircav_rel_db` exceeds `warn_db` or `aircav_beam_frac_max` exceeds `warn_beam_fraction` |
    | `aircav_modelled` | 0/1 | 1 when the air was simulated as a pressure-release region (`headmodel.air_cavities.model: pressure_off`); the flag is then 0 |

### Thermal Metrics

Thermal columns are only written when heating simulations are run. Temperature is simulated over the full sonication protocol (on/off cycles) with the [Pennes bioheat equation](https://doi.org/10.1152/jappl.1948.1.2.93). All values are spatial maxima within the respective tissue.

??? note "Global thermal columns"
    | Column | Unit | Description |
    |---|---|---|
    | `maxT` | °C | Global maximum temperature reached at any point during sonication |
    | `endT` | °C | Global maximum temperature at the end of the simulated protocol (after the last pulse train and `timing.post_ptri_dur`) |
    | `maxCEM43` | min | Global maximum CEM43 (k-Wave form) over the full protocol |
    | `maxCEM43end` | min | Global maximum CEM43 (k-Wave form) at the end of the simulated protocol (after the last pulse train and `timing.post_ptri_dur`) |
    | `maxCEM43iso` | min | Global maximum CEM43 (ISO form) over the full protocol |
    | `riseT37` | °C | Global maximum temperature rise above 37 °C (`maxT` − 37) |
    | `riseT37_mean_global`, `CEM43_mean_global` | °C, min | Mean rise above 37 °C and mean CEM43 (k-Wave form) over the simulated volume\* (see the tissue-specific note) |
    | `maxCEM43isoend` | min | Global maximum CEM43 (ISO form) at the end of the simulated protocol (after the last pulse train and `timing.post_ptri_dur`) |

??? note "Tissue-specific thermal columns"
    | Column | Unit | Description |
    |---|---|---|
    | `maxT_brain/skull/skin` | °C | Maximum temperature in each tissue during sonication. ITRUSST limit: 39 °C |
    | `endT_brain/skull/skin` | °C | Maximum temperature in each tissue at the end of the simulated protocol (after the last pulse train and `timing.post_ptri_dur`) |
    | `riseT_brain/skull/skin` | °C | Maximum temperature rise above baseline (maxT − baseline). ITRUSST limit: 2 °C |
    | `riseT37_brain/skull/skin` | °C | Maximum temperature rise above 37 °C. ITRUSST limit: 2 °C |
    | `rise_endT_brain/skull/skin` | °C | Temperature rise above baseline at the end of the simulated protocol (after the last pulse train and `timing.post_ptri_dur`) |
    | `CEM43_brain/skull/skin` | min | Maximum CEM43 (k-Wave form) in each tissue. ITRUSST limits: brain 2 min, skull 16 min, skin 21 min |
    | `CEM43_end_brain/skull/skin` | min | CEM43 (k-Wave form) in each tissue at the end of the simulated protocol (after the last pulse train and `timing.post_ptri_dur`) |
    | `CEM43iso_brain/skull/skin` | min | Maximum CEM43 (ISO form) in each tissue |
    | `CEM43iso_end_brain/skull/skin` | min | CEM43 (ISO form) in each tissue at the end of the simulated protocol (after the last pulse train and `timing.post_ptri_dur`) |
    | `riseT_nearmax_brain/skull/skin` | °C | Near-maximum temperature rise above the tissue's baseline: lowest rise within the hottest `analysis.near_max_mm3` of the tissue |
    | `riseT_mean_brain/skull/skin` | °C | Mean temperature rise above the tissue's baseline over the tissue voxels in the simulated volume\* |
    | `CEM43_nearmax_brain/skull/skin`, `CEM43_mean_brain/skull/skin` | min | Near-maximum and mean\* CEM43 (k-Wave form) in each tissue |

    \* As for the acoustic means. Outside a partial thermal FOV the maps hold the baseline (rise 0, CEM43 0), which lowers thermal means further.

Both [CEM43](doc_glossary.md#cem43) formulations are always computed; see [Thermal simulations](doc_simulations-thermal.md) for the formulas. The HTML report shows the one selected by `parameters.thermal.cem43_iso`.

### Non-Significant Risk Limits

The HTML report flags each metric against the ITRUSST consensus non-significant risk limits for transcranial ultrasound ([Aubry et al., 2025](https://doi.org/10.1016/j.brs.2025.10.007), Brain Stimulation):

| Metric | Limit |
|---|---|
| MI transcranial | 1.9 |
| MI (free water) | 1.9 |
| Temperature rise (a) | 2 °C |
| Maximum temperature (b) | 39 °C |
| CEM43 (brain) (c) | 2 min |
| CEM43 (skull) (c) | 16 min |
| CEM43 (skin) (c) | 21 min |
| Cranial thermal index (d) | exposure time per TIC level: 80 min (1.5–2.0], 40 min (2.0–2.5], 10 min (2.5–3.0], 160 s (3.0–4.0], 40 s (4.0–5.0], 10 s (5.0–6.0] |

For thermal estimates, non-significant risk can be characterised by a, b, c, or d. The report compares `TIC` with `TIC_limit`, the highest TIC whose exposure time covers the protocol. These limits are for quick reference. Always check the original reference and possible consensus updates. PRESTUS does not make independent recommendations.
