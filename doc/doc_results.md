# Reading Your Results

![Pipeline steps; this page belongs to 7 Outputs](assets/figures/fig_stage-strip-outputs_diagram.svg){ .stage-strip }

A finished run leaves a folder of files. Before you use its numbers, check that the run simulated the placement and intensity you intended, and compare its exposure with the safety reference levels. This page lists the files to open first, the checks in order, and how to read the safety summary; every file and column is described in [Outputs & Reports](doc_outputs.md), and terms in the [Glossary](doc_glossary.md).

On this page:

- [Files to Open First](#files-to-open-first): the report, placement report, metrics table, and maps to open first.
- [Checks Before Using Results](#checks-before-using-results): placement, intensity, safety reference levels, and unusual results.
- [Uncertainty of the Estimate](#uncertainty-of-the-estimate): how to see how much results depend on tissue properties.
- [Methods Text](#methods-text): the methods paragraph the report writes for you.

!!! note "At a glance"
    - **When you need it:** After every run, before you use or report its numbers.
    - **Before you start:** A finished run and its output folder (`<path.sim>/sub-XXX/`).

## Files to Open First

Results are in `<path.sim>/sub-XXX/`. Open these first:

| File | What it is |
|---|---|
| `sub-XXX_<medium>_report<affix>.html` | The simulation report: safety summary, key numbers, figures, and the run log. Start here. |
| `sub-XXX_placement_<mode><affix>.html` | The placement report: where the transducer and the target ended up, drawn on the T1 (head simulations). |
| `sub-XXX_<medium><affix>.csv` | All metrics in one table, for your own analysis. |
| `nii/` | 3D maps (intensity, pressure, MI, temperature) in the participant's T1 space and in MNI space, to view in any [NIfTI](https://nifti.nimh.nih.gov/) viewer. |

`<medium>` is `water` or `layered`, and `<affix>` is your `io.output_affix` (empty by default).

## Checks Before Using Results

### 1. Placement and Focus

Open the placement report and the report's figures:

- **The transducer sits on the scalp**, not inside the head or far from it, and points at the target.
- **The focus lies at the target.** The report's intensity overlay should show the hot spot in the target region. In the table, compare `real_focal_distance_mm` (where the peak actually is) with your [focal depth setting](doc_glossary.md#focal-depth-setting), and `Ipa_target` (intensity at the target) with `Isppa_brain` (the peak in the brain). A peak far from the target means the placement or the focal depth setting needs a second look.
- **The configuration summary** in the report lists the transducer, focal depth, target intensity, and medium that were used. Check that they are the ones you intended.

For many runs, the targeting analysis (`sub-XXX_<medium><affix>_targeting.csv`) measures the distance between the simulated and the planned focus ([Targeting accuracy](doc_group.md#targeting-accuracy)).

### 2. Intensity in the Brain

- `transducer.target_isppa_wcm2` is the **free-water** intensity (30 W/cm² by default). The intensity **in the brain** (`Isppa_brain`, `Ipa_target`) is lower, mostly because the skull reflects and absorbs ultrasound. How much lower depends on the person, the skull thickness, and the angle of incidence.
- If the run log shows `prestus:isppa:largeScale`, the field was scaled by more than 4× (or less than 0.25×) from the simulated drive. The result is then an extrapolation; check that it is still realistic for your device.

### 3. ITRUSST Non-Significant Risk Assessment

The [ITRUSST](https://itrusst.org/) consensus ([Aubry et al., 2025](https://doi.org/10.1016/j.brs.2025.10.007), Table 1) lists alternative criteria for non-significant risk (NSR): mechanically, MI **or** MItc at most 1.9; thermally, **any one** of temperature rise, absolute temperature, thermal dose, or thermal index for the exposure time. A study chooses one criterion per category before the run, in `report.nsr_mechanical` (default `MI_tc`) and `report.nsr_thermal` (default `CEM43`) ([Report parameters](doc_parameters_run.md#report-report)). Choosing after seeing the values would be like choosing the analysis after seeing the data.

The **verdict banner** below the report header gives one result per category (*Met*, *Above*, or *N/A*), using the configured criteria only. The **ITRUSST Non-Significant Risk Assessment** section shows the cards of these criteria. Tick boxes reveal the other thermal criteria, marked *inspection only*; ticking them does not change the verdict. If the configured thermal criterion is above its level while another criterion is met, the banner says so.

| Criterion | Key | Cards | Level |
|---|---|---|---|
| MI, transcranial (default) | `MI_tc` | `MI_tc` (intracranial tissue) | 1.9 |
| MI in free water | `MI` | `MI` | 1.9 |
| Temperature rise | `riseT` | `riseT_*` (above `thermal.temp_0`) | 2 °C |
| Absolute temperature | `maxT` | `riseT37_*` (rise above 37 °C) | 2 °C, i.e. 39 °C assuming a 37 °C baseline |
| Thermal dose (default) | `CEM43` | `CEM43_*` | brain 2, skull 16, skin 21 min |
| Thermal index × exposure time | `TI` | `TIC` | highest TIC allowed for the exposure time |

All temperatures are shown as rises. Each card's border shows how close the value is to its level; *near level* and *above level* are also written on the card:

| Border | Meaning |
|---|---|
| Green | below 50 % of the level |
| Amber | 50–100 % of the level (*near level*) |
| Red | above the level (*above level*) |
| Grey | not computed for this run (e.g. no thermal simulation, or a metric that does not apply to this medium) |

*Above* does **not** by itself mean the protocol is unsafe: the verdict then says *inspect* rather than *fail*, and the consensus states that its levels are not safety limits per se. PRESTUS reports the comparison; it makes no safety recommendation of its own.

**Other exposure metrics** (MI definitions not applied, MI in brain, I<sub>SPPA</sub> per tissue) follow as bar rows in groups with tick boxes; `report.other_metrics` sets which groups are shown when the report opens. A bar runs against the metric's ITRUSST level (tick mark) where it has one, else against the highest value in its group. They never enter the verdict.

Thermal metrics only appear when a thermal simulation ran (`modules.run_heating_sims: 1`, with a sonication protocol in `timing.*`). The report shows the [CEM43](doc_glossary.md#cem43) form selected by `thermal.cem43_iso` ([Thermal](doc_simulations-thermal.md#thermal-dose-cem43-calculation)).

### 4. Unusual Results

| What you see | What it may mean |
|---|---|
| The highest intensity is in the skin or skull rather than the brain | Expected to some degree near the transducer; a hot spot at the scalp can also mean poor contact or a transducer placed into the head. Check the placement report. |
| The focus is much shallower or deeper than the setting | Strong skull refraction, or a target depth outside the transducer's range (`min_foc`–`max_foc` of the device). |
| Warnings about points per wavelength (PPW) in the log | The grid is too coarse for the frequency; results near the focus may be inaccurate ([Spatial and temporal sampling](doc_simulations-acoustic.md#spatial-and-temporal-sampling)). |
| `load_transducer_from_library:uncalibratedAmplitude` in the log | The transducer's drive at this depth was not checked in k-Wave; absolute intensities carry that uncertainty ([Free-water k-Wave drive calibration](doc_calibration_hydrophone-profiles.md#free-water-k-wave-drive-calibration)). |

More known messages and their fixes are in [Troubleshooting](doc_troubleshooting.md).

## Uncertainty of the Estimate

Simulated intensities and temperatures depend on assumed tissue properties, which are uncertain, especially for the skull. To see how much your results could change, run the [uncertainty mode](doc_uncertainty.md) (default tissue properties and the ITRUSST bounds that maximise and minimise heating and intensity), or use subject-specific skull properties from a [pseudo-CT](doc_pseudoCT.md).

## Methods Text

The report contains an automatically written methods paragraph (with references) describing the software, transducer, grid, tissue properties, protocol, and resulting exposure. Copy it with *Copy methods text*, and check it against your study before using it in a manuscript.
