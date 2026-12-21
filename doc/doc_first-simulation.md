# First Simulation

This page takes you from a fresh installation to a finished simulation and its outputs. It starts in free water (no MRI, no [SimNIBS](https://simnibs.github.io/simnibs/build/html/index.html), a few minutes on a CPU) and then points to what changes for a head simulation.

On this page:

- [1. Run a Free-Water Simulation](#1-run-a-free-water-simulation): a complete run in MATLAB and the files it writes.
- [2. Use a Transducer From the Library](#2-use-a-transducer-from-the-library): naming a device instead of typing its geometry and drive.
- [3. Set Up a Head Simulation](#3-set-up-a-head-simulation): the inputs and settings a head simulation adds.
- [4. Next Steps](#4-next-steps): where to go for study configs, the Nexus, and larger studies.

!!! note "At a glance"
    - **When you need it:** After installing, to run PRESTUS for the first time.
    - **Before you start:** PRESTUS and its [MATLAB](https://www.mathworks.com/products/matlab.html) dependencies installed ([Installation](doc_installation.md)); SimNIBS only from step 3 on.

If terms such as *[exit plane](doc_glossary.md#exit-plane)*, *[I<sub>SPPA</sub>](doc_glossary.md#isppa)*, or *[free-water baseline](doc_glossary.md#free-water-baseline)* are new to you, keep the [glossary](doc_glossary.md) open alongside.

If you prefer forms to code, the [PRESTUS Nexus](doc_nexus.md) builds the same config from a T1 and the defaults, and runs it. The steps below show what the Nexus writes for you. For step 1, *Start from ▸ Free-water demo* on the Nexus QuickStart tab opens a free-water study with these settings plus a thermal simulation and live view.

## 1. Run a Free-Water Simulation

Free water needs no images: the transducer sits in a homogeneous water grid. The settings below are the ones the pipeline test `tests/test_integration_water.m` runs (a single-element 250 kHz bowl on a small 1 mm grid).

```matlab
prestus_setup(Check=false);                   % PRESTUS on the path (in the PRESTUS folder)

out = fullfile(tempdir, 'prestus_first');  mkdir(out);

parameters = load_parameters();               % toolbox defaults only
parameters.subject_id = 1;
parameters.platform   = 'matlab';             % run in this MATLAB session
parameters.path.sim   = out;                  % outputs
parameters.path.anat  = out;                  % not used in water, but must be set
parameters.path.seg   = out;

parameters.simulation.medium    = 'water';
parameters.simulation.code_type = 'matlab_cpu';   % 'matlab_gpu' with a GPU

parameters.grid.resolution_mm = 1.0;          % coarse grid for speed
parameters.grid.default_dims  = [72, 72, 128];
parameters.modules.run_posthoc_water_sims = 0;

% single-element annular bowl, driven at elem_p_amp (no ISPPA scaling)
parameters.transducer.type = 'annular';
parameters.transducer.freq_hz = 250e3;
parameters.transducer.annular.elem_n          = 1;
parameters.transducer.annular.elem_id_mm      = 0;
parameters.transducer.annular.elem_od_mm      = 32.0;
parameters.transducer.annular.curv_radius_mm  = 63.2;
parameters.transducer.annular.dist_geom_ep_mm = 52.38;
parameters.transducer.annular.elem_p_amp      = 91590;
parameters.transducer.annular.elem_phase_deg  = 0;
parameters.transducer.target_isppa_wcm2       = [];

% in free water PRESTUS centres the bowl itself, beam along z; the distance
% between these two points sets the focal distance (grid voxels): here the
% geometric focus, curv_radius_mm (63 voxels at 1 mm) from the bowl apex
parameters.transducer.trans_pos = [36, 36, 5];
parameters.transducer.focus_pos = [36, 36, 68];

prestus_pipeline_start(parameters);
```

The run takes a few minutes on a CPU. When it finishes, `out/sub-001/` holds the results:

- `sub-001_water.csv`: the metrics table (I<sub>SPPA</sub>, focal distance, focal volume, …);
- `sub-001_water_report.html`: the HTML report with the ITRUSST non-significant-risk assessment and figures;
- `nii/`, `img/`, `log/`, and `cache/`: maps, figures, the run log, and intermediate files.

[Reading your results](doc_results.md) explains what to check first; [Outputs](doc_outputs.md) lists every file and column.

## 2. Use a Transducer From the Library

Real studies rarely type in element geometry and drive. PRESTUS ships an equipment and calibration library: name the transducer and its driving system, set the focal depth and the free-water intensity you want, and PRESTUS fills in geometry, phases, and drive. The library is resolved when the config is loaded, so put these keys in a [YAML](https://yaml.org/) file rather than setting them in MATLAB afterwards:

```yaml
# config_first.yaml
transducer:
  serial: CTX_500_026            # an entry in config/equipment
  combo:
    ds_serial: SC_203_035        # selects its calibration entry for this driving system
  focal_distance_ep: 50          # focal depth setting, mm from the exit plane
  target_isppa_wcm2: 30          # report results at 30 W/cm² free-water ISPPA
```

```matlab
parameters = load_parameters('config_first.yaml', pwd);
% ... then the same subject, path, simulation and grid settings as in step 1
%     (without the transducer geometry lines), and prestus_pipeline_start(parameters)
```

With a target I<sub>SPPA</sub> set, PRESTUS also runs a short free-water baseline and scales the field to that intensity ([I<sub>SPPA</sub> targeting](doc_simulations-acoustic.md#isppa-targeting)). The available devices, how the library works, and how to calibrate your own are described in [Transducer Library](doc_transducer_library.md).

## 3. Set Up a Head Simulation

A head (`layered`) simulation adds an MRI, a SimNIBS segmentation, and a target. Compared to step 2 you need:

| What | Where it is set | See |
|---|---|---|
| T1 (optionally T2/UTE) per subject | `path.anat`, `path.t1_pattern`, `path.t2_pattern` | [Configuring a study](doc_configuration.md) |
| SimNIBS installation and segmentation folder | `startup.simnibs_bin_path`, `path.seg` | [Installation](doc_installation.md#install-simnibs) |
| Medium | `simulation.medium: layered` | [Medium Setup](doc_medium.md) |
| Transducer position and target | `transducer.trans_pos`/`focus_pos`, or a `placement.mode` | [Placement](doc_placement.md) |
| Sonication protocol (for heating) | `timing.*`, `modules.run_heating_sims: 1` | [Thermal](doc_simulations-thermal.md) |

On the first run PRESTUS runs SimNIBS `charm` (this takes an hour or more); later runs reuse the segmentation unless `io.overwrite_simnibs` is set. To segment first and simulate later, set `modules.segmentation_only: 1`. Head simulations are much larger than step 1: use a GPU (`simulation.code_type: cpp_gpu`, recommended once the [C++ binaries](doc_installation.md#k-wave-c-binaries) are installed, or `matlab_gpu`, see [k-Wave](doc_kwave.md)) or a cluster ([HPC](doc_hpc.md)). Thermal simulations are off by default (`modules.run_heating_sims: 0`); switch them on once the acoustic result looks right.

## 4. Next Steps

- Keep your settings in a project folder and a study config: [Configuring a study](doc_configuration.md).
- Prefer forms to YAML: [PRESTUS Nexus](doc_nexus.md).
- Use subject-specific skull properties from a UTE scan: [pseudo-CT](doc_pseudoCT.md).
- Re-run only part of the pipeline: [Pipeline Modules](doc_modules.md).
- Many subjects or conditions: [Group analysis](doc_group_study-setup.md#study-setup).
- Sweeps over intensities, several transducers, sequences, or tissue-property uncertainty: [Advanced modes](doc_advanced.md).

## Demos and Examples

- A simplified 2D benchmarking example: [PRESTUS_2D_demo](https://github.com/jkosciessa/PRESTUS_2D_demo) (runs on a local CPU).
- A 3D demo on SimNIBS' Ernie head as a [DataLad dataset](https://gin.g-node.org/PRESTUS/sim_ernie/). It was made with an earlier PRESTUS version, but shows one way to organise data.
- `examples/` in the toolbox holds runnable scripts (calibration, Localite, pseudo-CT, uncertainty); see `examples/README.md`.
