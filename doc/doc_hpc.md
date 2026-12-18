# Running on a Cluster (HPC)

A head simulation takes minutes to hours on a GPU, and a study runs many of them (subjects, targets, settings). The most efficient way to use PRESTUS is to run these simulations as parallel cluster jobs.

On this page:

- [Where a Run Executes](#where-a-run-executes): what each `platform` value does, and where job logs go.
- [Job Resources](#job-resources): wall time, memory, the other `hpc.*` keys, and the [load-aware core count](#load-aware-core-count).
- [GPU Support](#gpu-support): requesting GPUs and partitions.
- [Post-Job Resource Report](#post-job-resource-report): what a finished SLURM job used.
- [Why a Job Failed](#why-a-job-failed): checks before submission, and one table of every job's outcome.

!!! note "At a glance"
    - **When you need it:** For head simulations without a local GPU, and whenever you run many simulations.
    - **Before you start:** Access to a cluster with [SLURM](https://slurm.schedmd.com/) or PBS/qsub, and PRESTUS and its dependencies installed there.

PRESTUS submits cluster jobs itself. You call the same `prestus_pipeline_start(parameters)` as for a local run, and `platform` decides where it runs:

```yaml
platform: slurm          # auto | matlab | slurm | qsub
hpc:
  timelimit: '04:00:00'
  memorylimit: 20        # GB
```

Many subjects or conditions are submitted together from a [study manifest](doc_group_study-setup.md#study-setup) with `prestus_study_start`. The [PRESTUS Nexus](doc_nexus.md) can submit to a cluster, also over SSH from a laptop, and follows the jobs and their logs.

On the Donders cluster, see [Donders HPC](doc_hpc_donders.md) for interactive sessions and your own job scripts.

**Recommended: the C++ k-Wave codes, on CPU and GPU.** Set `simulation.code_type: cpp_cpu` for CPU jobs and `cpp_gpu` for GPU jobs. They run several times faster than `matlab_cpu` and `matlab_gpu` on the same hardware, so jobs hold their nodes and GPUs for less time, and they keep peak memory low. They need the k-Wave binaries ([k-Wave](doc_kwave.md#solver-implementations-code_type)) and node-local disk for their input and output files ([Node-local scratch](#node-local-scratch)).

## Where a Run Executes

| `platform` | Effect |
|---|---|
| `auto` (default) | SLURM if `sbatch` is on the PATH, else qsub if `qsub` is; **an error if neither is found**. Set `matlab` on a workstation |
| `matlab` | Run in the current [MATLAB](https://www.mathworks.com/products/matlab.html) session (recommended for debugging) |
| `slurm` | Submit a SLURM job (`sbatch`) |
| `qsub` | Submit a PBS/Torque job (`qsub`) |

Job logs go to `log_hpc/` in the subject's output folder (`sub-XXX_slurm_output_<id>.log`; `sub-XXX_qsub_output_<id>.log` for qsub). MATLAB returns as soon as the job is submitted, unless `hpc.wait_for_job` is set. A small dependent job then writes a [resource report](#post-job-resource-report).

Some modes split one run into several chained jobs that pass results through caches: async multi-transducer runs, multi-intensity sweeps, and uncertainty runs ([How PRESTUS works](doc_architecture.md#run-execution-and-chained-jobs)). Post-hoc free-water simulations (`modules.run_posthoc_water_sims`) are submitted as separate jobs.

To submit, PRESTUS saves the parameters to a temporary file, writes a small launcher that adds the PRESTUS paths and calls `prestus_pipeline`, and submits it.

## Job Resources

Each job requests 4 hours of wall time (`hpc.timelimit`) and 20 GB of memory (`hpc.memorylimit`); post-hoc free-water jobs request 5 hours and 40 GB. Raise these for fine grids or heating runs. GPU type, partition, and reservation are described under [GPU support](#gpu-support), node-local disk under [Node-local scratch](#node-local-scratch), and `hpc.name: 'snellius'` selects the [Snellius](https://www.surf.nl/en/services/compute/snellius-the-national-supercomputer) presets. All `hpc` keys, with their defaults, are listed under [HPC parameters](doc_parameters_run.md#high-performance-computing-hpc).

### Node-local scratch

The C++ k-Wave codes (`cpp_cpu`, `cpp_gpu`) write an input and an output `.h5` file per simulation, often 5–15 GB together. Inside a job they go to `$TMPDIR` when the scheduler sets it, else to `<output>/cache/`. To reserve node-local disk for them and choose where they go, set `hpc.tmp_gb`:

```yaml
hpc:
  tmp_gb: 50          # adds '#SBATCH --tmp=50G' to the job script; 0 = off (default)
  scratch_dir: auto   # or a path, e.g. '/scratch/${USER}/${SLURM_JOB_NAME}' (created if missing)
```

With `scratch_dir: auto`, PRESTUS takes the first existing folder of `$PRESTUS_SCRATCH`, `$SLURM_TMPDIR`, `/scratch/$USER/$SLURM_JOB_NAME`, and `/scratch/$USER/$SLURM_JOB_ID`. If none exists but `/scratch/$USER` does, it creates `/scratch/$USER/$SLURM_JOB_NAME` and removes it again at the end if it is empty. The last fallback is `$TMPDIR`. On a cluster whose scratch is not under `/scratch`, set `PRESTUS_SCRATCH_BASE` before MATLAB starts. The job log names the folder in a `Node-local scratch:` line, with the free space.

PRESTUS works in `prestus_<jobid>/sub-NNN<affix>/` inside that folder and removes it when the run ends or fails, including `.h5` files a failed k-Wave run left behind. A job killed by the scheduler leaves the folder to the cluster's own cleanup. `cache/` always stays in the output folder, because later stages and runs read it.

If no node can provide `--tmp=<tmp_gb>G`, the job stays pending: lower `hpc.tmp_gb` or set it to `0`.

### Load-Aware Core Count

A CPU-solver job (`cpp_cpu`, `matlab_cpu`) requests 8 cores unless `hpc.cores` says otherwise. More cores finish sooner (16 cores about 1.35 to 1.55 times faster than 8), but SLURM starts a job only once a node has all its cores free, so on a busy cluster a smaller request can start hours earlier. With `hpc.cores: 'auto'` (SLURM only, opt-in), PRESTUS picks the count for each job when it submits it:

```yaml
hpc:
  cores: auto
```

It takes the fastest of 16, 8, 4, 2, and 1 cores that can start now: a node must have that many idle cores and the job's memory unallocated, and the job must stay within your per-user cluster limits. Above 8 cores it may use at most half of those limits, so a large batch leaves room for your other work. Your own pending jobs count as already placed, so the jobs of a batch spread over the free nodes and fall back to fewer cores as the cluster fills. When no count can start now, the job requests 8 cores and waits in the queue as usual. GPU jobs keep the cluster default.

The wall time follows the choice. When the [Nexus](doc_nexus.md) submits, it passes its predicted job time for each core count (`hpc.auto_predicted_s`), and the wall time becomes 1.5 times the prediction (`hpc.auto_walltime_buffer`), at least 30 minutes (`hpc.auto_walltime_floor`). Without a prediction, `hpc.timelimit` applies, raised in proportion when fewer than 8 cores are chosen. The submission prints the decision with every candidate, and the run record keeps it (`cores_auto` in `run_stats.jsonl`).

The check is a snapshot: jobs submitted by others a minute later can take the cores. A pending job keeps its core count.

??? developer "How the load is read"
    `hpc_auto_cores` (called by `hpc_submit_job`) reads the partition with `sinfo` (idle cores, `Memory - AllocMem` per node in state idle or mixed), the per-user caps (`MaxTRESPerUser` cpu and mem) of your default QoS and the partition QoS with `sacctmgr` and `scontrol`, and your running and pending jobs with `squeue`; the decision is `hpc_auto_cores_decide`, a pure function. Run time per core count comes from the load model's CPU thread fit (`ns_serial + ns_parallel / cores` in `nexus/prestus_nexus/throughput.yaml`). `sbatch --test-only` is not used: on the Donders cluster (Slurm 22.05) its predicted start times were wrong in both directions. If a query or the fit fails, the job gets the fixed 8 cores and one line says why.

All keys are listed in [Parameters](doc_parameters_run.md#high-performance-computing-hpc). Which simulations need a GPU and which settings are fastest is described in [k-Wave](doc_kwave.md). Predicted run time and memory, and the time and memory earlier runs needed, are on [Run time and resources](doc_run-time.md).

## GPU Support

TUS simulations are accelerated by GPUs, but requesting GPUs can lead to longer wait times (on the Donders cluster, the concurrent GPU limit per user is 4). To reduce wait times, run acoustic simulations first (to confirm targeting; they need less RAM) and then run thermal simulations with the final protocol. Avoid blanket simulations (e.g. circling through all participants with all permutations), especially for thermal simulations.

A job requests a GPU when a solver it runs computes on one:
- k-Wave with `simulation.code_type` `matlab_gpu` or `cpp_gpu`, for the acoustic stage, k-Wave heating, or time reversal;
- jwave, unless `jwave.use_gpu` is `false`;
- BabelBrain, unless `babelbrain.computing_backend` is `cpu`;
- heuristic placement (`placement.mode: 'heuristic'`), on any `simulation.code_type`.

An acoustic solver runs only in a job that sets up the source, simulates, or runs the post-hoc free-water simulation (`modules.run_source_setup`, `run_acoustic_sims`, `run_posthoc_water_sims`). Jobs that do none of these, such as the preprocessing and combine jobs of a multi-transducer run, request no GPU.

`hpc.partition` overrides the partition of every job. `hpc.gpu` sets the GPU type of the jobs that request a GPU.

PRESTUS is a MATLAB toolbox and only supports *Nvidia GPUs*. On the Donders cluster (Nvidia driver 580), MATLAB R2024a and R2024b cannot open partitioned (MIG) GPUs (`gpuDevice` fails with an NVML error; a MathWorks bug, fixed in R2025a), and R2026b cannot use any GPU because it needs a newer driver. R2021a to R2023b and R2025a to R2026a work on partitioned GPUs. Submitted SLURM jobs therefore load `matlab/R2023b`, whichever MATLAB version submits them (`MATLAB/2024b` with `hpc.name: 'snellius'`). PBS jobs load `matlab/R2022b`, because the PBS nodes support CUDA 11.2 only.

`hpc.gpu` requests a specific GPU type and is usually not needed. On the Donders cluster, set `hpc.partition: 'gpu40g'` (GPUs with more than 40 GB vRAM) for most thermal simulations; `hpc.reservation` selects a reserved queue, if you have one. See [HPC parameters](doc_parameters_run.md#high-performance-computing-hpc).

How long a run takes on each GPU type, and how much GPU memory it needs, is on [Run time and resources](doc_run-time.md), with a calculator and the times of this project's earlier runs.

## Post-Job Resource Report

After a SLURM job finishes, `hpc_job_report` writes `log_hpc/sub-XXX_job<ID>_report.txt` with wall time, CPU/GPU allocation, peak memory, a CO₂e estimate and, where billing rates are known, the cost. The report runs from `hpc_wait_for_completion` when `hpc.wait_for_job` is set, and otherwise as a small dependent job. `memory_efficiency` and the `--mem` suggestion use `peak_mem_gb`.

??? note "Where the peak memory comes from"
    Peak memory comes from two sources:

    - `max_rss_gb`: SLURM's `sacct MaxRSS`, the maximum over job steps. SLURM samples it (every 30 s by default), so it can miss short spikes.
    - The job logs: on Linux, BabelBrain runs print memory lines to the console. MATLAB writes `[memory]` lines (from `log_memory_usage`) before and after the BabelBrain launch. The BabelBrain Python process writes `[memory_bb]` lines whenever its peak grows by 0.5 GB or more, plus one at exit. The report reads these lines from the pipeline log (`io.log_file`, fixed at submission) and from `log_hpc/<subj>_slurm_output_<ID>.log`:
        - `log_cgroup_peak_gb`: peak usage of the job's memory cgroup (MATLAB plus BabelBrain). This is the figure the out-of-memory killer acts on, and it includes page cache.
        - `bb_peak_gb` and `matlab_peak_gb`: the peak resident memory of each process.

    `peak_mem_gb` is the larger of `log_cgroup_peak_gb` and `max_rss_gb`, and `peak_mem_source` names the source it came from. Both are lower bounds: the log lines stop at BabelBrain exit, so a later stage can go above them.

    For local runs, each BabelBrain run also prints one summary line to the pipeline log, e.g.
    `[memory_summary] BabelBrain: BabelBrain peak=7.2 GB | MATLAB peak=3.1 GB | cgroup peak=10.5 GB, limit=64.0 GB`.

??? note "How the CO₂e estimate is computed"
    The estimate follows [Green Algorithms](https://doi.org/10.1002/advs.202100707), with the same model and constants as the Nexus [prediction](doc_run-time.md#energy-and-co2): energy = PUE (1.67) × wall time × (GPUs × GPU power + cores × 12 W + peak memory × 0.37 W per GB), and CO₂e = energy × 270 g per kWh. Each GPU counts with its rated power for the whole job (`gpu_power_w`; for example 250 W for an A100 PCIe 40GB). The report identifies the GPU (`gpu_model`) from the SLURM allocation, else from the GPU name in the job log, else from `hpc.gpu`; an unidentified GPU counts as 300 W. Passing `tdp_per_gpu_w` in `carbon_params` replaces the rated power, and other `carbon_params` fields replace the other constants for another site.

## Why a Job Failed

Before a job is submitted, `prestus_pipeline_start` checks the tools the enabled stages need and the settings that only a late stage reads, so that a run with an invalid value stops in seconds instead of after its acoustic simulation. The settings check stops with `prestus:invalidRunSettings` and lists every problem:

- **Thermal timing:** with `modules.run_heating_sims`, the pulse protocol (`timing.*`) must divide into whole time steps.
- **ISPPA baseline:** a `transducer.target_isppa_wcm2` with `modules.run_water_baseline: 0` and no calibration ISPPA cannot be met; set `run_water_baseline: auto`.
- **Output folder:** it must be writable; less than 1 GB free stops the run, and less than 10 GB free warns.

After jobs have run, `hpc_job_triage` reads the scheduler state and each job's SLURM logs, and gives every job one class with its cause: `ok`, `running`, `pending`, `dependency` (waits on a failed job and will never start), `timeout`, `out_of_memory`, `gpu_error`, `matlab_error` (message and the function and line it came from), `python_error`, `node_fail`, `cancelled`, or `failed`.

```matlab
T = hpc_job_triage('/project/<id>/data/tussim/<study>', Recursive=true);   % every log_hpc folder below
T = hpc_job_triage(log_dir, Since="2026-11-20", CsvFile="triage.csv");      % one folder, recent jobs
T = hpc_job_triage([56447388 56447390]);                                    % job IDs
```

It prints one line per job that needs attention and a count per class. For `timeout` and `out_of_memory`, raise `hpc.timelimit` or `hpc.memorylimit` (the [post-job report](#post-job-resource-report) shows what a similar job used). A `dependency` job never starts: cancel it, fix the job it waits on, and resubmit both. Run it where `sacct` is available (a cluster node); elsewhere the class comes from the logs alone.
