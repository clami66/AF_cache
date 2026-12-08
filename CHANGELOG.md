# Changelog

## 2.0.0

The AF2 step is about 4x faster on the same GPUs: on 5050 protein pairs (A100) the AF2 predictions
took 27.9 GPU-hours, against 112.8 with version 1.0.

### Faster AF2
- Fused GPU kernels from [colabfold-kernels](https://github.com/mirditalab/colabfold-kernels) for
  AlphaFold2-Multimer, on by default (`af2_fast_kernels = 'auto'`). 2.2-3.7x faster per prediction on
  A100, H200 and RTX A6000, with the same ipTM within noise.
- New software stack: Python 3.12, JAX 0.12.1, NumPy 2. JAX 0.12.1 alone is 1.4-1.7x faster than
  JAX 0.4.26 for AF2.
- AF2 jobs are binned by target length and the MSA is padded to the depth each job needs
  (`af2_bin_width`, `af2_max_binned_length`, `af2_max_job_hours`, `af2_fixed_msa_depth`).
- Optional JAX compile cache shared between jobs (`af2_jax_compile_cache_dir`) and matmul precision
  setting (`af2_matmul_precision`; the default is fastest).

### Installation
- New AF2 container, `ghcr.io/clami66/af_cache:2.0.0`, built from `environments/af2.yaml` by GitHub
  Actions for x86-64 and ARM64 (e.g. Grace-Hopper). Only an NVIDIA driver is needed on the host.
- `environments/af2.yaml` (conda profile) updated to the same versions.
- `-profile test` checks an installation on three test pairs without the sequence databases.
- `slurm_account` parameter instead of editing `nextflow.config`; `af_node_type` for `sbatch -C`.
- Runs can be pinned to a release: `nextflow run clami66/AF_cache -r v2.0.0`.

### Other
- ipSAE scoring of the predictions (`run_ipsae`).
- Fewer output files: `pack_outputs` stores each job's predictions in one zip (uncompressed, so
  packing is fast), and `publish_mode = 'link'` hard-links instead of copying.
- AF3: seeds (`af3_n_prediction_seeds`, `af3_first_seed`) and an option to use an AF3 environment
  module (`af3_use_module`). The AF3 container is unchanged: AF3 3.0.4 and NVIDIA cuEquivariance
  kernels were tested, but their effect depended on the GPU.
- Fixes for NumPy 2, newer JAX and Biopython, and for the Nextflow 24.10 config parser.

## 1.0

Version described in the first submission of the paper.
