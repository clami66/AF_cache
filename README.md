# AF_cache: fast inference of AlphaFold2 / AlphaFold3 predictions in large-scale studies

![H1111](img/figure2_240426_cropped-1.png)

## Setup

AF_cache is a [Nextflow](https://www.nextflow.io) pipeline. All tools and Python packages come in
containers, so a working installation needs only:

* Nextflow (>= 24.10.4) and Java 17 or later ([install instructions](https://www.nextflow.io/docs/latest/install.html))
* Docker or Apptainer/Singularity (conda also works, see [below](#other-configuration-options))
* an NVIDIA GPU with a CUDA 12 driver for the AlphaFold and MMseqs2 jobs

1. Install Nextflow:

    ```bash
    curl -s https://get.nextflow.io | bash
    mv nextflow ~/bin/
    ```

2. Check the installation with the test profile. It runs AF2 on three test pairs with precomputed
   alignments, so no sequence databases are needed; the AF2 parameters (~4 GB) are downloaded on first use.
   Run it on a machine with a GPU, or set your SLURM account (see below):

    ```bash
    nextflow run clami66/AF_cache -r v2.0.0 -profile test,apptainer   # or test,docker
    ```

3. Run on your own sequences:

    ```bash
    nextflow run clami66/AF_cache -r v2.0.0 -profile apptainer --fasta my_sequences/ --slurm_account my-project
    ```

   On the first full run the pipeline downloads and indexes the ColabFold MMseqs2 databases
   (about 1.5 TB, several hours) into `--mmseqs_db`, and the AF2 parameters into `--af2_data_dir`.
   Point these to existing copies to skip the download. AlphaFold3 parameters cannot be downloaded
   automatically: request them from Google DeepMind and set `--af3_model_dir`.

`-r v2.0.0` pins the release, so a run can be reproduced exactly. To change the code, clone the
repository instead and run `nextflow run AF_cache.nf ...` from it.

Settings can be given on the command line (`--slurm_account my-project`) or collected in a config
file passed with `-c my_cluster.config`. Release notes are in [CHANGELOG.md](CHANGELOG.md).

### Pipeline inputs

The input to a pipeline is a directory full of `.fasta` files containing all the sequences for a large-scale experiment:

```
nextflow AF_cache.nf --fasta fasta_dir/
```

If only one fasta file with multiple sequences is available, we provide a script to split it into multiple files containig a single sequence:

```
mkdir fasta_dir/; python bin/split_fasta.py all_seqs.fasta fasta_dir/
nextflow AF_cache.nf --fasta fasta_dir/
```

### Subsetting pairs, running multimers (trimers, etc.)

By default, the pipeline produces predictions for all-vs-all pairs of sequences in the input fasta.

To restrict the interactions to a list of `prot1 prot2` pairs, use the parameter `--pair_list`. Even though the pipeline is thought for dimer interactions, more than two partners can be specified:
    
```
$ head multimers_list 
YP00901869113 YP00901869113
YP00901869012 YP00901869012 YP00901869113
...

# will generate predictions for one homodimer and one heterotrimer:
nextflow AF_cache.nf --fasta test_data/inputs/fasta/ --pair_list --fasta test_data/inputs/fasta/pair_list.txt
```

### Resuming runs

Runs are automatically cached by nextflow so that intermediate results can be reused in case of crashes, or if the user changes some settings. Just use the `-resume` flag to resume the latest run:

```
nextflow AF_cache.nf --fasta test_data/inputs/fasta/ -resume
```

To resume an older run, the user can find its job hash ID in `.nextflow/history`:

```
$ tail .nextflow/history 
2025-02-21 11:11:17	-	suspicious_moriondo	-	94cc730a68d28d281326bb5abc139f75	aa3ea913-abd3-43fb-a8c9-a1e0276f5bbd	nextflow AF_cache.nf --fasta test_data/inputs/fasta/
2025-02-21 11:12:16	-	prickly_feynman	-	433cbbabaa8870cd8cab34357bf44bbd	fc260aa7-583c-4fbe-baa1-de34a33fbf48	nextflow AF_cache.nf --fasta test_data/inputs/fasta/
2025-02-21 11:13:25	-	marvelous_wiles	-	ac318a13d87b2c7ebe5170cba82444ba	10c69218-e6c5-4fcb-bfdf-a240ca678ff5	nextflow AF_cache.nf --fasta test_data/inputs/fasta/
```

Then resume the desired run with `-resume <job_hash>:

```
nextflow AF_cache.nf --fasta test_data/inputs/fasta/ -resume aa3ea913-abd3-43fb-a8c9-a1e0276f5bbd
```

## Other configuration options

The pipeline's behavior can be customized depending on what is available on the host system. Most configuration is done within `nextflow.config`:

<details>
<summary>Choosing between Docker, apptainer/singularity and conda</summary>

The pipeline uses Docker containers to automatically get all the requirements. Alternatively, apptainer or conda can also be used by running different profiles:

Apptainer/singularity:
```
nextflow AF_cache.nf --fasta test_data/inputs/fasta/ -profile apptainer
```
Conda/Mamba:
```
nextflow AF_cache.nf --fasta test_data/inputs/fasta/ -profile conda
```

</details>
<details>
<summary>AlphaFold2/AlphaFold3 configuration</summary>

AlphaFold2 parameters will be downloaded automatically by the pipeline. If they are already on the system, simply point the pipeline to the parameter file locations inside `nextflow.config`:

```
af2_data_dir = '/path/to/alphafold2_data/'
```

AlphaFold3 parameters must be downloaded manually. The parameter location can be configured in the following line in `nextflow.config`:

```
af3_model_dir = '/path/to/af3_model_parameters/'
```

Other behaviors for AF2 and AF3 (number of recycles, number of seeds etc.) should be set inside the flagfiles provided inside `flags/af2.flag` and `flags/af3.flag`. For example, to change the number of recycles inside AF2 and use two NN models, `flags/af2.flag` might look as follows:

```
--max_recycles=3
--models_to_use=model_1_multimer_v3,models_2_multimer_v3
```

</details>
<details>
<summary>Running AlphaFold3</summary>

AlphaFold3 can be run by simply adding the `--af3` flag:

```
nextflow AF_cache.nf --fasta test_data/inputs/fasta/ --af3
```
This will automatically install the necessary environment, according to the docker/apptainer/conda preferences described above.

**Notice: the AF3 docker container is not maintained by us.**

**Notice: the AF3 parameters must be downloaded by the user according to the [official docs](https://github.com/google-deepmind/alphafold3?tab=readme-ov-file#obtaining-model-parameters)**

The number of model seeds and the first seed can be set in `nextflow.config`:

```
af3_n_prediction_seeds = 1
af3_first_seed = 0     // seeds are af3_first_seed ... af3_first_seed + af3_n_prediction_seeds - 1
```

If AlphaFold3 is installed as an environment module on your cluster, the predictions can run from the module instead of the container:

```
af3_use_module = true
af3_module = "AlphaFold/3.0.1-hpc1"   // module name on your cluster
```

</details>

<details>
<summary>Grouping AlphaFold2 predictions into jobs (length bins and MSA padding)</summary>

AlphaFold2 compiles the model again for every new input size. To avoid this, AF_cache groups targets of similar length into one job and pads every target of a job to the same number of residues and the same MSA depth, so the model is compiled once per job. This is controlled by the following parameters in `nextflow.config`:

```
af2_bin_width = 100            // width of the length bins (sum of chain lengths)
af2_max_binned_length = 3000   // longer targets run one per job
af2_max_job_hours = 10         // approximate GPU hours per job; sets the number of targets per job
af2_fixed_msa_depth = null     // null: MSA depth is estimated per job from the cached features
```

Each job is padded to its longest target, so narrower bins waste less compute on padding but need more jobs and compilations. The MSA depth of a job is an upper bound computed from the cached monomer features. Setting `af2_fixed_msa_depth` (e.g. `20000`) pads every job to that fixed depth instead.

</details>

<details>
<summary>Fused GPU kernels and other AF2 speed settings</summary>

The AlphaFold2-Multimer predictions can use the fused GPU kernels of the [colabfold-kernels](https://github.com/mirditalab/colabfold-kernels) package (ColabFold, MIT license) for attention, LayerNorm and triangle multiplication. The hooks in `alphafold/model/fused_kernels.py` come from KosinskiLab's AlphaFold fork (Apache 2.0). They are on by default (`auto`) since version 2.0 and make the AF2 predictions 2.2-3.7x faster (A100, H200 and RTX A6000, 540-1240 residues), with the same ipTM within noise. With the kernels off the model code is the same as before.

```
af2_fast_kernels = 'auto'          // 'off', 'auto' (use them if they can run) or 'on' (stop if they cannot run)
af2_inference_container = null     // image for the AF2 prediction jobs only; null: the default AF2 image
```

Requirements:
* jax >= 0.5.3 and the `colabfold-kernels` package. The default image and `environments/af2.yaml` (JAX 0.12.1) have both; images from before 2.0 do not.
* an NVIDIA GPU with compute capability 8.0 or newer (e.g. A100).
* multimer models only (the kernels run in bfloat16; monomer models run in float32 and keep the standard code).

Each job logs one line that starts with `Fused kernels:` and says whether they are used and, if not, why. Predictions with the kernels are not bit-identical to the standard code.

The hooks can be checked without a GPU with `python -m alphafold.model.fused_kernels_test`.

Two more settings can save time:

```
af2_jax_compile_cache_dir = ""     // a (shared) directory for JAX's compile cache; jobs with the same pad size reuse compiled models (saves 50-130 s per job)
af2_matmul_precision = "default"   // leave as is: TF32 and float32 were 5-25% slower for AF2
```

</details>

<details>
<summary>Using structural templates</summary>

The template step in the pipeline can be enabled/skipped, either by permanently setting `skip_template` inside `nextflow.config`:

```
skip_templates = true
```

By default, templates are always skipped. This will also avoid downloading the template DBs the first time the pipeline is run.

Like all `params` options, this behavior can be changed at runtime:
```
nextflow AF_cache.nf --fasta test_data/inputs/fasta/ --skip_templates=false
```
</details>

<details>
<summary>Using ColabFold DBs that are already on the system</summary>

If the ColabFold DBs have been downloaded through the original ColabFold setup script, these can be reused so that the pipeline doesn't download an extra copy. This can be done by pointing the `database` directory inside `nextflow.config` to the right location:

```
mmseqs_db = "/path/to/ColabFold/DB"
```
The directory should contain the files `DOWNLOADS_READY`, `UNIREF30_READY`, `COLABDB_READY`. The pipeline will look for these files to skip the download step.
</details>

<details>
<summary>Using AlphaFold2 template DBs that are already on the system</summary>
If template DBs (`pdb_mmcif`, `pdb_seqres`) are already on the system, these can be used to avoid downloading an extra copy. 
    
1. Set the correct paths inside `nextflow.config`
```
template_mmcif_dir = "/path/to/pdb_mmcif/mmcif_files"
obsolete_pdbs_path = "/path/to/pdb_mmcif/obsolete.dat"
pdb_seqres_database_path = "/path/to/pdb_seqres/pdb_seqres.txt"
```
2. Make sure you add an empty file called `PDB_MMCIF_READY` inside the directory of the ColabFold DBs (`mmseqs_db = "/path/to/ColabFold/DB"`). This will avoid triggering a new download of the DBs.
   
</details>

<details>
<summary>Using a local installation of MMseqs2</summary>

Compiling MMseqs2 from the source code is sometimes better than using the pre-compiled binaries included in AF_cache. If an installation of MMseqs2 is already present on the system, that can be used instead of the pre-compiled version by changing the path to the MMseqs2 binary in `nextflow.config`:

```
mmseqs_bin = "/path/to/bin/mmseqs"
```

</details>

<details>

<summary>Job scheduling and resource management</summary>

Depending whether the pipeline runs on an HPC sytem or locally, some parameters can be varied to send jobs to different schedulers or to run them on local CPU/GPU resourcers.

On a SLURM system, set `slurm_account` (`--slurm_account my-project`) and, optionally, `af_node_type`; that is enough for the default setup. To change resources further, edit `nextflow.config`.

For example: on a SLURM-based system, one could send the alignment job to a node with 8 GPUs and all AF inference jobs to single-GPU nodes. Other lighter tasks (e.g. parsing features, copying files) can be sent to CPU-only nodes, or run locally (on the front node). That would be accomplished with the following settings in `nextflow.config`:

```
withName:'mmseqs_align' {
    executor = 'slurm'
    clusterOptions = '--account xxx-yyy-zzz --gpus 8 --time 12:00:00'
}

withName:'run_af2_jobs|run_af3_jobs' {
    executor = 'slurm'
    clusterOptions = '--account xxx-yyy-zzz --gpus 1 --time 12:00:00'
}

withName:'ln_fasta|split_fasta|collect_pickles|collect_jsons' {
    executor = 'local'
}

withName:'convert_alignments_af2|convert_alignments_af2|parse_features_af2|parse_features_af3|format_jobs_af2|format_jobs_af3' {
    executor = 'local'
}
```

If all tasks are running on a local machine, all executors may be set to `local`, then edit the executor to make sure that the job queue size is not larger than the number of GPUs available on said machine. For example, if four GPUs are on a local machine:

```
executor{
    name = "local"
    queueSize = 4
    cpus = 32
}
```

Heavier CPU tasks to process alignments may be sent to a CPU node, e.g. through SLURM:

```
...

withName:'convert_alignments_af2|convert_alignments_af2|parse_features_af2|parse_features_af3|format_jobs_af2|format_jobs_af3' {
    executor = 'slurm'
    clusterOptions = '--account xxx-yyy-zzz -N 1 -n 32 --time 2:00:00'
}
```

To send the AlphaFold jobs to a specific node type on SLURM, set `af_node_type` in `nextflow.config` to a node feature; it is passed to `sbatch -C`:

```
af_node_type = "thin"   // null (default): no constraint
```

Consult the Nextlow docs for more information about setting up different executors/schedulers [here](https://www.nextflow.io/docs/latest/reference/config.html#executor).

</details>

<details>
<summary>Reducing the number of output files</summary>

Every prediction is a directory of many files, and by default each file exists twice: once in nextflow's `work/` directory and once in the output directory. Large all-vs-all runs can therefore exceed file-count quotas on cluster file systems. Three settings help:

`--pack_outputs` stores the predictions of each job chunk in a single zip archive, `AF_data_multimer/<chunk>.zip` (AF2) or `AF3_data_multimer/<chunk>.zip` (AF3), instead of one directory per pair. Paths inside the archive are the same as before (`<pair>/ranked_0.pdb`, ...), and `--run_ipsae` reads the archives directly:

```
nextflow AF_cache.nf --fasta test_data/inputs/fasta/ --pack_outputs
```

The archives can be read without unpacking them:

```
unzip -l outputs/AF_data_multimer/chunk_500_0.zip                                  # list contents
unzip outputs/AF_data_multimer/chunk_500_0.zip 'P1--P2/*' -d extracted/            # one pair
unzip -p outputs/AF_data_multimer/chunk_500_0.zip P1--P2/ranked_0.pdb > model.pdb  # one file
```

or from Python:

```python
import zipfile
with zipfile.ZipFile("outputs/AF_data_multimer/chunk_500_0.zip") as zf:
    pdb = zf.read("P1--P2/ranked_0.pdb").decode()
```

`--publish_mode link` hard-links the outputs from `work/` into the output directory instead of copying them, so each file is stored once. `work/` and the output directory must be on the same file system.

`cleanup = true` in `nextflow.config` deletes `work/` after a successful run. A run can then no longer be resumed with `-resume`, so only use it once the results are final.

</details>

## Pipeline Figure

![H1111](img/pipeline_figure_020626-1.png)

