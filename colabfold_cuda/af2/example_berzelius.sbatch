#!/bin/bash
#SBATCH -A berzelius-2026-197
#SBATCH --gpus 1
#SBATCH -C thin
#SBATCH -t 02:30:00
#SBATCH -J cfaf2-5050s
#SBATCH --array=0-9
#SBATCH -o /proj/berzelius-2021-29/users/x_arnel/af2_5050_cf/served_full/logs/slurm_%A_%a.out
# cf-af2 on the 5050 pairs of the AF_cache benchmark WITH the batch driver (serve_driver.py: one resident cf-af2
# server per task, weights loaded once), to get the whole-job GPU cost without the per-pair process start-up of
# array 18716753/18716754 (16.02 GPU-h, of which 6.40 h start-up). Everything else as that array: AlphaFold-Multimer
# 2.3's pairing exported inside the job (export_stream.py, 6 workers), model_1_multimer_v3, 3 recycles, seed 42,
# 508 centres / 2048 extra, no templates; task k of 10 takes every 10th pair of the length-sorted list.
# Outputs go to served_full/out, so last night's out/ is untouched. Resumable: pairs with a summary file are skipped.
D=/proj/berzelius-2021-29/users/x_arnel/af2_5050_cf; F=$D/served_full
REPO=/proj/berzelius-2021-29/users/x_arnel/colabfold-cuda; W=/proj/berzelius-2021-29/users/x_arnel/colabfold-cuda-weights
J=/proj/berzelius-2021-29/users/x_arnel/jaxtest; K=/proj/berzelius-2021-29/users/x_arnel/AF_cache_kernels
C=/proj/berzelius-2021-29/users/x_arnel/af5050_kern/predictions/pickle_cache
set +u; source /etc/profile.d/nsc-lmod.sh; module load buildenv-gcccuda/12.4.1-gcc13.3.0 > /dev/null 2>&1; set -u
k=$SLURM_ARRAY_TASK_ID; N=10; O=$F/out; S=/scratch/local/cfaf2s_$SLURM_JOB_ID; mkdir -p $S $O
echo "task $k job $SLURM_JOB_ID on $(hostname) $(date -Is)"; nvidia-smi --query-gpu=name,driver_version --format=csv,noheader
(cd $REPO && git log -1 --format='colabfold-cuda %H')
awk -v k=$k -v n=$N 'NR%n==k' $D/pairs.tsv | while IFS=$'\t' read -r name tok sa sb; do
  [ -s $O/${name}_summary_confidences.json ] || printf '%s\t%s\t%s\t%s\n' "$name" "$tok" "$sa" "$sb"; done > $S/list.tsv
echo "$(wc -l < $S/list.tsv) pairs to fold"; t0=$(date +%s.%N)
PATH=$J/py312/bin:$PATH PYTHONPATH=$J/cfk:$K LD_LIBRARY_PATH=$J/py312/lib JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python $D/export_stream.py $C $S $S/list.tsv 6 2> $F/logs/export${k}_$SLURM_JOB_ID.err \
| python3 $D/serve_driver.py $REPO $W/model-multimer $S $O $F/logs/task${k}_$SLURM_JOB_ID.tsv
echo "task $k rc=$? wall $(echo "$(date +%s.%N) - $t0" | bc) s, done $(date -Is)"
rm -rf $S
