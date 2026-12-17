#!/bin/bash
#SBATCH -A berzelius-2026-197
#SBATCH --gpus 1
#SBATCH -C thin
#SBATCH -t 02:30:00
#SBATCH -J cfaf2-5050s
#SBATCH --array=0-9
#SBATCH -o /proj/berzelius-2021-29/users/x_arnel/af2_5050_cf/served_full/logs/slurm_%A_%a.out
# cf-af2 on the 5050 pairs of the AF_cache benchmark through cf-af2 --batch (colabfold-cuda 46d6bd0b or later):
# one process per task, weights loaded once. AlphaFold-Multimer 2.3's pairing is exported inside the job
# (export_stream.py, 6 workers); model_1_multimer_v3, 3 recycles, seed 42, 508 centres / 2048 extra, no templates;
# task k of 10 takes every 10th pair of the length-sorted list. Resumable: pairs with a summary file are skipped.
# The --batch form was run on 101 of the pairs (job 18727954); the full 10-task array was run at the older pin
# with a wrapper around cf-af2 --serve that --batch has replaced.
D=/proj/berzelius-2021-29/users/x_arnel/af2_5050_cf; F=$D/served_full
REPO=/proj/berzelius-2021-29/users/x_arnel/AF_cache_v3/colabfold_cuda/upstream; W=/proj/berzelius-2021-29/users/x_arnel/colabfold-cuda-weights
J=/proj/berzelius-2021-29/users/x_arnel/jaxtest; K=/proj/berzelius-2021-29/users/x_arnel/AF_cache_kernels
C=/proj/berzelius-2021-29/users/x_arnel/af5050_kern/predictions/pickle_cache
set +u; source /etc/profile.d/nsc-lmod.sh; module load buildenv-gcccuda/12.4.1-gcc13.3.0 > /dev/null 2>&1; set -u
k=$SLURM_ARRAY_TASK_ID; N=10; O=$F/out; S=/scratch/local/cfaf2s_$SLURM_JOB_ID; mkdir -p $S $O
echo "task $k job $SLURM_JOB_ID on $(hostname) $(date -Is)"; nvidia-smi --query-gpu=name,driver_version --format=csv,noheader
(cd $REPO && git log -1 --format='colabfold-cuda %H')
awk -v k=$k -v n=$N 'NR%n==k' $D/pairs.tsv | while IFS=$'\t' read -r name tok sa sb; do
  [ -s $O/${name}_summary_confidences.json ] || printf '%s\t%s\t%s\t%s\n' "$name" "$tok" "$sa" "$sb"; done > $S/list.tsv
echo "$(wc -l < $S/list.tsv) pairs to fold"; t0=$(date +%s.%N)
mkdir -p $S/a3m
PATH=$J/py312/bin:$PATH PYTHONPATH=$J/cfk:$K LD_LIBRARY_PATH=$J/py312/lib JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python $D/export_stream.py $C $S/a3m $S/list.tsv 6 2> $F/logs/export${k}_$SLURM_JOB_ID.err > $S/export.tsv
# one batch line a pair: <out> --sequence=A:B --a3m=<unpaired A>,<unpaired B> [--paired-a3m=<paired A>,<paired B>]
awk -F'\t' -v o=$O '$4!="EXPORT_FAILED"{l=o"/"$1".pdb --sequence="$3" --a3m="$4; if($5!="-") l=l" --paired-a3m="$5; print l}' $S/export.tsv > $S/af2.batch
$REPO/cf-af2 --batch=$S/af2.batch --model=model_1_multimer_v3 --weights-dir=$W --seed=42 --max-msa=508 --max-extra=2048 --recycles=3 \
  > $F/logs/task${k}_$SLURM_JOB_ID.log 2>&1
echo "task $k rc=$? wall $(echo "$(date +%s.%N) - $t0" | bc) s, done $(date -Is)"
rm -rf $S
