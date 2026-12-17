#!/bin/bash
#SBATCH -A berzelius-2026-197
#SBATCH --gpus 1
#SBATCH -C thin
#SBATCH -t 06:00:00
#SBATCH -J cfaf3-5050
#SBATCH --array=0-9
#SBATCH -o /proj/berzelius-2021-29/users/x_arnel/af3_5050_cf/logs/slurm_%A_%a.out
# cf-af3 --model=af3 on all 5050 pairs of Sarah's pairwise AF3 run (afcache3-5models), like for like:
# the very input files that run folded (<pair>_data.json: its sequences, inline MSAs, modelSeeds [1], no templates),
# 10 recycles, 5 diffusion samples, 200 steps, AlphaFold 3's own sampler and alignment draw
# (--update=euler --schedule=karras --msa-draw=pass). No --search: nothing leaves the cluster.
# 10 array tasks; task k takes every 10th pair of the length-sorted list, so tasks are balanced.
# Resumable: pairs with a summary file are skipped. A pair on which cf-af3 stops is listed in failed_<k>.txt.
D=/proj/berzelius-2021-29/users/x_arnel/af3_5050_cf
REPO=/proj/berzelius-2021-29/users/x_arnel/colabfold-cuda; W=/proj/berzelius-2021-29/users/x_arnel/colabfold-cuda-weights
set +u; source /etc/profile.d/nsc-lmod.sh; module load buildenv-gcccuda/12.4.1-gcc13.3.0; set -u
k=$SLURM_ARRAY_TASK_ID; N=10; O=$D/out; L=$D/logs/task${k}_$SLURM_JOB_ID
echo "task $k job $SLURM_JOB_ID on $(hostname) $(date -Is)"; nvidia-smi --query-gpu=name,driver_version --format=csv,noheader
(cd $REPO && git log -1 --format='colabfold-cuda %H')
ls $W/af3am-af3/*.zst >/dev/null || { echo "STOP: AF3 weights not on disk"; exit 3; }
awk -v k=$k -v n=$N 'NR%n==k' $D/pairs.tsv > $L.mine
touch $D/failed_$k.txt
prune() {  # keep: best model cif, its confidences (gzip), every summary, ranking csv. Drop per-sample cifs and full confidences.
  find $O -maxdepth 1 -name "*_sample*" ! -name "*_summary_confidences.json" -mmin +3 -delete 2>/dev/null
  find $O -maxdepth 1 -name "*_confidences.json" ! -name "*_summary_confidences.json" -mmin +3 -exec gzip -f {} + 2>/dev/null
}
( while sleep 120; do prune; done ) & PR=$!
it=0
while :; do
  it=$((it+1)); B=$L.batch$it
  while IFS=$'\t' read -r name tok json; do
    [ -s $O/${name}_summary_confidences.json ] && continue
    grep -qx "$name" $D/failed_$k.txt && continue
    echo "$O/$name.cif --job=$json"
  done < $L.mine > $B
  n=$(wc -l < $B); [ $n -eq 0 ] && break
  echo "iteration $it: $n pairs to fold $(date -Is)"
  first=$(head -1 $B | sed 's|.*/\([^/]*\)\.cif .*|\1|')
  stdbuf -oL -eL $REPO/cf-af3 --model=af3 --weights-dir=$W --recycles=10 --samples=5 --steps=200 \
      --update=euler --schedule=karras --msa-draw=pass --stages --batch=$B 2>&1 \
    | python3 -u -c "import sys,time
for l in sys.stdin: sys.stdout.write('%.3f %s' % (time.time(), l))" >> $L.log
  rc=${PIPESTATUS[0]}
  left=0; while read -r o rest; do [ -s ${o%.cif}_summary_confidences.json ] || left=$((left+1)); done < $B
  echo "iteration $it: rc=$rc, $((n-left)) of $n folded $(date -Is)"
  if [ $left -eq $n ]; then echo "$first" >> $D/failed_$k.txt; echo "no progress: $first marked failed"; fi
  [ $it -ge 60 ] && break
done
kill $PR 2>/dev/null; sleep 200; prune
echo "task $k done $(date -Is); failed: $(wc -l < $D/failed_$k.txt)"
