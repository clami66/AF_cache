#!/usr/bin/env python3
"""Compare the scores of two output directories (<target>_summary_confidences.json), for example the same
check set folded at the old and at the new colabfold-cuda pin with the same seed.
  compare_pins.py <old out> <new out> [tolerance, default 0.01]
Exit status 1 if a target is missing on one side or a score moved by more than the tolerance."""
import sys, os, glob, json
a, b = sys.argv[1:3]; tol = float(sys.argv[3]) if len(sys.argv) > 3 else 0.01
S = '_summary_confidences.json'
def load(d): return {os.path.basename(f)[:-len(S)]: json.load(open(f)) for f in glob.glob(os.path.join(d, '*' + S))}
A, B = load(a), load(b); both = sorted(set(A) & set(B)); bad = 0
print(f'{len(A)} targets in old, {len(B)} in new, {len(both)} in both')
if len(both) < len(A) or len(both) < len(B): bad = 1; print('targets missing on one side')
for key, scale in (('iptm', 1), ('ptm', 1), ('mean_plddt', 100)):
    d = [(abs(A[t][key] - B[t][key]) / scale, t) for t in both if key in A[t] and key in B[t]]
    if not d: continue
    over = sum(x > tol for x, _ in d); m, t = max(d)
    print(f'{key}: identical in {sum(x == 0 for x, _ in d)} of {len(d)}, largest change {m * scale:.4f} ({t}), {over} over tolerance')
    bad |= over > 0
sys.exit(bad)
