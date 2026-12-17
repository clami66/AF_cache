# colabfold-cuda back end for AF_cache (AF2 and AF3) — work in progress for 3.0

Scripts that fold AF_cache jobs with [sokrypton/colabfold-cuda](https://github.com/sokrypton/colabfold-cuda)
(`cf-af2`, `cf-af3`: native CUDA, no JAX) instead of the JAX AlphaFold code. They come from the
5,050-pair benchmark on Berzelius A100s in December 2026. They are **not yet wired into `AF_cache.nf`**; the
`example_berzelius.sbatch` files show how they were run and carry paths of that cluster.

## Provenance

- All folding is done by colabfold-cuda, which is not part of this repository and has its own licence.
- AF2 uses `cf-af2 --batch`, added upstream in pull request #46 after
  [issue #41](https://github.com/sokrypton/colabfold-cuda/issues/41): one process loads the weights once and folds
  one pair per line of a file.
- `af2/export_stream.py` runs AlphaFold-Multimer 2.3's own species pairing, as AF_cache does, on the cached
  per-chain features and writes the paired and unpaired alignments that `cf-af2` reads. It needs AlphaFold's
  Python code on `PYTHONPATH`. It stays until upstream pairs per-chain alignments itself.
- AF3 needs no extra script: `cf-af3 --batch` reads the `<pair>_data.json` files that AF_cache already writes.

## Keeping up with upstream

colabfold-cuda moves fast (45 commits in three days, no releases or tags), so it is not copied here. It is the git
submodule `colabfold_cuda/upstream`, pinned to a commit.

- `update_upstream.sh` lists what upstream has added since the pin; `update_upstream.sh <commit>` checks a newer
  commit out.
- Before the pin is committed, rebuild and refold a check set with the same seed, and compare with
  `compare_pins.py <old out> <new out>`.
- Anything upstream takes over is removed here.

### Pin history

| Pin | Date | Check against the previous pin |
|---|---|---|
| `704870d2` | 2026-12-14 | first pin; the 5,050-pair costs below were measured here |
| `46d6bd0b` | 2026-12-17 | AF3: 11 pairs, 66 score files, all identical. AF2: 101 pairs, **not identical** (ipTM median change 0.008, 43 of 101 over 0.01, largest 0.31, Pearson 0.85), which is the size of a change of seed on this set. Upstream replaced its AF2 weight files between the pins (int5 bundles to int8 files from DeepMind's arrays) and no longer reads the old ones, so the two cannot be separated. Time for the 101 pairs: 714 s with `--batch`, 735 s with the old wrapper. |

## Contents

| File | What it does |
|---|---|
| `af2/export_stream.py` | AF2.3 pairing from the AF_cache pickle cache, streamed one pair a line |
| `af2/example_berzelius.sbatch` | the 10-task array for the 5,050 pairs: pairing export, then `cf-af2 --batch` |
| `af3/example_berzelius.sbatch` | the 10-task array that folded the 5,050 pairs with `cf-af3 --batch` |
| `upstream/` | colabfold-cuda itself, a submodule pinned at `46d6bd0b` |
| `update_upstream.sh`, `compare_pins.py` | move the pin, and check the scores before it is committed |

## Measured cost, whole jobs, all 5,050 pairs (one A100 40 GB per task)

| | JAX pipeline | colabfold-cuda | Gain |
|---|---|---|---|
| AF3 (5 samples, 10 recycles) | 110.6 GPU-h | 20.0 GPU-h | 5.5x |
| AF2 (model_1_multimer_v3, 3 recycles) | 27.9 GPU-h | 10.1 GPU-h | 2.8x |

Measured at pin `704870d2`. With one `cf-af2` process per pair the AF2 run took 16.0 GPU-h. The full set has not
been rerun at the current pin.

Score agreement with the JAX runs is at the level of the JAX runs' own seed-to-seed agreement on this set, which
contains few confident heterodimers; agreement on a set with many high-scoring heterodimers has not been tested.
