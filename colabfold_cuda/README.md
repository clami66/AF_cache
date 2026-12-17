# colabfold-cuda back end for AF_cache (AF2 and AF3) — work in progress for 3.0

Scripts that fold AF_cache jobs with [sokrypton/colabfold-cuda](https://github.com/sokrypton/colabfold-cuda)
(`cf-af2`, `cf-af3`: native CUDA, no JAX) instead of the JAX AlphaFold code. They are the scripts used for the
5,050-pair benchmark on Berzelius A100s in December 2026. They are **not yet wired into `AF_cache.nf`**; the
`example_berzelius.sbatch` files show how they were run and carry paths of that cluster.

## Provenance

- All folding is done by colabfold-cuda, which is not part of this repository and has its own licence.
  Built and tested at colabfold-cuda commit `704870d2`.
- `af2/serve_driver.py` adds no model code. It wraps **colabfold-cuda's own resident-server mode**
  (`cf-af2 - --serve=<dir>`, the job-file protocol of its `serveJobs`) so that the weights are loaded once for a
  whole list of pairs. The request to have this upstream as `cf-af2 --batch` is
  [colabfold-cuda issue #41](https://github.com/sokrypton/colabfold-cuda/issues/41). Upstream has since renamed
  `--bundle=` to `--weights=`; the driver must be ported before it is used with a newer build.
- `af2/export_stream.py` runs AlphaFold-Multimer 2.3's own species pairing, as AF_cache does, on the cached
  per-chain features and writes the paired and unpaired alignments that `cf-af2` reads. It needs AlphaFold's
  Python code on `PYTHONPATH`.
- AF3 needs no extra script: `cf-af3 --batch` reads the `<pair>_data.json` files that AF_cache already writes.

## Keeping up with upstream

colabfold-cuda moves fast (44 commits in the three days after our pin, no releases or tags), so it is not copied
here. It is the git submodule `colabfold_cuda/upstream`, pinned to the commit the numbers below were measured at.

- `update_upstream.sh` lists what upstream has added since the pin; `update_upstream.sh <commit>` checks a newer
  commit out.
- The pin is moved only after the binaries are rebuilt and `compare_pins.py <old out> <new out>` shows that a check
  set folded with the same seed gives the same scores (tolerance 0.01 by default).
- Anything upstream takes over is removed here. `af2/serve_driver.py` goes when `cf-af2 --batch`
  (colabfold-cuda pull request #46) is merged and the pin has moved past it; `af2/export_stream.py` stays until
  upstream pairs per-chain alignments itself.

## Contents

| File | What it does |
|---|---|
| `af2/export_stream.py` | AF2.3 pairing from the AF_cache pickle cache, streamed one pair a line |
| `af2/serve_driver.py` | featurises each pair and hands it to one resident `cf-af2` server |
| `af2/example_berzelius.sbatch` | the 10-task array that folded the 5,050 pairs with the two scripts above |
| `af3/example_berzelius.sbatch` | the 10-task array that folded the 5,050 pairs with `cf-af3 --batch` |
| `upstream/` | colabfold-cuda itself, a submodule pinned at `704870d2` |
| `update_upstream.sh`, `compare_pins.py` | move the pin, and check the scores before it is committed |

## Measured cost, whole jobs, all 5,050 pairs (one A100 40 GB per task)

| | JAX pipeline | colabfold-cuda | Gain |
|---|---|---|---|
| AF3 (5 samples, 10 recycles) | 110.6 GPU-h | 20.0 GPU-h | 5.5x |
| AF2 (model_1_multimer_v3, 3 recycles) | 27.9 GPU-h | 10.1 GPU-h | 2.8x |

Without the driver (one `cf-af2` process per pair) the AF2 run took 16.0 GPU-h; the scores of the two runs are
identical in all 5,050 pairs.

Score agreement with the JAX runs is at the level of the JAX runs' own seed-to-seed agreement on this set, which
contains few confident heterodimers; agreement on a set with many high-scoring heterodimers has not been tested.
