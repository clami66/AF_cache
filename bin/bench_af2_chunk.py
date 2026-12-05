#!/usr/bin/env python
"""Benchmark AF2 inference under the two new flags.

Runs run_alphafold2.py on the first target of a prepared chunk four times
in a 2x2 matrix of (JAX persistent cache x matmul precision):

                   highest precision   tensorfloat32
    cold cache     warms cache_h       warms cache_t
    warm cache     reuses cache_h      reuses cache_t

--benchmark is passed so AF2 writes both predict_and_compile and
predict_benchmark timings, giving us compile time directly:

    compile_time ~ predict_and_compile - predict_benchmark

Usage:
    bench_af2_chunk.py --chunk path/to/chunk_<N>_<n>/ \
                       --workdir /tmp/afbench \
                       [--skip_tf32]

The chunk directory is the one af2_format_jobs.py writes (contains
chunk.flags, other.flags, and symlinked fastas). Only the first fasta in
chunk.flags is run; that is enough to capture compile and one-target
inference time, since every target in the chunk shares the pad shape.
"""
import argparse
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path


def prepare_single_target_chunk(chunk_src: Path, chunk_dst: Path):
    """Copy the chunk with chunk.flags rewritten to a single fasta."""
    chunk_dst.mkdir(parents=True, exist_ok=True)
    flags_text = (chunk_src / "chunk.flags").read_text()
    first_fasta = None
    new_lines = []
    for line in flags_text.splitlines():
        if line.startswith("--fasta_paths="):
            first_fasta = line.split("=", 1)[1].split(",")[0].strip()
            new_lines.append(f"--fasta_paths={chunk_dst / Path(first_fasta).name}")
        else:
            new_lines.append(line)
    (chunk_dst / "chunk.flags").write_text("\n".join(new_lines) + "\n")

    # resolve the symlinked fasta from the source chunk
    src_fasta = (chunk_src / Path(first_fasta).name).resolve()
    dst_fasta = chunk_dst / Path(first_fasta).name
    if dst_fasta.exists() or dst_fasta.is_symlink():
        dst_fasta.unlink()
    dst_fasta.symlink_to(src_fasta)

    (chunk_dst / "other.flags").write_text(
        (chunk_src / "other.flags").read_text()
    )
    return Path(first_fasta).stem


def read_timings(output_dir: Path, target: str):
    path = output_dir / target / "timings.json"
    if not path.exists():
        return None, None
    data = json.loads(path.read_text())
    pac = next((v for k, v in data.items() if k.startswith("predict_and_compile_")), None)
    pb = next((v for k, v in data.items() if k.startswith("predict_benchmark_")), None)
    return pac, pb


def run_af2(args, label, cache_dir, precision, chunk_dir, target):
    out_dir = Path(args.workdir) / f"out_{label}"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    other = (chunk_dir / "other.flags").read_text().strip()
    cmd = [
        args.run_alphafold2,
        f"--flagfile={chunk_dir}/chunk.flags",
        f"--output_dir={out_dir}",
        f"--matmul_precision={precision}",
        "--benchmark",
    ]
    if cache_dir:
        cmd.append(f"--jax_compile_cache_dir={cache_dir}")
    cmd.extend(other.split())
    log_path = out_dir / "run.log"
    print(f"[{label}] {' '.join(cmd)}", flush=True)
    t0 = time.time()
    with open(log_path, "w") as log:
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    wall = time.time() - t0
    pac, pb = read_timings(out_dir, target)
    return {
        "label": label,
        "returncode": proc.returncode,
        "wall_s": wall,
        "predict_and_compile_s": pac,
        "predict_benchmark_s": pb,
        "log": str(log_path),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--chunk", required=True,
                    help="Path to a prepared chunk dir (from af2_format_jobs.py)")
    ap.add_argument("--workdir", required=True,
                    help="Scratch dir for outputs and caches (will create subdirs)")
    ap.add_argument("--run_alphafold2", default="run_alphafold2.py",
                    help="Path to run_alphafold2.py (default: on PATH)")
    ap.add_argument("--skip_tf32", action="store_true",
                    help="Only measure the JAX cache win, not the tf32 win")
    args = ap.parse_args()

    workdir = Path(args.workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    chunk_src = Path(args.chunk).resolve()
    chunk_dst = workdir / "chunk_input"
    target = prepare_single_target_chunk(chunk_src, chunk_dst)
    print(f"benchmarking target: {target}", flush=True)

    cache_h = workdir / "cache_highest"
    cache_t = workdir / "cache_tf32"
    for d in (cache_h, cache_t):
        if d.exists():
            shutil.rmtree(d)

    runs = []

    # 1. cold highest  (populates cache_h)
    runs.append(run_af2(args, "cold_highest", cache_h, "highest",
                        chunk_dst, target))
    # 2. warm highest  (reads cache_h, compile should be ~0)
    runs.append(run_af2(args, "warm_highest", cache_h, "highest",
                        chunk_dst, target))

    if not args.skip_tf32:
        # 3. cold tf32  (populates cache_t)
        runs.append(run_af2(args, "cold_tf32", cache_t, "tensorfloat32",
                            chunk_dst, target))
        # 4. warm tf32  (reads cache_t)
        runs.append(run_af2(args, "warm_tf32", cache_t, "tensorfloat32",
                            chunk_dst, target))

    # Report
    tsv = workdir / "bench_report.tsv"
    with tsv.open("w") as f:
        f.write("label\treturncode\twall_s\tpredict_and_compile_s\tpredict_benchmark_s\tcompile_s_est\n")
        for r in runs:
            pac, pb = r["predict_and_compile_s"], r["predict_benchmark_s"]
            comp = (pac - pb) if (pac is not None and pb is not None) else None
            f.write(f"{r['label']}\t{r['returncode']}\t{r['wall_s']:.1f}\t"
                    f"{pac if pac is None else f'{pac:.1f}'}\t"
                    f"{pb if pb is None else f'{pb:.1f}'}\t"
                    f"{comp if comp is None else f'{comp:.1f}'}\n")

    print(f"\n=== bench report: {tsv} ===")
    print(tsv.read_text())

    # Summary numbers
    by_label = {r["label"]: r for r in runs}
    def inf(r): return r["predict_benchmark_s"]
    def comp(r):
        if r["predict_and_compile_s"] is None or r["predict_benchmark_s"] is None:
            return None
        return r["predict_and_compile_s"] - r["predict_benchmark_s"]

    if "cold_highest" in by_label and "warm_highest" in by_label:
        c_cold = comp(by_label["cold_highest"])
        c_warm = comp(by_label["warm_highest"])
        if c_cold and c_warm is not None:
            print(f"JAX cache: compile time cold={c_cold:.1f}s, warm={c_warm:.1f}s, "
                  f"saved={c_cold - c_warm:.1f}s per chunk")

    if "warm_highest" in by_label and "warm_tf32" in by_label:
        i_h = inf(by_label["warm_highest"])
        i_t = inf(by_label["warm_tf32"])
        if i_h and i_t:
            print(f"TF32: inference highest={i_h:.1f}s, tf32={i_t:.1f}s, "
                  f"speedup={i_h / i_t:.2f}x")


if __name__ == "__main__":
    sys.exit(main())
