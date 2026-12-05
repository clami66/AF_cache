#!/usr/bin/env python

import os
import gzip
import pickle
import hashlib
import argparse
from sys import argv, exit
from math import inf, ceil
from glob import glob
from pathlib import Path
from bisect import bisect_left
from multiprocessing import Pool
from itertools import combinations_with_replacement, combinations, product

from Bio import SeqIO

# Mirrors alphafold.data.feature_processing.MSA_CROP_SIZE: pair_and_merge() keeps at
# most MSA_CROP_SIZE // 2 paired rows and at most MSA_CROP_SIZE rows per chain.
MSA_CROP_SIZE = 2048
# Mirrors pipeline_multimer.pad_msa(np_example, 512): merged MSAs are never shallower.
MIN_MSA_DEPTH = 512
# Rough per-target GPU time in seconds: RUNTIME_LAMBDA * length**2 (A100, 3 recycles)
RUNTIME_LAMBDA = 1e-4


def get_fasta_record(fasta_file):
    try:
        with open(fasta_file) as f:
            record = next(SeqIO.parse(f, "fasta"))
    except:
        print(f"Missing fasta record: {fasta_file}")
        return None
    return record


def get_records_from_list(list_file, fasta_path, sep):
    with open(list_file, "r") as f:
        tmplist = f.readlines()
    multimer_list = []
    for i in tmplist:
        monomers = i.strip("\n").split(sep)
        fastas = [Path(fasta_path, f"{p}.fasta") for p in monomers]
        records = [get_fasta_record(fasta) for fasta in fastas]
        multimer_list.append([(r, p) for r, p in zip(records, monomers)])
    return multimer_list


def get_records_from_dir(fasta_files: list):
    fasta_records = []
    for ff in fasta_files:
        fasta_path = Path(ff)
        record = get_fasta_record(fasta_path)

        if record:
            fasta_records.append((record, fasta_path.stem))
    return fasta_records


def define_pairs(
    fasta_records,
    out_dir,
    pair_list,
    write_fastas=False,
    overwrite_output=True,
    include_homomers=True,
    both_directions=False,
):
    """Enumerate the pairs to run and return them as a flat list.

    Each entry is ``(fasta_path, pair_size, pair_seqs)``. Binning/chunking is
    done separately so the same output format works for the old fixed-width
    bins and the new sort-and-pack strategy.
    """
    if pair_list:
        all_pairs = pair_list
    elif both_directions:
        all_pairs = product(fasta_records, repeat=2)
    elif include_homomers:
        all_pairs = combinations_with_replacement(fasta_records, 2)
    else:
        all_pairs = combinations(fasta_records, 2)

    pairs = []
    for count, pair in enumerate(all_pairs):
        if not count % 1000:
            print(count)

        pair_id = "_".join([p[1] for p in pair])
        pair_records = [p[0] for p in pair]
        af_output = glob(f"{out_dir}/{pair_id}/unrelaxed*pdb")

        if not af_output or overwrite_output:
            pair_fasta = Path(out_dir, pair_id, f"{pair_id}.fasta")
            if write_fastas:
                pair_folder = Path(out_dir, pair_id)
                pair_folder.mkdir(parents=True, exist_ok=True)

                with open(pair_fasta, "w") as pf:
                    for pr in pair_records:
                        SeqIO.write(pr, pf, "fasta")

            pair_size = sum([len(pr.seq) for pr in pair_records])
            pair_seqs = tuple(str(pr.seq) for pr in pair_records)
            pairs.append((str(pair_fasta), pair_size, pair_seqs))
    return pairs


def chunks_from_fixed_bins(pairs, splits, max_job_size):
    """Original strategy: assign each pair to a fixed-width length bin, then
    split the bin into chunks of at most ``max_job_size[bin]``.

    Returns a list of ``(pad_label, chunk)`` tuples. ``pad_label`` is the bin's
    upper boundary; the chunk still pads to its own actual longest target.
    """
    pair_bins = {split: [] for split in splits}
    for pair in pairs:
        # bisect_left: a pair exactly at a boundary goes into that boundary's bin
        pair_bin = splits[bisect_left(splits, pair[1])]
        pair_bins[pair_bin].append(pair)

    chunks = []
    for (max_len, this_bin), max_size in zip(pair_bins.items(), max_job_size):
        num_targets = len(this_bin)
        if not num_targets:
            continue
        # spread the targets of a bin evenly over the jobs it needs
        n_chunks = ceil(num_targets / max_size)
        chunk_size = ceil(num_targets / n_chunks)
        for chunk_n, index in enumerate(range(0, num_targets, chunk_size)):
            chunks.append((max_len, this_bin[index : index + chunk_size]))
    return chunks


def chunks_from_sort(pairs, max_binned_length, max_job_hours,
                     compile_seconds=600, cap=1000):
    """Length-sorted packing: sort pairs ascending by size and greedily group
    neighbours into chunks. Because a chunk's pad length is set by its longest
    target, grouping neighbours in a sorted list is the padding-optimal shape
    for any given chunking.

    The chunk-close rule is marginal-cost. For a chunk of n pairs at pad P,
    adding a longer pair p costs n*(p^2 - P^2)*RUNTIME_LAMBDA extra padded
    compute on the pairs already in the chunk. If that extra is more than one
    compile (~`compile_seconds`), it is cheaper to pay for a new compile than
    to grow the chunk. Also closes when the chunk runtime would exceed
    `max_job_hours`. Pairs longer than `max_binned_length` run one per chunk.

    The payoff vs fixed-width bins grows with the length spread of the input:
    on a tight distribution both strategies pick near-identical chunks; on a
    wide distribution with sparse bins, sort-and-pack merges short pairs with
    short pairs so you pay fewer compiles without losing padding efficiency.
    """
    sorted_pairs = sorted(pairs, key=lambda t: t[1])

    chunks = []
    current = []
    current_pad = 0
    max_job_seconds = max_job_hours * 3600
    for pair in sorted_pairs:
        size = pair[1]
        if size > max_binned_length:
            if current:
                chunks.append((current_pad, current))
                current, current_pad = [], 0
            chunks.append((size, [pair]))
            continue
        if not current:
            current, current_pad = [pair], size
            continue
        n = len(current)
        marginal_pad_cost = n * (estimate_runtime_s(size) - estimate_runtime_s(current_pad))
        new_chunk_runtime = (n + 1) * estimate_runtime_s(size)
        if (marginal_pad_cost < compile_seconds
                and new_chunk_runtime < max_job_seconds
                and n + 1 <= cap):
            current.append(pair)
            current_pad = size
        else:
            chunks.append((current_pad, current))
            current, current_pad = [pair], size
    if current:
        chunks.append((current_pad, current))
    return chunks


def chunks_from_sort_dp(pairs, max_binned_length, max_job_hours,
                        compile_seconds=600, cap=1000):
    """Globally optimal length-sorted chunking via 1-D DP.

    Minimises total GPU-time (= compile_seconds * n_chunks + sum over chunks
    of chunk_size * pad_length^2 * RUNTIME_LAMBDA), subject to:
      - each chunk is a contiguous run in the length-sorted list,
      - no chunk's inference runtime exceeds max_job_hours,
      - no chunk holds more than `cap` pairs,
      - pairs longer than max_binned_length are run one per chunk.

    Runs in O(N^2). On ~1000 pairs that is < 1 s in pure Python. The greedy
    `chunks_from_sort` is usually within a few percent; the DP is strict and
    is the one to reach for when every GPU-hour counts (large-scale runs).
    """
    sorted_pairs = sorted(pairs, key=lambda t: t[1])
    N = len(sorted_pairs)
    if not N:
        return []

    sizes = [p[1] for p in sorted_pairs]
    long_idx = next((i for i, s in enumerate(sizes) if s > max_binned_length), N)
    max_job_seconds = max_job_hours * 3600

    INF = float("inf")
    dp = [INF] * (long_idx + 1)
    back = [-1] * (long_idx + 1)
    dp[0] = 0.0
    for i in range(1, long_idx + 1):
        pad = sizes[i - 1]
        per_target = estimate_runtime_s(pad)
        max_run = min(i, cap, int(max_job_seconds // per_target) if per_target else i)
        if max_run < 1:
            max_run = 1
        best = INF
        best_j = -1
        for n in range(1, max_run + 1):
            j = i - n
            cost = dp[j] + compile_seconds + n * per_target
            if cost < best:
                best, best_j = cost, j
        dp[i] = best
        back[i] = best_j

    chunks = []
    i = long_idx
    pack = []
    while i > 0:
        j = back[i]
        pack.append((sizes[i - 1], sorted_pairs[j:i]))
        i = j
    pack.reverse()
    chunks.extend(pack)
    for idx in range(long_idx, N):
        chunks.append((sizes[idx], [sorted_pairs[idx]]))
    return chunks


def _read_msa_sizes(task):
    """Return (sequence, (n_unpaired, n_all_seq)) from a monomer feature pickle.

    Either value is None if it cannot be determined (missing pickle or feature).
    Pickles are named by the md5 of the sequence, as in pipeline_multimer.
    """
    sequence, pickle_dir = task
    seq_hash = hashlib.md5(sequence.encode()).hexdigest()
    for path, opener in ((Path(pickle_dir, f"{seq_hash}.pkl"), open),
                         (Path(pickle_dir, f"{seq_hash}.pkl.gz"), gzip.open)):
        if path.exists():
            try:
                with opener(path, "rb") as f:
                    feats = pickle.load(f)
            except Exception as e:
                print(f"Could not read {path}: {e}")
                return sequence, (None, None)
            n_unpaired = feats["msa"].shape[0] if "msa" in feats else None
            n_all_seq = feats["msa_all_seq"].shape[0] if "msa_all_seq" in feats else None
            return sequence, (n_unpaired, n_all_seq)
    return sequence, (None, None)


def get_msa_sizes(sequences, pickle_dir, n_workers):
    """Read the MSA sizes of all unique monomer sequences from the pickle cache."""
    sequences = sorted(set(sequences))
    if not pickle_dir or not sequences:
        return {seq: (None, None) for seq in sequences}
    with Pool(max(1, min(n_workers, len(sequences)))) as pool:
        return dict(pool.map(_read_msa_sizes, [(s, pickle_dir) for s in sequences]))


def max_merged_msa_depth(pair_seqs, msa_sizes):
    """Upper bound on the merged multimer MSA depth produced by pair_and_merge().

    Merged MSA = P paired rows (P <= MSA_CROP_SIZE // 2, and <= the deepest
    uniprot MSA of the chains) + block-diagonal unpaired rows, where chain i
    keeps at most min(n_i, MSA_CROP_SIZE - g_i) unpaired rows and g_i is the
    number of paired rows that are not all-gap for chain i (see
    feature_processing._crop_single_chain).

    For two distinct chains a species is only paired if it occurs in both, so
    every paired row is non-gapped in both chains (g_i = P). P itself is only
    known after species pairing, so we take the maximum over all possible P.
    Otherwise we use the looser g_i >= 0. Homomers are not paired and their
    chains share the same MSA rows, so their depth is min(n, MSA_CROP_SIZE).
    Unknown sizes fall back to the crop limits.
    """
    half_crop = MSA_CROP_SIZE // 2
    sizes = [msa_sizes.get(s, (None, None)) for s in pair_seqs]
    all_seq_sizes = [m for _, m in sizes]
    if any(m is None for m in all_seq_sizes):
        max_paired = half_crop
    else:
        max_paired = min(half_crop, max(all_seq_sizes))
    unpaired = [MSA_CROP_SIZE if n is None else min(n, MSA_CROP_SIZE) for n, _ in sizes]

    if len(set(pair_seqs)) == 1:
        # homomer: no pairing, chains are merged side by side (same rows)
        depth = unpaired[0]
    elif len(set(pair_seqs)) == 2 and len(pair_seqs) == 2:
        # depth(P) = P + sum_i min(n_i, CROP - P) is concave and piecewise
        # linear in P, so its maximum lies on an end point or a kink.
        lo, hi = 1, max(1, max_paired)
        candidates = {lo, hi} | {min(max(MSA_CROP_SIZE - n, lo), hi) for n in unpaired}
        depth = max(p + sum(min(n, MSA_CROP_SIZE - p) for n in unpaired)
                    for p in candidates)
    else:
        depth = max_paired + sum(unpaired)

    return max(MIN_MSA_DEPTH, depth)


def estimate_runtime_s(length):
    return RUNTIME_LAMBDA * length**2


def auto_max_job_size(bin_length, max_job_hours, cap=1000):
    """Number of targets per job so that one job takes roughly `max_job_hours`."""
    return int(max(1, min(cap, max_job_hours * 3600 // estimate_runtime_s(bin_length))))


def get_splits_and_job_sizes(args):
    """Bin boundaries (sum of sequence lengths) and max targets per job for each bin.

    With explicit --splits the bins are taken as given; otherwise they are
    --bin_width wide up to --max_binned_length. Pairs longer than the last
    boundary run one per job. Without --max_job_size, the number of targets per
    job is chosen from a runtime estimate so that a job takes ~--max_job_hours.
    """
    if args.splits:
        splits = sorted(int(split) for split in args.splits)
    else:
        splits = list(range(args.bin_width, args.max_binned_length + 1, args.bin_width))
        if not splits or splits[-1] < args.max_binned_length:
            splits.append(args.max_binned_length)

    if args.max_job_size:
        max_job_size = [int(jobs) for jobs in args.max_job_size]
        if len(max_job_size) == 1:
            max_job_size = max_job_size * len(splits)
        elif len(max_job_size) != len(splits):
            exit(f"--max_job_size needs 1 or {len(splits)} values (one per split), "
                 f"got {len(max_job_size)}")
    else:
        max_job_size = [auto_max_job_size(split, args.max_job_hours) for split in splits]

    splits.append(inf)
    max_job_size.append(1)
    return splits, max_job_size


def main(args, af_args):
    out_dir = str(Path(args.out_dir).resolve())

    if args.file_list:
        pairlist = get_records_from_list(
            args.file_list, args.in_path, sep=args.list_separator
        )
        fasta_records = []
    else:
        fasta_records = get_records_from_dir(glob(f"{args.in_path}/*.fasta"))
        pairlist = []

    pairs = define_pairs(
        fasta_records,
        out_dir,
        pairlist,
        write_fastas=args.write_fastas,
        overwrite_output=args.overwrite_output,
        include_homomers=args.include_homomers,
        both_directions=args.both_directions,
    )

    use_fixed_bins = args.fixed_bins or args.splits
    if use_fixed_bins:
        splits, max_job_size = get_splits_and_job_sizes(args)
        chunks = chunks_from_fixed_bins(pairs, splits, max_job_size)
    elif args.greedy_bins:
        chunks = chunks_from_sort(
            pairs, args.max_binned_length, args.max_job_hours,
            compile_seconds=args.compile_seconds,
        )
    else:
        chunks = chunks_from_sort_dp(
            pairs, args.max_binned_length, args.max_job_hours,
            compile_seconds=args.compile_seconds,
        )

    if args.fixed_msa_depth:
        msa_sizes = {}
    else:
        all_seqs = [s for _, chunk in chunks for t in chunk for s in t[2]]
        msa_sizes = get_msa_sizes(all_seqs, args.pickle_dir, args.n_workers)
        n_missing = sum(1 for v in msa_sizes.values() if v[0] is None)
        if n_missing:
            print(f"WARNING: no MSA size found for {n_missing}/{len(msa_sizes)} sequences "
                  f"in '{args.pickle_dir}'; using the crop limit ({MSA_CROP_SIZE}) for them")

    Path(out_dir, "logs").mkdir(parents=True, exist_ok=True)
    print("chunk\tn_targets\tpad_length\tpad_msa_depth")
    label_counts = {}
    for pad_label, target_chunk in chunks:
        target_fastas = [target[0] for target in target_chunk]

        # pad to the longest/deepest target actually in this chunk: one
        # compilation per chunk
        pad_length = max(target[1] for target in target_chunk)
        if args.fixed_msa_depth:
            pad_depth = args.fixed_msa_depth
        else:
            pad_depth = max(max_merged_msa_depth(target[2], msa_sizes)
                            for target in target_chunk)
        pad_to_size = f"{pad_length},{pad_depth}"

        chunk_n = label_counts.get(pad_label, 0)
        label_counts[pad_label] = chunk_n + 1
        input_fasta_dir = Path(f"chunk_{pad_label}_{chunk_n}")
        input_fasta_dir.mkdir(parents=True, exist_ok=True)
        print(f"{input_fasta_dir}\t{len(target_chunk)}\t{pad_length}\t{pad_depth}")

        flag_file = Path(input_fasta_dir, "chunk.flags")
        other_flags = Path(input_fasta_dir, "other.flags")

        with open(flag_file, "w") as flags:
            fasta_inputs = [
                f"{input_fasta_dir}/{os.path.basename(tf)}" for tf in target_fastas
            ]
            flags.write(f"--fasta_paths={','.join(fasta_inputs)}\n")
            for target_fasta, fasta_input in zip(target_fastas, fasta_inputs):
                os.symlink(target_fasta, fasta_input)
            flags.write(f"--pad_to_size={pad_to_size}\n")
            flags.write(f"--pickle_cache={args.pickle_dir}\n")
            flags.write(f"--flagfile={args.flagfile}\n")

        with open(other_flags, "w") as flags:
            flags.write(f"{' '.join(af_args)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Format all vs. all AlphaFold job commands given a set of fasta files"
    )
    parser.add_argument(
        "in_path", help="Path to the directory containing the fasta files"
    )
    parser.add_argument(
        "out_dir", help="Path to output directory (as will be used in AlphaFold)"
    )
    parser.add_argument(
        "--file_list",
        help="Path to file containing a list of files to run (if not desire all against all)",
        default="",
    )
    parser.add_argument(
        "--list_separator",
        default=" ",
        help="Character used to separate protein pairs in file list (--file_list)",
    )
    parser.add_argument(
        "--include_homomers",
        action="store_true",
        default=False,
        help="Also include homomers",
    )
    parser.add_argument(
        "--both_directions",
        action="store_true",
        default=False,
        help="Run AB as well as BA",
    )
    parser.add_argument(
        "--flagfile", help="Flagfile with parameters to AF", default=None
    )
    parser.add_argument(
        "--pickle_dir",
        default="",
        help="Path to directory containing pickled features for all monomers in set",
    )
    parser.add_argument(
        "--write_fastas",
        action="store_true",
        default=False,
        help="If the fasta files and folder structure for all pairs should be initialized",
    )
    parser.add_argument(
        "--overwrite_output",
        action="store_true",
        default=False,
        help="If previously generated dimer predictions should be overwritten",
    )
    parser.add_argument(
        "--bin_width",
        type=int,
        default=50,
        help="Width (sum of sequence lengths) of the length bins used to group targets "
             "into one AF job. Each job is padded to its longest target, so narrower bins "
             "waste less compute on padding but need more compilations. Ignored if --splits is given",
    )
    parser.add_argument(
        "--max_binned_length",
        type=int,
        default=3000,
        help="Targets longer than this (sum of sequence lengths) run one per job. "
             "Ignored if --splits is given",
    )
    parser.add_argument(
        "--splits",
        nargs="+",
        default=None,
        help="Explicit bin boundaries (sum of sequence lengths) to group multiple inference "
             "jobs, e.g. 400 800 1000 1200 1400 1600 4500 (overrides --bin_width/--max_binned_length). "
             "Implies --fixed_bins",
    )
    parser.add_argument(
        "--fixed_bins",
        action="store_true",
        default=False,
        help="Use the old fixed-width length bins (via --bin_width or --splits) instead of "
             "the default sort-and-pack strategy that sorts pairs by length and packs "
             "neighbours into chunks of size bounded by --max_job_hours",
    )
    parser.add_argument(
        "--compile_seconds",
        type=float,
        default=600.0,
        help="Approx. AF2 JAX compile time per chunk (new pad shape). Used by sort-and-pack "
             "to decide when the padding cost of growing a chunk exceeds the cost of "
             "compiling a new one. Ignored with --fixed_bins",
    )
    parser.add_argument(
        "--greedy_bins",
        action="store_true",
        default=False,
        help="Use the O(N) greedy sort-and-pack instead of the default O(N^2) DP chunker. "
             "The DP minimises compile_seconds*n_chunks + total padded compute exactly "
             "and is sub-second on 10k pairs, so the greedy is only useful for huge "
             "pair counts. Ignored with --fixed_bins",
    )
    parser.add_argument(
        "--max_job_size",
        nargs="+",
        default=None,
        help="Max number of targets in one AF job: a single value, or one value per bin "
             "boundary. Default: estimated per bin from --max_job_hours",
    )
    parser.add_argument(
        "--max_job_hours",
        type=float,
        default=10.0,
        help="Approximate GPU hours per AF job, used to pick the number of targets per "
             "job when --max_job_size is not given",
    )
    parser.add_argument(
        "--fixed_msa_depth",
        type=int,
        default=None,
        help="Pad every job's MSA to this depth instead of the per-chunk depth estimated "
             "from the pickle cache (the old behaviour was 20000)",
    )
    parser.add_argument(
        "--n_workers",
        type=int,
        default=min(16, os.cpu_count() or 1),
        help="Processes used to read MSA sizes from the pickle cache",
    )

    args, unknownargs = parser.parse_known_args()

    main(args, unknownargs)
