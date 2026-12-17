#!/usr/bin/env python
"""Stream AlphaFold-Multimer 2.3's own pairing (as AF_cache runs it) to cf-af2, for a list of pairs.
Same steps as cfcuda_bench/af2pair_export.py (validated in job 18716719): convert_monomer_features, add_assembly_features,
process_unmerged_features, msa_pairing.create_paired_features, deduplicate_unpaired_sequences, crop_chains(2048).
Input: a TSV 'target<TAB>tokens<TAB>seqA<TAB>seqB'. Output, in input order, one line per target as soon as its files exist:
target  length  seqA:seqB  unpairedA,unpairedB  pairedA,pairedB or '-'  n_paired  n_unpairedA  n_unpairedB  export_s
Usage: export_stream.py <pickle_cache> <out dir> <list.tsv> <workers>
"""
import sys, os, gzip, pickle, hashlib, copy, time, functools, multiprocessing as mp
cache, out, lst, workers = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])

@functools.lru_cache(maxsize=None)
def load(seq):
    h = hashlib.md5(seq.encode()).hexdigest(); p = os.path.join(cache, h + '.pkl')
    return pickle.load(open(p, 'rb')) if os.path.exists(p) else pickle.load(gzip.open(p + '.gz', 'rb'))

def write(path, msa, dele, query, tag, prepend_query, HH):
    import numpy as np
    letters = np.array(HH)[msa]
    with open(path, 'w') as f:
        if prepend_query: f.write('>query\n%s\n' % query)
        else: assert ''.join(letters[0]) == query, 'first paired row is not the query'
        for r in range(msa.shape[0]):
            row = letters[r]
            if dele[r].any():
                row = [('x' * int(d) + c) if d > 0 else c for c, d in zip(row, dele[r])]
            f.write('>%s\n%s\n' % ('query' if (r == 0 and not prepend_query) else '%s%d' % (tag, r), ''.join(row)))

def one(job):
    target, sa, sb = job
    t0 = time.time()
    from alphafold.common import residue_constants as rc
    from alphafold.data import feature_processing as fp, msa_pairing, pipeline_multimer as pm
    HH = [rc.ID_TO_HHBLITS_AA[i] for i in range(len(rc.ID_TO_HHBLITS_AA))]
    try:
        ss = [sa, sb]; chains = {}
        for cid, s in zip('AB', ss): chains[cid] = pm.convert_monomer_features(copy.deepcopy(load(s)), chain_id=cid)
        chains = pm.add_assembly_features(chains)
        fp.process_unmerged_features(chains)
        l = list(chains.values())
        pair = not fp._is_homomer_or_monomer(l)
        if pair:
            l = msa_pairing.create_paired_features(chains=l)
            l = msa_pairing.deduplicate_unpaired_sequences(l)
        l = fp.crop_chains(l, msa_crop_size=fp.MSA_CROP_SIZE, pair_msa_sequences=pair, max_templates=fp.MAX_TEMPLATES)
        ua, pa, nu = [], [], []
        for cid, s, ch in zip('AB', ss, l):
            u = '%s/%s.%s.unpaired.a3m' % (out, target, cid); n = int(ch['msa'].shape[0])
            first_is_query = n > 0 and ''.join(HH[i] for i in ch['msa'][0]) == s
            write(u, ch['msa'], ch['deletion_matrix'], s, 'u', not first_is_query, HH); ua.append(u); nu.append(n)
            if pair:
                p = '%s/%s.%s.paired.a3m' % (out, target, cid)
                write(p, ch['msa_all_seq'], ch['deletion_matrix_all_seq'], s, 'p', False, HH); pa.append(p)
        npair = int(l[0]['msa_all_seq'].shape[0]) if pair else 0
        return '\t'.join([target, str(len(sa) + len(sb)), sa + ':' + sb, ','.join(ua), ','.join(pa) if pa else '-', str(npair), str(nu[0]), str(nu[1]), '%.2f' % (time.time() - t0)])
    except Exception as e:
        return '\t'.join([target, str(len(sa) + len(sb)), sa + ':' + sb, 'EXPORT_FAILED', repr(e)[:200].replace('\t', ' '), '0', '0', '0', '%.2f' % (time.time() - t0)])

if __name__ == '__main__':
    jobs = [(c[0], c[2], c[3]) for c in (l.rstrip('\n').split('\t') for l in open(lst)) if len(c) >= 4]
    with mp.Pool(workers) as pool:
        for line in pool.imap(one, jobs, chunksize=1):
            print(line, flush=True)
