#!/usr/bin/env python3
"""Batch driver for cf-af2: ONE resident server (weights loaded once) folds every pair, instead of one process a pair.

stdin: the lines of export_stream.py (target, L, seqA:seqB, unpaired a3m paths, paired a3m paths or '-', n_paired,
n_unpA, n_unpB, export_s). For each: cpp/featurise/af2-featurise writes the input directory (CPU), a job file is handed
to the server (`cf-af2 - --bundle=<dir> --warm=64,8,8,0 --serve=<jobs>`, the protocol of af3/src/common.cuh serveJobs:
<id>.job renamed into place, first line the input directory, then a flag a line; <id>.log, <id>.done), and the result
is read from the job's log. Featurising runs ahead of the folding on a thread, at most AHEAD jobs waiting.

  serve_driver.py <repo> <bundle> <scratch> <outdir> <tsv>
"""
import sys, os, re, subprocess, threading, queue, time, gzip, shutil
repo, bundle, scratch, outdir, tsv = sys.argv[1:6]
AHEAD = 6
FEAT = os.path.join(repo, 'cpp', 'featurise', 'af2-featurise')
FLAGS = ['--model=model_1_multimer_v3', '--seed=42', '--max-msa=508', '--max-extra=2048']
jobs = os.path.join(scratch, 'jobs'); os.makedirs(jobs, exist_ok=True); os.makedirs(outdir, exist_ok=True)
t_start = time.time()
slog = open(os.path.join(scratch, 'server.log'), 'w')
server = subprocess.Popen([os.path.join(repo, 'cf-af2'), '-', f'--bundle={bundle}', '--warm=64,8,8,0', f'--serve={jobs}'],
                          cwd=scratch, stdout=slog, stderr=subprocess.STDOUT)
q = queue.Queue(maxsize=AHEAD)

def feeder():
    for k, line in enumerate(sys.stdin):
        f = line.rstrip('\n').split('\t')
        target, L, seqs, ua, pa, npair, nua, nub, exps = f[:9]
        if ua == 'EXPORT_FAILED':
            q.put((k, target, L, npair, nua, nub, exps, None, 'EXPORT_FAILED', 0.0)); continue
        d = os.path.join(scratch, 'in', target); t0 = time.time()
        cmd = [FEAT, d, f'--bundle={bundle}', f'--sequence={seqs}', f'--a3m={ua}', *FLAGS] + ([f'--paired-a3m={pa}'] if pa != '-' else [])
        p = subprocess.run(cmd, capture_output=True, text=True)
        ft = time.time() - t0
        for x in (ua + ',' + pa).replace(':', ',').split(','):
            if x.endswith('.a3m'):
                try: os.unlink(x)
                except OSError: pass
        if p.returncode:
            q.put((k, target, L, npair, nua, nub, exps, None, 'FEATURISE_FAILED: ' + (p.stdout + p.stderr).strip()[-300:], ft)); continue
        job = os.path.join(jobs, f'{k:07d}')
        open(job + '.tmp', 'w').write('\n'.join([d, f'--out={outdir}/{target}.pdb', '--recycles=3']) + '\n')
        os.rename(job + '.tmp', job + '.job')
        q.put((k, target, L, npair, nua, nub, exps, job, '', ft))
    q.put(None)

threading.Thread(target=feeder, daemon=True).start()
out = open(tsv, 'w')
out.write('target\tL\tn_paired\tn_unpA\tn_unpB\texport_s\trc\tfold_ms\tgap_s\tmsa_rows\textra_rows\tplddt\tptm\tiptm\tfeaturise_s\n'); out.flush()
last = time.time(); n = bad = 0
while True:
    item = q.get()
    if item is None: break
    k, target, L, npair, nua, nub, exps, job, err, ft = item
    rc, said = err, ''
    if job:
        while not os.path.exists(job + '.done'):
            if server.poll() is not None:
                print(f'the server exited ({server.returncode}) at {target}:\n' + open(slog.name).read()[-1500:], flush=True); sys.exit(2)
            time.sleep(0.005)
        rc = open(job + '.done').read().strip()
        said = open(job + '.log', errors='replace').read() if os.path.exists(job + '.log') else ''
    now = time.time(); gap = now - last; last = now
    h = re.search(r'AF2 multimer:.* (\d+) MSA rows, (\d+) extra', said)
    f = re.search(r'mean pLDDT ([0-9.]+) +pTM ([0-9.]+) +ipTM ([0-9.]+).*\((\d+) passes, ([0-9.]+) ms\)', said)
    ok = rc == '0' and f
    out.write('\t'.join([target, L, npair, nua, nub, exps, rc.split(':')[0], f.group(5) if f else 'NA', f'{gap:.2f}',
                         h.group(1) if h else 'NA', h.group(2) if h else 'NA', *(f.group(1, 2, 3) if f else ('NA',) * 3), f'{ft:.2f}']) + '\n'); out.flush()
    n += 1
    if not ok:
        bad += 1; open(os.path.join(os.path.dirname(tsv), f'FAILED_{target}.log'), 'w').write((said or err) + '\n')
    if n <= 3: print(f'--- {target} rc={rc}\n{said[-700:]}', flush=True)
    c = f'{outdir}/{target}_confidences.json'
    if os.path.exists(c):
        with open(c, 'rb') as a, gzip.open(c + '.gz', 'wb') as b: shutil.copyfileobj(a, b)
        os.unlink(c)
    if job:
        shutil.rmtree(os.path.join(scratch, 'in', target), ignore_errors=True)
        for e in ('.done', '.log'):
            try: os.unlink(job + e)
            except OSError: pass
open(os.path.join(jobs, '~quit.tmp'), 'w').write('quit\n'); os.rename(os.path.join(jobs, '~quit.tmp'), os.path.join(jobs, '~quit.job'))
try: server.wait(timeout=120)
except subprocess.TimeoutExpired: server.kill()
print(f'served: {n - bad} folded, {bad} failed, {time.time() - t_start:.1f} s in all (server start included); server exit {server.returncode}', flush=True)
print('server log tail:\n' + open(slog.name).read()[-600:], flush=True)
