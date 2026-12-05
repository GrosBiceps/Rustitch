"""Summarises target/measure/<mode>/<set>: errors vs benchmark/expected.fasta (best recombined chain, local
alignment) and residues changed compared to the Stitch behaviour, for recombined and TemplateMatching consensus."""
import os, sys
sys.path.insert(0, os.path.dirname(__file__))
from compare_expected import fasta, local_identity  # noqa

ROOT = os.path.join(os.path.dirname(__file__), '..', 'target', 'measure')
exp = fasta(os.path.join(os.path.dirname(__file__), '../../benchmark/expected.fasta'))

def lev(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]

modes = [m for m in ['stitch', 'combined', 'joindoc', 'spanend', 'gapext', 'casscores', 'all'] if os.path.isdir(os.path.join(ROOT, m))]
sets = sorted(os.listdir(os.path.join(ROOT, 'stitch')))
print('## Errors vs expected (residues of the expected chain not matched by the best recombined chain)\n')
print('| Chain | ' + ' | '.join(modes) + ' |'); print('|---' * (len(modes) + 1) + '|')
tot = {m: 0 for m in modes}
for s in sets:
    for chain in ['HC', 'LC']:
        e = exp.get(f'{s}_{chain}')
        if not e: continue
        row = []
        for m in modes:
            rec = fasta(os.path.join(ROOT, m, s, 'rec.fasta'))
            ident = max(local_identity(e, r) for r in rec.values())
            err = round((1 - ident) * len(e)); tot[m] += err
            row.append(str(err))
        print(f'| {s} {chain} | ' + ' | '.join(row) + ' |')
print('| **total** | ' + ' | '.join(f'**{tot[m]}**' for m in modes) + ' |')
print('\n## Residues changed compared to the Stitch behaviour (Levenshtein, summed over sequences)\n')
print('| Set | output | ' + ' | '.join(modes[1:]) + ' |'); print('|---' * (len(modes) + 1) + '|')
for s in sets:
    for f in ['rec.fasta', 'tm.fasta']:
        base = fasta(os.path.join(ROOT, 'stitch', s, f))
        row = []
        for m in modes[1:]:
            other = fasta(os.path.join(ROOT, m, s, f))
            row.append(str(sum(lev(base[k], other.get(k, '')) for k in base if base[k] != other.get(k))))
        print(f'| {s} | {f} | ' + ' | '.join(row) + ' |')
