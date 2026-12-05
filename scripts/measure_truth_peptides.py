"""Proxy accuracy for sets without a known antibody sequence: database-confirmed (Sage, target) peptides that map
to immunoglobulins, found exactly (I=L) in the recombined chains, and the chain fraction they cover.
Usage: measure_truth_peptides.py <measure_root> <set>=<igpipe_run_dir> ..."""
import csv, glob, os, re, sys
sys.path.insert(0, os.path.dirname(__file__))
from compare_expected import fasta

root = sys.argv[1]
modes = [m for m in ['stitch', 'combined', 'casscores', 'all'] if os.path.isdir(os.path.join(root, m))]
print('| Set | ' + ' | '.join(f'{m} peptides / coverage' for m in modes) + ' |'); print('|---' * (len(modes) + 1) + '|')
for arg in sys.argv[2:]:
    name, run = arg.split('=', 1)
    peps = set()
    for f in glob.glob(os.path.join(run, 'benchmark', 'psm_eval_*.tsv')):
        for row in csv.DictReader(open(f, encoding='utf-8'), delimiter='\t'):
            if row.get('label') == '1' and re.search(r'Ig|IG[HKL]|Homo|Mus', row['proteins']):
                peps.add(re.sub(r'\[[^\]]*\]', '', row['peptide']).replace('I', 'L'))
    cells = []
    for m in modes:
        rec = fasta(os.path.join(root, m, name, 'rec.fasta'))
        chains = [s.replace('I', 'L') for k, s in rec.items() if k.startswith('REC-')]
        found = {p for p in peps if any(p in c for c in chains)}
        covered = sum(sum(1 for i in range(len(c)) if any(c.find(p) != -1 and any(c[j:j+len(p)] == p and j <= i < j + len(p) for j in [c.find(p)]) for p in found)) for c in chains)
        total = sum(len(c) for c in chains)
        cells.append(f'{len(found)} / {covered / total:.1%}')
    print(f'| {name} ({len(peps)} Ig peptides) | ' + ' | '.join(cells) + ' |')
