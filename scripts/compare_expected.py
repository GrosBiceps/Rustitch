"""Compare recombined sequences (rec.fasta) of each set with benchmark/expected.fasta.
For every expected chain of the set, report the best local-alignment identity over the recombined templates.
Usage: python scripts/compare_expected.py <out_root> [suffix]   (folders <out_root>/<set><suffix>/rec.fasta)"""
import sys, os

def fasta(path):
    out, name = {}, None
    for line in open(path, encoding="utf-8").read().replace("\r", "").split("\n"):
        if line.startswith(">"):
            name = line[1:].split()[0]; out[name] = ""
        elif name:
            out[name] += line.strip()
    return out

def local_identity(a, b):
    # Smith-Waterman (match 2, mismatch -1, gap -2); identity = matches / len(expected)
    n, m = len(a), len(b)
    H = [[0] * (m + 1) for _ in range(n + 1)]; M = [[0] * (m + 1) for _ in range(n + 1)]
    best = (0, 0, 0)
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            eq = a[i-1] == b[j-1] or {a[i-1], b[j-1]} <= set("ILJ")
            cand = [(0, 0), (H[i-1][j-1] + (2 if eq else -1), M[i-1][j-1] + eq), (H[i-1][j] - 2, M[i-1][j]), (H[i][j-1] - 2, M[i][j-1])]
            H[i][j], M[i][j] = max(cand)
            if H[i][j] > best[0]: best = (H[i][j], M[i][j], i)
    return best[1] / len(a)

if __name__ == '__main__':
    exp = fasta(os.path.join(os.path.dirname(__file__), "../../benchmark/expected.fasta"))
    root, suffix = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else "")
    for s in ["1028", "107", "218_2", "227", "2489", "2771", "3576", "3597", "3634"]:
        p = os.path.join(root, s + suffix, "rec.fasta")
        if not os.path.exists(p): continue
        rec = fasta(p)
        for chain in ["HC", "LC"]:
            e = exp.get(f"{s}_{chain}")
            if e is None: print(f"{s} {chain}: not in expected.fasta"); continue
            best = max((local_identity(e, r), n) for n, r in rec.items())
            print(f"{s} {chain}: {best[0]*100:.1f}% identity (best: {best[1]})")
