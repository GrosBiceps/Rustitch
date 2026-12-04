"""Compare a Rust HTML report with the C# golden one, ignoring only the volatile parts
(generation timestamp, version string). Usage: compare_html.py <rust_dir> <golden_dir> [max_report]"""
import os, re, sys

def norm(b):
    s = b.decode('utf-8', errors='replace')
    s = re.sub(r"<p>Generated at [^<]*</p>", "<p>Generated at TIMESTAMP</p>", s)
    s = re.sub(r"<span class='version'>[^<]*</span>", "<span class='version'>VERSION</span>", s)
    s = re.sub(r"<p class='rustitch'>.*?</p>", "", s)
    return s

def first_diff(a, b):
    n = min(len(a), len(b))
    i = next((k for k in range(n) if a[k] != b[k]), n)
    return i

rust, gold = sys.argv[1], sys.argv[2]
limit = int(sys.argv[3]) if len(sys.argv) > 3 else 5
files = ['report.html'] + [os.path.join('report', d, f) for d in ['reads', 'templates', 'recombined-templates'] for f in sorted(os.listdir(os.path.join(gold, 'report', d)))]
ok, bad, shown = 0, [], 0
for f in files:
    pa, pb = os.path.join(rust, f), os.path.join(gold, f)
    if not os.path.exists(pa):
        bad.append(f + ' (missing)'); continue
    a, b = norm(open(pa, 'rb').read()), norm(open(pb, 'rb').read())
    if a == b:
        ok += 1
    else:
        bad.append(f)
        if shown < limit:
            i = first_diff(a, b); shown += 1
            print(f"--- {f} @ {i}\n RUST: {a[max(0,i-150):i+150]!r}\n GOLD: {b[max(0,i-150):i+150]!r}\n")
print(f"identical {ok}/{len(files)}; differing {len(bad)}")
by = {}
for f in bad: by.setdefault(f.split(os.sep)[1] if os.sep in f else f, 0); by[f.split(os.sep)[1] if os.sep in f else f] += 1
print(by)
