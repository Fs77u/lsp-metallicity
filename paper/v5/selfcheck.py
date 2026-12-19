"""Mechanical self-check for paper/main.tex (run before every PDF)."""
import re, sys, hashlib, collections
src = open(sys.argv[1]).read()
log = open(sys.argv[2]).read() if len(sys.argv) > 2 else ""
body = re.sub(r'(?<!\\)%.*', '', src)
out = []
# 1 duplicate sentences (>=60 chars)
sents = re.split(r'(?<=[.!?])\s+', re.sub(r'\s+', ' ', body))
cnt = collections.Counter(s.strip() for s in sents if len(s.strip()) >= 60)
dups = [s for s, c in cnt.items() if c > 1]
out.append(f"[1] duplicate sentences: {len(dups)}")
for s in dups: out.append("    DUP: " + s[:140])
# 2 labels and refs
labels = {}
sec = None
for m in re.finditer(r'\\(section|subsection|subsubsection|paragraph)\*?\{([^}]*)\}|\\label\{([^}]+)\}', body):
    if m.group(1) in ('section', 'subsection', 'subsubsection'): sec = m.group(2)
    elif m.group(3): labels[m.group(3)] = sec
refs = re.findall(r'\\ref\{([^}]+)\}', body)
missing = sorted(set(r for r in refs if r not in labels))
out.append(f"[2] refs: {len(refs)}, undefined labels: {missing}")
for m in re.finditer(r'(.{0,70})\\ref\{(sec:[^}]+|app:[^}]+)\}', body):
    out.append(f"    {m.group(2):14s} -> [{labels.get(m.group(2))}]  ...{m.group(1)[-70:]}")
# hard-coded section numbers
hard = re.findall(r'Sects?\.~?\s?\d[\d.–-]*', body)
out.append(f"[2b] hard-coded 'Sect. N': {hard}")
# 3 forbidden strings
pats = [r'[Vv]ersion[- ~]\d', r'\bv4', r'claude/', r'parallel analysis', r'\bearlier\b', r'[Pp]revious version',
        r'first external', r'second external', r'third external', r'referee', r'TODO', r'PLACEHOLDER', r'mentioned above']
for p in pats:
    hits = [(body[:m.start()].count('\n') + 1) for m in re.finditer(p, body)]
    out.append(f"[3] /{p}/: {len(hits)} lines {hits[:15]}")
# placeholders in raw (comments)
out.append("[3b] % markers: " + str(re.findall(r'%(EP2CLEAN|EP3PLACEHOLDER|EP3ROW|CONCL3)', src)))
# 5 latex log
if log:
    out.append("[5] LaTeX errors: %d, undefined: %d, multiply-defined: %d" % (
        len(re.findall(r'^!', log, re.M)), len(re.findall(r'undefined', log)), len(re.findall(r'multiply', log))))
# duplicate paragraph headings
heads = re.findall(r'\\paragraph\{([^}]*)\}|\\textbf\{([^}]{3,60})\}', body)
hc = collections.Counter((a or b).strip() for a, b in heads)
out.append("[4] repeated bold headings: " + str([h for h, c in hc.items() if c > 1]))
print("\n".join(out))
