"""Replace TODO markers in paper/main.tex. Usage: python paper/v4/fill_todo.py VALUES.json IN.tex OUT.tex
Keeps IN.tex (with markers) as the editable source; OUT.tex is what gets compiled."""
import json, sys, re
vals = json.load(open(sys.argv[1])); s = open(sys.argv[2]).read()
for k, v in vals.items():
    s = s.replace(k, v)
left = re.findall(r"TODO-[A-Za-z0-9-]+", s)
if left:
    print("unfilled:", sorted(set(left)))
open(sys.argv[3], "w").write(s)
