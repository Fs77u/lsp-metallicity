import sys, subprocess, pathlib
R, focus = sys.argv[1], sys.argv[2]
here = pathlib.Path(__file__).resolve().parents[1]
t = (here/'rounds/template.md').read_text().replace('{{ROUND}}', R).replace('{{FOCUS}}', focus)
p = here/f'rounds/round{R}_prompt.md'; p.write_text(t)
import time
for attempt in range(8):
    out = subprocess.run([sys.executable, 'gemini_client.py', str(p), '--tag', f'mech_round{R}'], cwd=here, capture_output=True, text=True)
    if out.returncode == 0 or ('503' not in out.stderr and '429' not in out.stderr): break
    time.sleep(30 * (attempt + 1))
(here/f'rounds/round{R}_answer.md').write_text(out.stdout + ('\nSTDERR:\n'+out.stderr[-2000:] if out.returncode else ''))
print(out.returncode, len(out.stdout))
