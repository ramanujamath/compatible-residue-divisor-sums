"""Run every verification script, write logs/<name>.log and logs/SUMMARY.txt."""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = [
    "check_mean_term.py",
    "check_kloosterman.py",
    "check_counting.py",
    "check_voronoi.py",
    "check_exponents.py",
    "check_theorem1.py",
]

os.makedirs(os.path.join(HERE, "logs"), exist_ok=True)
summary = []
all_ok = True
for s in SCRIPTS:
    t0 = time.time()
    p = subprocess.run([sys.executable, s], cwd=HERE, capture_output=True, text=True)
    dt = time.time() - t0
    out = p.stdout + (("\n--- stderr ---\n" + p.stderr) if p.stderr else "")
    with open(os.path.join(HERE, "logs", s.replace(".py", ".log")), "w") as f:
        f.write(out)
    last = [ln for ln in p.stdout.splitlines() if "checks passed" in ln]
    line = f"{s:24s} {'OK  ' if p.returncode == 0 else 'FAIL'} {last[-1] if last else '(no summary)'}  [{dt:.1f} s]"
    print(line, flush=True)
    summary.append(line)
    all_ok &= p.returncode == 0
summary.append("ALL CHECKS PASSED" if all_ok else "SOME CHECKS FAILED")
with open(os.path.join(HERE, "logs", "SUMMARY.txt"), "w") as f:
    f.write("\n".join(summary) + "\n")
print(summary[-1])
sys.exit(0 if all_ok else 1)
