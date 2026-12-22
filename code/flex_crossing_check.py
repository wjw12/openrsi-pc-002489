"""
Joint momentum and frequency check of the FLEX crossing lambda_d = 1
(U=4, t'=-0.2, n=0.875). Uses solve_flex from sc_flex_2d.py unchanged, with the
same mixing and iteration limit as the low-temperature points of the submission.
Writes data/flex_crossing_check.json after every point, and skips points already there.
Ten points (five grids) are stored. The two largest grids, 64x64 with 2048 frequencies and
128x128 with 512, were not completed: the job was killed at its memory limit and was not rerun.
Running this script computes the missing points one at a time.
"""
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from sc_flex_2d import solve_flex

OUT = pathlib.Path(__file__).resolve().parent.parent / "data" / "flex_crossing_check.json"
GRIDS = [(32, 512), (32, 1024), (32, 2048), (64, 512), (64, 1024), (64, 2048), (128, 512)]
TEMPS = [0.025, 0.020]


def run(job):
    Nk, Nw, T = job
    return solve_flex(Nk=Nk, Nw=Nw, U=4.0, tp=-0.20, target_n=0.875, T=T,
                      max_iter=150, mix=0.15, use_tail_subtraction=True)


if __name__ == "__main__":
    rows = json.loads(OUT.read_text()) if OUT.exists() else []
    done = {(r["Nk"], r["Nw"], r["T"]) for r in rows}
    jobs = [(k, w, T) for k, w in GRIDS for T in TEMPS if (k, w, T) not in done]
    for job in jobs:
        rows.append(run(job))
        print(rows[-1], flush=True)
        rows.sort(key=lambda r: (r["Nk"], r["Nw"], -r["T"]))
        OUT.write_text(json.dumps(rows, indent=1) + "\n")
