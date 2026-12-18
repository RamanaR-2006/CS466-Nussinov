"""
Checks that nussinov() gives the same output with its default settings as it did before the
custom_weights and wobble_pairs options were added.

The baseline file (baseline_default_outputs.json) stores the exact structure and score for 406
inputs: the notebook examples, the paper sequences, random sequences and 100 bpRNA sequences.
The structure is stored as well as the score because the bpRNA results depend on which optimal
structure the traceback picks, not only on its score. Only the original call signature is used
here, so the test works with or without the new options.

If the default behavior is ever changed on purpose, record a new baseline with:

    python tests/test_regression.py
"""
import json
import os
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from validation import paper_data  # noqa: E402
from validation.utils import load_nussinov, pairs_from_dotbracket  # noqa: E402

BASELINE_FILE = HERE / "baseline_default_outputs.json"
DATA_DIR = HERE.parent / "dbnFiles_noPseudoknots"



def build_inputs():
    cases = [("notebook_example", s, 3) for s in ["GGGAAAUCC", "GCACGACG", "AUGGCCAUAGGCCAUGC"]]
    cases.append(("notebook_example", "GGGAAAUCC", 0))
    cases.append(("paper_1980_table1", paper_data.SEQ_1980, 0))
    cases.append(("paper_1978_fig1", paper_data.SEQ_1978_FIG1, 1))
    rng = random.Random(466)
    for min_loop in (0, 1, 3):
        for _ in range(100):
            n = rng.randint(1, 80)
            cases.append(("random", "".join(rng.choice("ACGU") for _ in range(n)), min_loop))
    picked = 0
    for name in sorted(os.listdir(DATA_DIR)):
        seq = (DATA_DIR / name).read_text().split("\n")[3]
        if len(seq) <= 120:
            cases.append((f"bpRNA:{name}", seq, 3))
            picked += 1
        if picked == 100:
            break
    return cases


def run_current(nussinov, seq, min_loop):
    structure, N, _ = nussinov(seq, min_loop, return_tables=True)
    _, pairs = nussinov(seq, min_loop, return_seq_pairs=True)
    assert set(pairs) == pairs_from_dotbracket(structure), "pairs and dot-bracket disagree"
    return {"structure": structure, "score": N[0][len(seq) - 1] if seq else 0}


def make_baseline():
    nussinov = load_nussinov()
    records = [{"label": label, "seq": seq, "min_loop": min_loop,
                **run_current(nussinov, seq, min_loop)}
               for label, seq, min_loop in build_inputs()]
    BASELINE_FILE.write_text(json.dumps({"cases": records}, separators=(",", ":")))
    print(f"wrote {len(records)} cases to {BASELINE_FILE}")


def test_defaults_unchanged(nussinov):
    assert BASELINE_FILE.exists(), "baseline file is missing; create it with `python tests/test_regression.py`"
    cases = json.loads(BASELINE_FILE.read_text())["cases"]
    changed = []
    for rec in cases:
        got = run_current(nussinov, rec["seq"], rec["min_loop"])
        if got["structure"] != rec["structure"] or got["score"] != rec["score"]:
            changed.append((rec["label"], rec["min_loop"], rec["seq"]))
    assert not changed, f"{len(changed)}/{len(cases)} outputs changed, first: {changed[:3]}"


if __name__ == "__main__":
    make_baseline()
