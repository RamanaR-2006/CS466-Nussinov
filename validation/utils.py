"""
Shared helpers for validation. No Nussinov algorithm code is placed here.

All base-pair sets use 0-based (i, j) with i < j, the same convention as the notebook's
nussinov(..., return_seq_pairs=True). The paper fixtures and reference.py use 1-based indices.
"""
import ast
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
NOTEBOOK = REPO_ROOT / "Nussinov.ipynb"

# ---------------------------------------------------------------------------
# Pairing rules (must mirror the notebook's defaults)
# ---------------------------------------------------------------------------
WATSON_CRICK = frozenset({"GC", "CG", "AU", "UA"})
WOBBLE = frozenset({"GU", "UG"})
NOTEBOOK_WEIGHTS = {"GC": 3, "CG": 3, "AU": 2, "UA": 2, "GU": 1, "UG": 1}


UNIT_WEIGHTS = {(p[0], p[1]): 1 for p in WATSON_CRICK | WOBBLE}


def variant(weighted=True, allow_wobble=True):
    """Return (allowed_pairs, weight_fn) for a nussinov() variant.

    weighted=False means every allowed pair scores 1 (the model in the 1978 and 1980 papers).
    """
    allowed = (WATSON_CRICK | WOBBLE) if allow_wobble else WATSON_CRICK
    if weighted:
        return allowed, (lambda a, b: NOTEBOOK_WEIGHTS[a + b])
    return allowed, (lambda a, b: 1)


# ---------------------------------------------------------------------------
# Loading nussinov() out of Nussinov.ipynb without running the notebook
# ---------------------------------------------------------------------------
def load_notebook_functions(notebook_path=NOTEBOOK):
    """Execute only the top-level imports and def/class statements of every code cell.

    Plots, prints and the bpRNA run are skipped. Imports that fail (for example matplotlib
    on a machine without it) are ignored, since nussinov() itself needs none of them.
    """
    nb = json.loads(Path(notebook_path).read_text())
    ns = {"__name__": "nussinov_notebook"}
    for cell in nb["cells"]:
        if cell["cell_type"] != "code":
            continue
        try:
            tree = ast.parse("".join(cell["source"]))
        except SyntaxError:  # cells containing IPython magics
            continue
        for node in tree.body:
            if isinstance(node, (ast.Import, ast.ImportFrom)):
                guard = ImportError
            elif isinstance(node, (ast.FunctionDef, ast.ClassDef)):
                guard = ()
            else:
                continue
            code = compile(ast.Module(body=[node], type_ignores=[]), str(notebook_path), "exec")
            try:
                exec(code, ns)
            except guard:
                pass
    return ns


def load_nussinov(notebook_path=NOTEBOOK):
    ns = load_notebook_functions(notebook_path)
    if "nussinov" not in ns:
        raise KeyError(f"nussinov() is not defined in {notebook_path}")
    return ns["nussinov"]


def run_variant(nussinov, seq, min_loop, weighted=True, allow_wobble=True):
    """Call the notebook's nussinov() for one variant and return (structure, N, pairs).

    Maps our two switches onto the notebook's parameters: custom_weights (None = the
    3/2/1 defaults) and wobble_pairs. The notebook returns either the tables or the pair
    set, not both, so this calls it twice; both calls are deterministic.
    """
    kwargs = {"custom_weights": None if weighted else UNIT_WEIGHTS,
              "wobble_pairs": allow_wobble}
    structure, N, _ = nussinov(seq, min_loop, return_tables=True, **kwargs)
    _, pairs = nussinov(seq, min_loop, return_seq_pairs=True, **kwargs)
    return structure, N, pairs


# ---------------------------------------------------------------------------
# Structures
# ---------------------------------------------------------------------------
def pairs_from_dotbracket(structure):
    """Parse '(' and ')' into a set of 0-based pairs. '.' and '-' mean unpaired (bpRNA uses
    '.', the notebook uses '-'). Anything else, such as the '[' ']' of a pseudoknot, raises
    ValueError instead of being read as unpaired. Unbalanced brackets also raise ValueError."""
    stack, pairs = [], set()
    for idx, ch in enumerate(structure):
        if ch == "(":
            stack.append(idx)
        elif ch == ")":
            if not stack:
                raise ValueError(f"unmatched ')' at position {idx}")
            pairs.add((stack.pop(), idx))
        elif ch not in ".-":
            raise ValueError(f"unsupported structure character {ch!r} at position {idx}")
    if stack:
        raise ValueError(f"unmatched '(' at position {stack[-1]}")
    return pairs


def pairs_to_dotbracket(pairs, n, unpaired="-"):
    chars = [unpaired] * n
    for i, j in pairs:
        chars[i], chars[j] = "(", ")"
    return "".join(chars)


def validity_errors(seq, pairs, allowed=WATSON_CRICK | WOBBLE, min_loop=0, circular=False):
    """Return a list of human-readable problems; an empty list means the structure is valid.

    Checks: 0 <= i < j < n, at least min_loop unpaired bases inside each pair, only allowed
    base pairs, every base in at most one pair, and no two pairs crossing (no pseudoknots).
    With circular=True, the pair of the first and last bases is also an error, since they are
    neighbors on a closed loop (the 1978 example).
    """
    seq = seq.upper().replace("T", "U")
    errors, owner = [], {}
    for i, j in pairs:
        if not 0 <= i < j < len(seq):
            errors.append(f"({i},{j}) is out of range or not i<j")
            continue
        if j - i - 1 < min_loop:
            errors.append(f"({i},{j}) closes a loop of only {j - i - 1} unpaired bases")
        if circular and (i, j) == (0, len(seq) - 1):
            errors.append(f"({i},{j}) pairs the first and last bases, which are neighbors on a closed loop")
        if seq[i] + seq[j] not in allowed:
            errors.append(f"({i},{j}) pairs {seq[i]}{seq[j]}, which is not allowed")
        for base in (i, j):
            if base in owner:
                errors.append(f"base {base} is in both {owner[base]} and ({i},{j})")
            owner[base] = (i, j)
    ordered = sorted(pairs)
    for a, (i, j) in enumerate(ordered):
        for k, l in ordered[a + 1:]:
            if i < k < j < l:
                errors.append(f"({i},{j}) and ({k},{l}) cross")
    return errors


def structure_score(seq, pairs, weight=lambda a, b: 1):
    seq = seq.upper().replace("T", "U")
    return sum(weight(seq[i], seq[j]) for i, j in pairs)


# ---------------------------------------------------------------------------
# Accuracy metrics, computed on base pairs
# ---------------------------------------------------------------------------
def confusion(predicted, truth):
    """(tp, fp, fn) for two sets of pairs."""
    predicted, truth = set(predicted), set(truth)
    return len(predicted & truth), len(predicted - truth), len(truth - predicted)


def scores(tp, fp, fn):
    """PPV, sensitivity and F1 from counts. Pass summed counts for a pooled (micro) score,
    or one sequence's counts for a per-sequence score. A zero denominator gives 0.0."""
    ppv = tp / (tp + fp) if tp + fp else 0.0
    sens = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * tp / (2 * tp + fp + fn) if 2 * tp + fp + fn else 0.0
    return {"ppv": ppv, "sensitivity": sens, "f1": f1, "tp": tp, "fp": fp, "fn": fn}
