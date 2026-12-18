"""
Brute-force verification: for each sampled short sequence, compare the DP score with the
maximum found by independently enumerating every structure allowed by this model. Check
that the structure nussinov() returns is valid and achieves that score.

Uses the notebook's custom_weights and wobble_pairs parameters through run_variant().
"""
import random

import pytest

from validation.reference import brute_force
from validation.utils import (pairs_from_dotbracket, run_variant, structure_score,
                              validity_errors, variant)

MOTZKIN = [1, 1, 2, 4, 9, 21, 51, 127, 323, 835, 2188, 5798]


def test_brute_force_counts_match_motzkin_numbers():
    # With one letter that pairs with itself and min_loop = 0, the structures on n bases
    # are exactly the non-crossing partial matchings, counted by the Motzkin numbers.
    for n, expected in enumerate(MOTZKIN):
        _, count, _ = brute_force("A" * n, 0, allowed={"AA"})
        assert count == expected, n


def test_brute_force_known_scores():
    wc = {"GC", "CG", "AU", "UA"}
    assert brute_force("GGGAAAUCC", 3, wc)[0] == 2                          # G-C, G-C only
    assert brute_force("GGGAAAUCC", 3, wc | {"GU", "UG"})[0] == 3           # plus the G-U wobble
    assert brute_force("AAAA", 0, {"GC", "CG"})[0] == 0                     # nothing can pair
    assert brute_force("GC", 0, {"GC", "CG"})[0] == 1
    assert brute_force("GC", 1, {"GC", "CG"})[0] == 0                       # loop too short


def _check(nussinov, seq, min_loop, weighted, wobble):
    allowed, weight = variant(weighted, wobble)
    n = len(seq)
    best, _, _ = brute_force(seq, min_loop, allowed, weight)
    structure, N, pairs = run_variant(nussinov, seq, min_loop, weighted, wobble)
    ctx = (seq, min_loop, weighted, wobble)
    assert N[0][n - 1] == best, ctx
    assert validity_errors(seq, pairs, allowed, min_loop) == [], ctx
    assert structure_score(seq, pairs, weight) == best, ctx
    assert pairs_from_dotbracket(structure) == pairs, ctx


@pytest.mark.parametrize("weighted", [True, False])
@pytest.mark.parametrize("wobble", [True, False])
@pytest.mark.parametrize("min_loop", [0, 1, 2, 3])
def test_dp_equals_brute_force(nussinov, weighted, wobble, min_loop):
    rng = random.Random(1000 * min_loop + 10 * weighted + wobble)
    for _ in range(25):
        n = rng.randint(1, 12)
        seq = "".join(rng.choice("ACGU") for _ in range(n))
        _check(nussinov, seq, min_loop, weighted, wobble)


def test_dp_equals_brute_force_at_length_14(nussinov):
    rng = random.Random(14)
    for _ in range(4):
        seq = "".join(rng.choice("ACGU") for _ in range(14))
        for min_loop in (0, 3):
            _check(nussinov, seq, min_loop, True, True)


def test_edge_cases(nussinov):
    assert nussinov("") == ""
    assert nussinov("A", 0) == "-"
    assert nussinov("GC", 0) == "()"
    assert nussinov("GC", 3) == "--"                      # loop too short to close
    assert nussinov("GGGG", 0) == "----"                  # no complementary bases
    assert nussinov("NNNNNNNN", 0) == "-" * 8             # unknown letters never pair
    assert nussinov("GGGAAAUCC", 10) == "-" * 9           # min_loop larger than n
    assert nussinov("GGGAAATCC", 3) == nussinov("GGGAAAUCC", 3)   # DNA T is read as U
    assert nussinov("gggaaaucc", 3) == nussinov("GGGAAAUCC", 3)   # lowercase is accepted
    # GU is allowed by default and excluded when wobble_pairs=False
    assert nussinov("GU", 0) == "()"
    assert nussinov("GU", 0, wobble_pairs=False) == "--"


@pytest.mark.parametrize("weighted,wobble", [(w, a) for w in (True, False) for a in (True, False)])
def test_reference_matches_brute_force(weighted, wobble):
    # The reference solver is compared with brute force directly, without going through the notebook.
    from validation.reference import paper_nussinov
    allowed, weight = variant(weighted, wobble)
    rng = random.Random(77)
    for min_loop in (0, 1, 2, 3):
        for _ in range(15):
            s = "".join(rng.choice("ACGU") for _ in range(rng.randint(1, 11)))
            M, _, _ = paper_nussinov(s, min_loop, allowed, weight)
            assert M[1][len(s)] == brute_force(s, min_loop, allowed, weight)[0], (s, min_loop)