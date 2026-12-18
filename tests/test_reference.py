"""
Checks the notebook against the examples in the 1978 and 1980 papers, and against the
papers' own recurrence on random sequences.

Uses the notebook's custom_weights and wobble_pairs parameters through run_variant().
"""
import random

import pytest

from validation import paper_data as P
from validation.reference import paper_nussinov
from validation.utils import (WATSON_CRICK, pairs_from_dotbracket, run_variant,
                              structure_score, validity_errors, variant)

PAPER_MODEL = dict(weighted=False, allow_wobble=False)  # unit weights, Watson-Crick only
ALL_VARIANTS = [(w, a) for w in (True, False) for a in (True, False)]


def test_fixtures_are_self_consistent():
    assert P.check_fixtures()


def test_reference_reproduces_1980_table1():
    M, K, E = paper_nussinov(P.SEQ_1980, min_loop=0)
    assert M[1][25] == P.MAX_PAIRS_1980
    for j, column in P.TABLE1_M.items():
        for i, value in enumerate(column, start=1):
            assert M[i][j] == value, f"M({i},{j})"
    for (i, j), k in P.TABLE1_K_CIRCLED.items():
        assert K[i][j] == k, f"K({i},{j})"
    assert E == P.PAIRS_1980_TABLE


def test_printed_pair_list_differs_from_table_in_one_pair():
    assert set(P.PAIRS_1980_TEXT) - set(P.PAIRS_1980_TABLE) == {(13, 24)}
    assert set(P.PAIRS_1980_TABLE) - set(P.PAIRS_1980_TEXT) == {(4, 13)}


def test_notebook_reproduces_1980_table1(nussinov):
    _, N, _ = run_variant(nussinov, P.SEQ_1980, 0, **PAPER_MODEL)
    assert N[0][24] == P.MAX_PAIRS_1980
    for j, column in P.TABLE1_M.items():
        for i, value in enumerate(column, start=1):
            assert N[i - 1][j - 1] == value, f"M({i},{j})"


def test_notebook_1980_structure_is_valid_and_optimal(nussinov):
    structure, _, pairs = run_variant(nussinov, P.SEQ_1980, 0, **PAPER_MODEL)
    assert validity_errors(P.SEQ_1980, pairs, WATSON_CRICK, 0) == []
    assert len(pairs) == P.MAX_PAIRS_1980
    assert pairs_from_dotbracket(structure) == pairs


def test_default_weights_triple_the_1980_score(nussinov):
    # Every legal pair in this sequence is G-C (weight 3), so the default score is 3 * 12.
    _, N, _ = nussinov(P.SEQ_1980, 0, return_tables=True)
    assert N[0][24] == 3 * P.MAX_PAIRS_1980


def test_1978_fig1_maximum_matching_size(nussinov):
    seq = P.SEQ_1978_FIG1
    _, N, _ = run_variant(nussinov, seq, 1, **PAPER_MODEL)
    assert N[0][16] == P.MMS_1978_FIG1
    M, _, E = paper_nussinov(seq, min_loop=1)
    assert M[1][17] == P.MMS_1978_FIG1
    assert validity_errors(seq, {(i - 1, j - 1) for i, j in E}, WATSON_CRICK, 1) == []


def test_1978_fig1_closed_loop(nussinov):
    # The 1978 example is a closed loop, so the first and last vertices are neighbors and
    # cannot pair. The reference handles that, and the best score is still 7.
    seq = P.SEQ_1978_FIG1
    M, _, E = paper_nussinov(seq, min_loop=1, circular=True)
    assert M[1][17] == P.MMS_1978_FIG1
    pairs = {(i - 1, j - 1) for i, j in E}
    assert validity_errors(seq, pairs, WATSON_CRICK, 1, circular=True) == []
    # Our function treats the sequence as a line, so it gets the same score but may use the
    # first/last pair. We only check the score here, and the notebook reports the pair.
    _, N, _ = run_variant(nussinov, seq, 1, **PAPER_MODEL)
    assert N[0][16] == M[1][17]


def test_circular_option_only_blocks_first_last_pair():
    assert paper_nussinov("GC", 0)[0][1][2] == 1
    assert paper_nussinov("GC", 0, circular=True)[0][1][2] == 0
    assert paper_nussinov("GCGC", 0)[0][1][4] == 2      # linear: (1,2) and (3,4), or (1,4) and (2,3)
    assert paper_nussinov("GCGC", 0, circular=True)[0][1][4] == 2


@pytest.mark.parametrize("weighted,wobble", ALL_VARIANTS)
def test_every_dp_cell_matches_reference(nussinov, weighted, wobble):
    allowed, weight = variant(weighted, wobble)
    rng = random.Random(7 + 2 * weighted + wobble)
    for min_loop in (0, 1, 3):
        for _ in range(8):
            n = rng.randint(1, 60)
            seq = "".join(rng.choice("ACGU") for _ in range(n))
            _, N, pairs = run_variant(nussinov, seq, min_loop, weighted, wobble)
            M, _, _ = paper_nussinov(seq, min_loop, allowed, weight)
            for i in range(n):
                for j in range(i, n):
                    assert N[i][j] == M[i + 1][j + 1], (seq, min_loop, i, j)
            assert validity_errors(seq, pairs, allowed, min_loop) == []
            assert structure_score(seq, pairs, weight) == N[0][n - 1]


# ---------------------------------------------------------------------------
# The reference solver is checked on its own terms too: its structure must be a legal
# structure, and re-adding up its pair scores must give the DP score. These checks don't
# use the notebook at all.
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("weighted,wobble", ALL_VARIANTS)
@pytest.mark.parametrize("min_loop", [0, 1, 3])
def test_reference_traceback_is_feasible_and_rescored(weighted, wobble, min_loop):
    allowed, weight = variant(weighted, wobble)
    rng = random.Random(1000 * min_loop + 10 * weighted + wobble)
    for _ in range(25):
        s = "".join(rng.choice("ACGU") for _ in range(rng.randint(1, 60)))
        M, _, E = paper_nussinov(s, min_loop, allowed, weight)
        pairs = {(i - 1, j - 1) for i, j in E}
        assert len(pairs) == len(E), "a pair was reported twice"
        assert validity_errors(s, pairs, allowed, min_loop) == [], s
        assert structure_score(s, pairs, weight) == M[1][len(s)], s


def test_reference_circular_traceback_is_feasible_and_rescored():
    for seq in [P.SEQ_1978_FIG1, "GCGCGCGCGC", "GGGGCCCCGGGGCCCC"]:
        M, _, E = paper_nussinov(seq, 1, circular=True)
        pairs = {(i - 1, j - 1) for i, j in E}
        assert validity_errors(seq, pairs, WATSON_CRICK, 1, circular=True) == []
        assert structure_score(seq, pairs) == M[1][len(seq)]


def test_dotbracket_parser_rejects_unsupported_characters():
    assert pairs_from_dotbracket("((..))-.") == {(0, 5), (1, 4)}
    for bad in ["((..[[))]]", "(.a.)", "(..>)"]:
        with pytest.raises(ValueError):
            pairs_from_dotbracket(bad)
    for unbalanced in ["(()", "())"]:
        with pytest.raises(ValueError):
            pairs_from_dotbracket(unbalanced)