"""
Reference data transcribed from the original Nussinov papers.
All indices are 1-based, as in the papers.

[1] R. Nussinov, G. Pieczenik, J. R. Griggs, D. J. Kleitman (1978).
    Algorithms for Loop Matchings. SIAM J. Appl. Math. 35(1):68-82. doi:10.1137/0135006
[2] R. Nussinov, A. B. Jacobson (1980). Fast algorithm for predicting the secondary
    structure of single-stranded RNA. PNAS 77(11):6309-6313. doi:10.1073/pnas.77.11.6309

Transcription checked twice against 200 and 300 dpi renders of the scanned pages.
"""

# ---------------------------------------------------------------------------
# [2] p.6310-6311: 25-nucleotide worked example (Table 1, Fig. 4)
# Model: maximal matching, every pair weight 1 (G-C counted the same as A-U),
#        adjacent bases may pair (Table 1 fills p = 1 "between adjacent nucleotides"),
#        so min_loop = 0 in our notebook's convention.
# ---------------------------------------------------------------------------
SEQ_1980 = "CGGGCGGCCGGCCCCGGGCCGCGGC"

MAX_PAIRS_1980 = 12  # M(1,25), [2] p.6310

# The list of base pairs printed in the text under Table 1, in the paper's order.
PAIRS_1980_TEXT = [(3, 25), (1, 2), (14, 23), (13, 24), (17, 22), (7, 12),
                   (15, 16), (20, 21), (5, 6), (8, 11), (18, 19), (9, 10)]

# The base pairs read from the marked backtrack entries of K in Table 1, which also match Fig. 4.
# This list differs from the printed one in a single pair: it has (4, 13) where the printed
# list has (13, 24). The recurrence reproduces this version, so we compare against it.
# Both are valid 12-pair structures, so the score is the same either way.
PAIRS_1980_TABLE = [(3, 25), (1, 2), (14, 23), (4, 13), (17, 22), (7, 12),
                    (15, 16), (20, 21), (5, 6), (8, 11), (18, 19), (9, 10)]

# Table 1, lower-left triangle: TABLE1_M[j] = [M(1,j), M(2,j), ..., M(j-1,j)].
# (The paper stores M(i,j) at row j, column i.) M(j,j) = 0 on the diagonal.
TABLE1_M = {
    2:  [1],
    3:  [1, 0],
    4:  [1, 0, 0],
    5:  [2, 1, 1, 1],
    6:  [2, 1, 1, 1, 1],
    7:  [2, 1, 1, 1, 1, 0],
    8:  [3, 2, 2, 2, 2, 1, 1],
    9:  [4, 3, 3, 3, 2, 2, 1, 0],
    10: [4, 3, 3, 3, 3, 2, 2, 1, 1],
    11: [4, 3, 3, 3, 3, 2, 2, 2, 1, 0],
    12: [5, 4, 4, 4, 4, 3, 3, 2, 2, 1, 1],
    13: [6, 5, 5, 5, 4, 4, 3, 2, 2, 2, 1, 0],
    14: [7, 6, 6, 5, 4, 4, 3, 2, 2, 2, 1, 0, 0],
    15: [7, 7, 6, 5, 4, 4, 3, 2, 2, 2, 1, 0, 0, 0],
    16: [8, 7, 7, 6, 5, 5, 4, 3, 3, 3, 2, 1, 1, 1, 1],
    17: [8, 7, 7, 7, 6, 6, 5, 4, 4, 4, 3, 2, 2, 2, 1, 0],
    18: [8, 7, 7, 7, 7, 6, 6, 5, 5, 4, 4, 3, 3, 2, 1, 0, 0],
    19: [9, 8, 8, 8, 7, 7, 6, 5, 5, 5, 4, 3, 3, 3, 2, 1, 1, 1],
    20: [10, 9, 9, 8, 7, 7, 6, 5, 5, 5, 4, 3, 3, 3, 3, 2, 2, 1, 0],
    21: [10, 9, 9, 9, 8, 8, 7, 6, 6, 6, 5, 4, 4, 4, 3, 2, 2, 2, 1, 1],
    22: [11, 10, 10, 9, 8, 8, 7, 6, 6, 6, 5, 4, 4, 4, 4, 3, 3, 2, 1, 1, 1],
    23: [11, 10, 10, 10, 9, 9, 8, 7, 7, 7, 6, 5, 5, 5, 4, 3, 3, 3, 2, 2, 1, 1],
    24: [11, 10, 10, 10, 10, 9, 9, 8, 8, 7, 7, 6, 6, 5, 4, 3, 3, 3, 3, 2, 1, 1, 0],
    25: [12, 11, 11, 11, 10, 10, 9, 8, 8, 8, 7, 6, 6, 6, 5, 4, 4, 4, 3, 3, 2, 2, 1, 1],
}

# The marked K entries in Table 1 form the backtrack path. K(i,j) = k means base j pairs with base k.
TABLE1_K_CIRCLED = {(1, 25): 3, (1, 2): 1, (4, 23): 14, (4, 13): 4, (15, 22): 17,
                    (5, 12): 7, (15, 16): 15, (18, 21): 20, (5, 6): 5, (8, 11): 8,
                    (18, 19): 18, (9, 10): 9}

# ---------------------------------------------------------------------------
# [1] p.70-71, Fig. 1: 17-vertex loop over a two-letter alphabet, only A-B pairs,
# adjacent vertices may NOT pair (condition 3) -> min_loop = 1.
# Mapped to RNA as A -> G, B -> C so the only legal pair is G-C.
# ---------------------------------------------------------------------------
AB17 = "AAAABBBBABBABBABB"
SEQ_1978_FIG1 = AB17.replace("A", "G").replace("B", "C")
MMS_1978_FIG1 = 7
# The two maximum matchings listed on p.71 (edges written as unordered pairs there).
EDGES_1978_FIG1 = [
    [(15, 17), (2, 13), (3, 7), (4, 6), (8, 12), (9, 11), (1, 14)],
    [(1, 14), (15, 17), (2, 8), (3, 7), (4, 6), (10, 12), (9, 13)],
]


# ---------------------------------------------------------------------------
# Sanity checks on the transcribed data (no algorithm involved)
# ---------------------------------------------------------------------------
def _is_valid_structure(seq, pairs, allowed, min_loop):
    used = set()
    for i, j in pairs:
        if not (1 <= i < j <= len(seq)) or j - i - 1 < min_loop:
            return False
        if seq[i - 1] + seq[j - 1] not in allowed or i in used or j in used:
            return False
        used |= {i, j}
    for a, b in pairs:  # no two pairs may cross: a < c < b < d
        for c, d in pairs:
            if a < c < b < d:
                return False
    return True


def check_fixtures():
    gc = {"GC", "CG"}
    assert len(SEQ_1980) == 25
    for pairs in (PAIRS_1980_TEXT, PAIRS_1980_TABLE):
        assert len(pairs) == MAX_PAIRS_1980 and _is_valid_structure(SEQ_1980, pairs, gc, 0)
    assert set(PAIRS_1980_TEXT) ^ set(PAIRS_1980_TABLE) == {(13, 24), (4, 13)}
    assert all(len(TABLE1_M[j]) == j - 1 for j in range(2, 26))
    assert TABLE1_M[25][0] == MAX_PAIRS_1980
    assert {(k, j) for (i, j), k in TABLE1_K_CIRCLED.items()} == set(PAIRS_1980_TABLE)
    assert len(SEQ_1978_FIG1) == 17
    for edges in EDGES_1978_FIG1:
        assert len(edges) == MMS_1978_FIG1 and _is_valid_structure(SEQ_1978_FIG1, edges, gc, 1)
    return True


if __name__ == "__main__":
    print("fixtures OK:", check_fixtures())
