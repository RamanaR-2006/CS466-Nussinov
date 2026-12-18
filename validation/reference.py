"""
Reference implementations that we compare Nussinov.ipynb against.

1. paper_nussinov: the ORIGINAL Nussinov recurrence and backtrack, 1-based like the papers.
2. brute_force: exhaustive enumeration of every non-crossing structure, 0-based.

Neither implementation reuses code from the notebook, and brute_force doesn't use the DP idea at all: it
simply tries every possible structure.

Recurrence, [1] Eq. (1) p.72 and [2] Eq. (1) p.6310:
    M(i,j) = max( M(i,j-1),
                  max over i <= k < j - min_loop with (B_k, B_j) a legal pair of
                      M(i,k-1) + M(k+1,j-1) + w(B_k, B_j) )
    K(i,j) = the k chosen, or 0 if B_j stays unpaired.

The papers write it with two cases: base j is either unpaired, or paired with some base k.
The notebook uses the more common four-case version (i unpaired, j unpaired, i and j paired,
or a split into two pieces). Both consider the same set of non-crossing structures, so they
fill the table with the same numbers. The traceback is the one place they can differ, because
when several structures tie for the best score, each version may pick a different one.

Ties follow [1] p.72 ("We may store 0 if M.M.S.(i,j) = M.M.S.(i,j-1)"): base j stays unpaired
when that scores as well as pairing it, and otherwise the smallest k wins. The backtrack also
follows [1] p.72, using a first-in-first-out list S of segments and a list E of base pairs.

[1] Nussinov, Pieczenik, Griggs, Kleitman (1978), SIAM J. Appl. Math. 35(1):68-82.
[2] Nussinov & Jacobson (1980), PNAS 77(11):6309-6313.
"""
from collections import deque

from .utils import WATSON_CRICK


def paper_nussinov(seq, min_loop=0, allowed=WATSON_CRICK, weight=None, circular=False):
    """Return (M, K, E): DP matrix, choice matrix, and 1-based pairs in backtrack order.

    M and K are (n+2) x (n+2) lists indexed 1..n. weight(a, b) defaults to 1 for every pair.

    circular=True is for the 1978 example, which is a closed loop: the first and last bases are
    neighbors there, so that one pair is not allowed. (With min_loop=1 this gives the paper's
    rule that neighbors can't pair.)
    """
    seq = seq.upper().replace("T", "U")
    n = len(seq)
    w = weight or (lambda a, b: 1)
    B = " " + seq
    M = [[0] * (n + 2) for _ in range(n + 2)]
    K = [[0] * (n + 2) for _ in range(n + 2)]
    for p in range(1, n):  # p = j - i, segments of increasing length
        for i in range(1, n - p + 1):
            j = i + p
            best, best_k = M[i][j - 1], 0
            for k in range(i, j - min_loop):
                if circular and k == 1 and j == n:
                    continue
                if B[k] + B[j] in allowed:
                    left = M[i][k - 1] if k - 1 >= i else 0
                    inner = M[k + 1][j - 1] if k + 1 <= j - 1 else 0
                    v = left + inner + w(B[k], B[j])
                    if v > best:
                        best, best_k = v, k
            M[i][j], K[i][j] = best, best_k
    E, S = [], deque([(1, n)])
    while S:
        i, j = S.popleft()
        if j <= i:
            continue
        k = K[i][j]
        if k:
            E.append((k, j))
            S.extend([(i, k - 1), (k + 1, j - 1)])
        else:
            S.append((i, j - 1))
    return M, K, E


def brute_force(seq, min_loop=0, allowed=WATSON_CRICK, weight=None):
    """Enumerate EVERY valid structure. Returns (best_score, n_structures, best_pairs).

    best_pairs is one optimal set of 0-based pairs. 
    Exponential time: keep n <= 14.
    A structure is a set of disjoint, non-crossing pairs (i, j) with j - i - 1 >= min_loop
    and seq[i] + seq[j] in allowed. Positions are decided left to right: base i is either
    unpaired, already taken as the right end of an earlier pair, or the left end of a new one.
    """
    seq = seq.upper().replace("T", "U")
    n = len(seq)
    w = weight or (lambda a, b: 1)
    pairs, taken = [], set()
    best = {"score": 0, "pairs": []}
    count = [0]

    def crosses(i, k):
        return any(a < i < b < k or i < a < k < b for a, b in pairs)

    def rec(i, score):
        if i == n:
            count[0] += 1
            if score > best["score"]:
                best["score"], best["pairs"] = score, list(pairs)
            return
        rec(i + 1, score)  # base i unpaired (or already taken)
        if i in taken:
            return
        for k in range(i + 1 + min_loop, n):
            if k not in taken and seq[i] + seq[k] in allowed and not crosses(i, k):
                pairs.append((i, k))
                taken.add(k)
                rec(i + 1, score + w(seq[i], seq[k]))
                taken.discard(k)
                pairs.pop()

    rec(0, 0)
    return best["score"], count[0], best["pairs"]
