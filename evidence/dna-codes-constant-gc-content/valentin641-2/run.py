#!/usr/bin/env python3
"""Certified exact determination: A_4^{GC}(20, 16, 10) = 16.

Table 1 (ordinary constant-GC DNA codes, no reverse-complement condition):
  n = 20, d = 16, w = floor(20 / 2) = 10.
Closes the open cell listed as '16 v' (without optimality mark '.' or ':') in
the Gaborit-King table (https://rambutan.umassmed.edu/king/dnacodes.html).

Lower bound (>= 16): explicit equidistant 16-word code constructed from four
concatenated copies of the [5, 2, 4]_4 extended Reed-Solomon code over GF(4)
with alternating complementary symbol maps so every codeword has GC weight 10
and every pair of distinct codewords has exact Hamming distance 16.

Upper bound (<= 16): verified by two independent exact certificates:
  1. Exact rational Delsarte LP dual certificate in the quaternary Hamming
     association scheme H(20, 4): alpha = (1, 1/4, 0, ..., 0) in Q_{>=0}^{21}
     with exact Krawtchouk polynomials K_j(k) (full 21x21 orthogonality check
     sum_j K_j(k) K_i(j) = 4^20 delta_{ik}), giving F(k) = sum_j alpha_j K_j(k)
     = 16 - k <= 0 for all k in {16, 17, 18, 19, 20} and F(0) = 16.
  2. Exact integer column-histogram LP dual (y = 28) ruling out M = 17 over all
     C(17 + 3, 3) = 1140 nonnegative integer 4-tuples summing to 17 (20*28 =
     560 > 4*C(17,2) = 544, equivalently 2160 < 2176).
"""

from fractions import Fraction
import json
from math import comb


# GF(4) = {0, 1, 2, 3} with addition = XOR and multiplication mod x^2 + x + 1.
GF4_MUL = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)


def build_code():
    """Construct 16 constant-GC codewords of length 20, weight 10, distance 16."""
    # [5, 2, 4]_4 extended Reed-Solomon code: (a, b) -> (a, b, a+b, a+2b, a+3b)
    rs5 = [
        (a, b, a ^ b, a ^ GF4_MUL[2][b], a ^ GF4_MUL[3][b])
        for a in range(4)
        for b in range(4)
    ]
    # Complementary symbol maps: for every x in GF(4), exactly one of m1[x], m2[x]
    # lies in {C, G}. Thus each (m1, m2) pair of length 10 has GC weight 5, and
    # repeating twice gives length 20 and exact GC weight 10 for every codeword.
    m1 = "CGAT"
    m2 = "ATCG"
    return [
        "".join(m1[x] for x in w)
        + "".join(m2[x] for x in w)
        + "".join(m1[x] for x in w)
        + "".join(m2[x] for x in w)
        for w in rs5
    ]


def verify_lower_bound(code):
    """Verify all code constraints for A_4^{GC}(20, 16, 10) >= 16."""
    alphabet = set("ACGT")
    assert len(code) == 16, f"expected 16 codewords, got {len(code)}"
    assert len(set(code)) == 16, "duplicate codewords detected"
    for w in code:
        assert len(w) == 20, f"wrong length: {len(w)}"
        assert set(w) <= alphabet, f"invalid alphabet in {w}"
        gc = sum(1 for ch in w if ch in "CG")
        assert gc == 10, f"wrong GC weight {gc} in {w}"
    min_d = 20
    max_d = 0
    for i in range(len(code)):
        for j in range(i + 1, len(code)):
            d = sum(a != b for a, b in zip(code[i], code[j]))
            if d < min_d:
                min_d = d
            if d > max_d:
                max_d = d
    assert min_d >= 16, f"minimum distance {min_d} < 16"
    assert min_d == 16 and max_d == 16, "expected equidistant code at distance 16"
    return len(code), min_d


def krawtchouk(n, q, j, k):
    """Exact integer Krawtchouk polynomial K_j^{(n,q)}(k) in H(n, q)."""
    total = 0
    for r in range(j + 1):
        if r <= k and j - r <= n - k:
            sign = -1 if (r & 1) else 1
            total += sign * ((q - 1) ** (j - r)) * comb(k, r) * comb(n - k, j - r)
    return total


def verify_delsarte_lp_dual():
    """Verify exact rational Delsarte LP dual certificate for A_4(20, 16) <= 16."""
    n = 20
    q = 4
    d = 16

    # Build full (n+1) x (n+1) exact integer Krawtchouk matrix K[j][k] = K_j(k).
    K = [[krawtchouk(n, q, j, k) for k in range(n + 1)] for j in range(n + 1)]

    # Verify exact MacWilliams inversion / orthogonality: K^2 = q^n * I.
    qn = q ** n
    for i in range(n + 1):
        for k in range(n + 1):
            entry = sum(K[i][j] * K[j][k] for j in range(n + 1))
            expected = qn if i == k else 0
            assert entry == expected, f"K^2[{i}][{k}] = {entry} != {expected}"

    # Verify exact K_0(k) = 1 and K_1(k) = (q - 1)*n - q*k = 60 - 4*k.
    for k in range(n + 1):
        assert K[0][k] == 1
        assert K[1][k] == (q - 1) * n - q * k

    # Explicit exact rational Delsarte LP dual vector:
    #   alpha_0 = 1, alpha_1 = 1/4, alpha_j = 0 for 2 <= j <= 20.
    alpha = [Fraction(0) for _ in range(n + 1)]
    alpha[0] = Fraction(1, 1)
    alpha[1] = Fraction(1, 4)

    assert alpha[0] == 1
    assert all(a >= 0 for a in alpha)

    # Evaluate dual polynomial F(k) = sum_{j=0}^n alpha_j K_j(k) in exact rationals.
    F = [sum(alpha[j] * K[j][k] for j in range(n + 1)) for k in range(n + 1)]
    assert F[0] == Fraction(16, 1)
    for k in range(d, n + 1):
        assert F[k] == Fraction(16 - k, 1)
        assert F[k] <= 0, f"dual feasibility failed at k={k}: F({k})={F[k]}"

    # By Delsarte (1973), for any code C in {A,C,G,T}^20 with min distance >= 16:
    #   |C| = sum_k A_k K_0(k) <= sum_j alpha_j |C| B_j = sum_k A_k F(k)
    #       = A_0 F(0) + sum_{k=16}^{20} A_k F(k) <= F(0) = 16,
    # since A_0 = 1, A_k = 0 for 1 <= k <= 15, A_k >= 0 for k >= 16, and B_j >= 0.
    # Also verify exact tightness on our equidistant 16-word code (A_0=1, A_16=15):
    A_witness = [Fraction(0)] * (n + 1)
    A_witness[0] = Fraction(1)
    A_witness[16] = Fraction(15)
    B_witness = [
        sum(A_witness[k] * K[j][k] for k in range(n + 1)) / Fraction(16)
        for j in range(n + 1)
    ]
    assert all(b >= 0 for b in B_witness)
    assert B_witness[1] == 0  # complementary slackness at j = 1
    assert F[16] == 0  # complementary slackness at k = 16

    return int(F[0]), {
        "scheme": "H(20, 4)",
        "alpha": [str(a) for a in alpha],
        "F_0": str(F[0]),
        "F_ge_d": {str(k): str(F[k]) for k in range(d, n + 1)},
    }


def verify_column_histogram_lp_dual():
    """Independent exact integer column-histogram LP dual ruling out M = 17."""
    n = 20
    d = 16
    M = 17
    y_dual = 28

    # Exhaustively check every column histogram (nA, nT, nC, nG) with sum = M = 17.
    hist_count = 0
    min_col_agree = None
    for nA in range(M + 1):
        for nT in range(M - nA + 1):
            for nC in range(M - nA - nT + 1):
                nG = M - nA - nT - nC
                hist_count += 1
                agree = (
                    nA * (nA - 1) // 2
                    + nT * (nT - 1) // 2
                    + nC * (nC - 1) // 2
                    + nG * (nG - 1) // 2
                )
                assert agree >= y_dual
                if min_col_agree is None or agree < min_col_agree:
                    min_col_agree = agree

    # C(17 + 3, 3) = C(20, 3) = 1140 nonnegative 4-tuples summing to 17.
    assert hist_count == 1140
    # Attained at permutations of (5, 4, 4, 4): C(5,2) + 3*C(4,2) = 10 + 18 = 28.
    assert min_col_agree == y_dual

    total_pairs = M * (M - 1) // 2  # C(17, 2) = 136
    min_total_agree = n * y_dual  # 20 * 28 = 560
    max_agree_allowed = (n - d) * total_pairs  # 4 * 136 = 544
    max_dist_sum = n * total_pairs - min_total_agree  # 2720 - 560 = 2160
    req_dist_sum = total_pairs * d  # 136 * 16 = 2176
    assert min_total_agree == 560 and max_agree_allowed == 544
    assert max_dist_sum == 2160 and req_dist_sum == 2176
    assert min_total_agree > max_agree_allowed
    return M - 1


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions remain enabled.")
    code = build_code()
    lb, min_d = verify_lower_bound(code)
    ub_delsarte, delsarte_cert = verify_delsarte_lp_dual()
    ub_hist = verify_column_histogram_lp_dual()
    assert lb == 16 and ub_delsarte == 16 and ub_hist == 16 and min_d == 16
    print(
        json.dumps(
            {
                "table": "A4GC",
                "n": 20,
                "d": 16,
                "w": 10,
                "size": lb,
                "min_distance": min_d,
                "upper_bound": ub_delsarte,
                "delsarte_lp_dual": delsarte_cert,
                "column_histogram_lp_dual": {"M_refuted": 17, "y": 28, "histograms": 1140},
                "codewords": code,
            }
        )
    )
    print(json.dumps({"interval": ["16", "16"]}))


if __name__ == "__main__":
    main()
