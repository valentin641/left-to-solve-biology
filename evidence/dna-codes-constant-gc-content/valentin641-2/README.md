# Exact determination of $A_4^{\mathrm{GC}}(20, 16, 10) = 16$

## Result

We prove the exact value

$$A_4^{\mathrm{GC}}(20, 16, 10) = 16$$

for **Table 1** (ordinary constant-GC DNA codes without the reverse-complement condition, $n = 20$, $d = 16$, $w = \lfloor 20/2 \rfloor = 10$). In the [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (23 June 2010), this cell is listed as `16 v` without an optimality mark (`.` or `:`), leaving the upper bound open. (This is distinct from PR #443, which closes the reverse-complement Table 2 cell $A_4^{\mathrm{GC,RC}}(20, 16, 10)$.)

## Lower bound: $A_4^{\mathrm{GC}}(20, 16, 10) \ge 16$

Take the $[5, 2, 4]_4$ extended Reed–Solomon code over $\mathbb{F}_4 = \{0,1,2,3\}$ (with XOR addition and multiplication modulo $x^2 + x + 1$):
$$\{(a, b, a+b, a+2b, a+3b) : a, b \in \mathbb{F}_4\},$$
which has $16$ codewords of length $5$ and exact pairwise Hamming distance $4$ (since any two distinct codewords agree in at most one coordinate). Map each $5$-tuple to a DNA word of length $20$ by concatenating four copies using alternating complementary bijections $m_1 = (\mathrm{C},\mathrm{G},\mathrm{A},\mathrm{T})$ and $m_2 = (\mathrm{A},\mathrm{T},\mathrm{C},\mathrm{G})$:
$$w \mapsto m_1(w)\,m_2(w)\,m_1(w)\,m_2(w).$$
Because $\{m_1(x), m_2(x)\}$ contains exactly one letter from $\{\mathrm{C}, \mathrm{G}\}$ for every $x \in \mathbb{F}_4$, every codeword has exact GC weight $2 \times 5 = 10$, and every pair of distinct codewords has exact Hamming distance $4 \times 4 = 16$.

## Upper bound: $A_4^{\mathrm{GC}}(20, 16, 10) \le 16$

`run.py` verifies two independent exact upper-bound certificates with zero floating-point arithmetic:

1. **Exact rational Delsarte LP dual certificate in $H(20, 4)$.**
   In the quaternary Hamming association scheme $H(20, 4)$, the Krawtchouk polynomials are
   $$K_j(k) = \sum_{r=0}^j (-1)^r 3^{j-r} \binom{k}{r}\binom{20-k}{j-r},$$
   satisfying $K_0(k) = 1$, $K_1(k) = 60 - 4k$, and the MacWilliams inversion identity $K^2 = 4^{20} I$.
   For any code $C \subseteq \{\mathrm{A},\mathrm{C},\mathrm{G},\mathrm{T}\}^{20}$ with minimum Hamming distance $d \ge 16$, its distance distribution $A_k = \frac{1}{|C|} |\{(x,y) \in C^2 : d_H(x,y) = k\}|$ satisfies $A_0 = 1$, $A_k = 0$ for $1 \le k \le 15$, $A_k \ge 0$ for $k \ge 16$, and MacWilliams positivity $B_j = \frac{1}{|C|} \sum_{k=0}^{20} A_k K_j(k) \ge 0$ for all $0 \le j \le 20$.
   The explicit exact rational dual feasible vector
   $$\alpha = \left(1,\; \tfrac{1}{4},\; 0,\; \dots,\; 0\right) \in \mathbb{Q}_{\ge 0}^{21}$$
   produces the dual polynomial
   $$F(k) = \sum_{j=0}^{20} \alpha_j K_j(k) = 1 + \tfrac{1}{4}(60 - 4k) = 16 - k,$$
   which satisfies $F(0) = 16$ and $F(k) \le 0$ for all $k \in \{16, 17, 18, 19, 20\}$ ($F(16)=0, F(17)=-1, F(18)=-2, F(19)=-3, F(20)=-4$). Hence
   $$|C| = \sum_{k=0}^{20} A_k K_0(k) \le \sum_{j=0}^{20} \alpha_j |C| B_j = \sum_{k=0}^{20} A_k F(k) = F(0) + \sum_{k=16}^{20} A_k F(k) \le 16.$$
   `run.py` constructs the full $21 \times 21$ exact integer Krawtchouk matrix, verifies $K^2 = 4^{20} I$, checks all dual feasibility inequalities in `fractions.Fraction`, and confirms complementary slackness ($B_1 = 0$, $F(16) = 0$) on the 16-word witness code.

2. **Independent exact integer column-histogram LP dual ($y = 28$).**
   For a hypothetical $17$-word code, `run.py` exhaustively checks all $\binom{17+3}{3} = 1140$ nonnegative integer column histograms $(n_A, n_T, n_C, n_G)$ summing to $17$ and verifies $\sum_a \binom{n_a}{2} \ge 28$ for every histogram. Across $20$ columns, at least $20 \times 28 = 560$ pair-column agreements occur, exceeding the maximum allowed $(20 - 16)\binom{17}{2} = 544$ (equivalently total Hamming distance $\le 2160 < 2176$).

## Error analysis and reproducibility

Every step in `run.py` uses pure Python standard library exact integer and `fractions.Fraction` arithmetic (no floats, no external libraries, no randomness, no network). Running `python3 run.py` takes $< 0.1$ seconds and prints the JSON witness (including the explicit Delsarte LP dual certificate) followed by `{"interval": ["16", "16"]}`.
