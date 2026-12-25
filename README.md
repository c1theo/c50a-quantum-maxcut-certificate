# Certified Lower Bound $C_{50a} \ge \frac{78227}{125000} = 0.625816$ for Quantum Max Cut (`[Col2026-50a]`)

**Author:** Theo Coleman (BespokeWorks AI Ltd)  
**Date:** 25 December 2026  
**Target Constant:** $C_{50a}$ (Polynomial-time approximation ratio for Quantum Max Cut on general graphs, [`teorth/optimizationproblems` `50a.md`](https://teorth.github.io/optimizationproblems/constants/50a.html))  
**Status:** Unrefereed computer-assisted proof (marked `*` pending independent third-party replay)

---

## 1. Main Theorem

**Theorem (`[Col2026-50a]`).** *There exists a polynomial-time randomized quantum rounding algorithm using only the standard Level-2 Quantum Lasserre SDP relaxation (star monogamy [PT21] and degree-2 triangle positivity [NW2026-50a], with zero external matching-polytope theorems, zero Edmonds rounding, and zero Kikuchi hierarchy) achieving approximation ratio*
$$C_{50a} \;\ge\; \frac{78227}{125000} \;=\; 0.625816$$
*on all general graphs $G = (V, E)$.*

- **Improvement over prior live record (`[Tir2026-50a-v2]`):**
  - Certified rational improvement: $\frac{78227}{125000} - \frac{1564509}{2500000} = \frac{31}{2500000} = +1.24 \times 10^{-5}$ ($3.44\times$ larger than `[Tir2026-50a-v2]`'s improvement over `[Iqb2026u]`).
  - Improvement over `[Tir2026-50a-v2]`'s true curve infimum ($0.6258038886$): $+1.211 \times 10^{-5}$ (our 80-digit curve infimum is $0.6258165247689\ldots$ at $s \approx -0.65288$, leaving $+5.248 \times 10^{-7}$ strictly positive margin above $78227/125000$).

---

## 2. Two New Zero-Edmonds Structural Mechanisms

Let $\{s_e \in [-1, 1/3]\}_{e \in E}$ be the Level-2 Quantum Lasserre SDP edge correlations, with edge SDP value $\mathrm{SDP}(s_e) = \frac{1 - 3 s_e}{2}$ and star-monogamy weight $z_e := \max\!\big(0, \frac{-1 - 3 s_e}{2}\big) \in [0, 1]$. By [PT21] star monogamy, $\sum_{e \ni v} z_e \le 1$ for every vertex $v \in V$. By [NW2026-50a] degree-2 triangle positivity (proved by the exact $8 \times 8$ $\mathbb{Z}[i]$ identity $D = 3I + T_{12} + T_{13} + T_{23} = D^*$, $D^2 = 6D \implies D \succeq 0$), $s_{ij} + s_{ik} + s_{jk} \ge -1$ for every triple $\{i, j, k\}$.

Prior records (`[Iqb2026u]`, `[Tir2026-50a-v2]`) combined continuous-threshold depth-1 commuting Pauli circuits (`exp_unif`, [Eri50a2026b] Lemma 4.1 / Theorem 3.1) with an automatic Bell-singlet swap on $M_{1/2} = \{e : z_e > 1/2\}$ (`auto_singlet`), saturating at $\approx 0.6258039$ because `auto_singlet` drops discontinuously from $2$ to $1/2$ at $z_e = 1/2$ ($s_e = -2/3$) and forces maximally mixed $1/2$ energy on all unmatched edges.

We completely eliminate `auto_singlet` and break this structural ceiling using **two new 100% zero-Edmonds, polynomial-time quantum mechanisms** combined with `exp_unif` in a 36-component exact rational mixture (`cert_c50a_col2026.json`):

### 2.1 Continuous-Threshold Triangle-Free $\Delta \le 2$ Matching Singlet (`d2_unif`)
For any rational interval $[\tau_a, \tau_b] \subseteq [1/3, 1/2]$, sample $\tau \sim \mathrm{Unif}[\tau_a, \tau_b]$ (exact polynomial time via the $\le |E| + 1$ subintervals on which $G_\tau$ is constant) and form the threshold subgraph $G_\tau := \{e \in E : z_e > \tau\}$:
1. **Maximum degree $\Delta(G_\tau) \le 2$:** If a vertex had $3$ incident edges in $G_\tau$, then $\sum_{e\ni v} z_e > 3\tau \ge 1$, contradicting star monogamy.
2. **Triangle-free:** If $\{i, j, k\}$ formed a triangle in $G_\tau$, each edge would satisfy $s_e < -\frac{1 + 2\tau}{3} \le -\frac{5}{9}$, giving $s_{ij} + s_{ik} + s_{jk} < -\frac{5}{3} < -1$, contradicting degree-2 triangle positivity.
3. **Isolated-edge window:** Whenever $z_e \ge 1 - \tau$ (with $\tau < 1/2$, which holds almost surely), any adjacent edge $e'$ satisfies $z_{e'} \le 1 - z_e \le \tau$, so $e' \notin G_\tau$; hence $e$ is an isolated $K_2$ component of $G_\tau$.
4. **Linear-time BFS matching sampling (zero Edmonds):** Every connected component of $G_\tau$ is either:
   - an isolated edge $K_2$ (selected with probability $p_e = 1$),
   - a path $P_k$ ($k \ge 2$) or even cycle $C_{2m}$ (properly 2-edge-colored into two matchings $M_1, M_2$ and chosen uniformly $\implies p_e = 1/2 \ge 2/5$), or
   - an odd cycle $C_{2m+1}$ with $m \ge 2$ (sampling uniformly among its $2m+1$ maximum matchings of size $m$ covers every edge with probability $p_e = \frac{m}{2m+1} \ge \frac{2}{5}$).
5. **Exact continuous energy:** Placing Bell singlets $|\Psi^-\rangle$ ($\langle H_e\rangle = 2$) on $M$ and maximally mixed states $I/2$ on $V \setminus V(M)$ yields $\langle H_e\rangle \ge \frac{2}{5}\cdot 2 + \frac{3}{5}\cdot \frac{1}{2} = \frac{11}{10}$ whenever $\tau < z_e < 1 - \tau$, and $\langle H_e\rangle = 2$ whenever $z_e \ge 1 - \tau$. Integrating over $\tau \sim \mathrm{Unif}[\tau_a, \tau_b]$ gives the exact continuous piecewise-linear guarantee
   $$E_{\text{d2\_unif}}(z) \;\ge\; \frac{1}{2} + \frac{3}{5}\,F_{\tau_a,\tau_b}(z) + \frac{9}{10}\Big(1 - F_{\tau_a,\tau_b}(1 - z)\Big),$$
   lifting the $z = 1/2$ cliff from $0.50$ to $1.10$ without Edmonds' matching polytope.

### 2.2 Hybrid Equal-Norm Rank-1 Partial-Singlet + Induced-Subgraph Commuting Circuit (`hyb_ps`)
For any rational threshold $\tau \in [1/2, 1)$, exact Pythagorean triple $(c_n, s_n, c_d)$ ($c_n^2 + s_n^2 = c_d^2$, setting $c = c_n/c_d \in (0, 1)$ and $s_c = s_n/c_d = \sqrt{1 - c^2}$), and commuting-circuit parameters $(\kappa, \phi, \lambda, [a, b])$:
1. Form the vertex-disjoint matching $M_\tau := \{e \in E : z_e > \tau\}$ (disjoint directly from star monogamy since $\tau \ge 1/2$) and set $V_0 := V \setminus V(M_\tau)$.
2. Sample oblate 3D Gaussian Bloch vectors $\{\hat{v}_v \in S^2\}_{v \in V}$ (parameter $\kappa$) and antipodally-conjugate Pythagorean tangent frames (angle $\phi$) for all $v \in V$.
3. Prepare the tensor-product state $\big(\bigotimes_{(i,j)\in M_\tau} |\Phi_{ij}(c)\rangle\langle\Phi_{ij}(c)|\big) \otimes \rho_{V_0}$, where:
   - **On each matched edge $(i, j) \in M_\tau$:** Up to the global $SU(2)$ rotation $W \otimes W$ aligning $R_W \hat{v}_i = (\sin\frac{\delta}{2}, 0, \cos\frac{\delta}{2})$ and $R_W \hat{v}_j = (-\sin\frac{\delta}{2}, 0, \cos\frac{\delta}{2})$ ($\cos\delta = \hat{v}_i \cdot \hat{v}_j$), prepare the pure rank-1 state in the Bell basis $\{|\Psi^-\rangle, |\Phi^+\rangle, |\Phi^-\rangle, |\Psi^+\rangle\}$:
     $$|\widetilde{\Phi}(c, \delta)\rangle \;=\; -\sin\frac{\delta}{2}\sqrt{\frac{1+s_c}{2}}\,|\Psi^-\rangle \;+\; \cos\frac{\delta}{2}\sqrt{\frac{1+s_c}{2}}\,|\Phi^+\rangle \;+\; \sqrt{\frac{1-s_c}{2}}\,|\Phi^-\rangle.$$
     By exact $4 \times 4$ $\mathbb{Z}[i]$ Bell-basis algebra (explicitly verified in both V1 and V2), $|\widetilde{\Phi}(c, \delta)\rangle$ has unit norm, **exact collinear 1-qubit Bloch vectors** $\vec{r}_i = c\,\hat{v}_i$ and $\vec{r}_j = c\,\hat{v}_j$, and **exact Heisenberg energy**
     $$\langle \Phi_{ij}(c) | H_{ij} | \Phi_{ij}(c) \rangle \;=\; \frac{1 - \hat{v}_i \cdot \hat{v}_j}{2}(1 + s_c) \;\implies\; \mathbb{E}[H_{ij}] \;=\; \frac{1 + f_0(|s_{ij}|)}{2}(1 + s_c).$$
   - **On $V_0 = V \setminus V(M_\tau)$:** Run the depth-1 commuting Pauli circuit $(\kappa, \phi, \lambda, [a, b])$ on the induced subgraph $G[V_0]$. Every vertex $j \in V_0$ has exact reduced Bloch vector $\vec{r}_j = C_j \hat{v}_j$ with $C_j = \prod_{k \in V_0:\,(j,k)\in A_U} \cos(\theta_{jk})$.
4. **Exact three-case edge guarantee:**
   - **Case 1 ($z_e > \tau$):** $e \in M_\tau \implies E_e = \frac{1 + f_0(|s_e|)}{2}(1 + s_c)$.
   - **Case 2 ($1 - \tau \le z_e \le \tau$):** By star monogamy, no edge incident to $i$ or $j$ has $z' > \tau$, so both $i, j \in V_0$ deterministically; deleting $V(M_\tau)$ can only reduce star decoherence and common-neighbor $YY$ interference, so $E_e \ge E_{\text{comm}}(s_e)$.
   - **Case 3 ($z_e < 1 - \tau$):** Across any cut between $V(M_\tau)$ and $V_0$ (or between two distinct edges of $M_\tau$), qubits $i$ and $j$ are in a product state with Bloch vectors $(c\hat{v}_i, C_j\hat{v}_j)$ or $(c\hat{v}_i, c\hat{v}_j)$, giving $E_e \ge \min\!\big(E_{\text{comm}}, E_{3b}, E_{3c}\big)$ with zero drop to $1/2$.
   - Our certificate uses the exact rational Pythagorean Bloch triple $(35, 12, 37)$ ($35^2 + 12^2 = 37^2$, so $c = 35/37$ and $s_c = 12/37$ with zero square roots).

---

## 3. Verification Architecture & Reproducibility Receipts

All verification scripts execute cleanly under isolated zero-optimization-assumption Python 3 (`python3 -B -O -I -S`):

1. **AST Zero-Float / Zero-Div / Zero-Assert Audit (`audit_verifiers_ast.py`):**
   - Verifies `0` float/complex literals, `0` `'/'` (`ast.Div`) operators, `0` `assert` statements, `0` banned calls/imports, and strict JSON `parse_float` + `parse_constant` rejection on **both** `verify_c50a_v1.py` and `verify_c50a_v2.py`.
2. **Verifier V1 (`verify_c50a_v1.py`):**
   - Decimal fixed-point $D = 10^{26}$, Machin $\pi$ ($16\arctan\frac{1}{5} - 4\arctan\frac{1}{239}$), Kronecker $8\times 8$ and $4\times 4$ $\mathbb{Z}[i]$ Pauli checks, forward Mehler–Hermite with Parseval tails, gap-free left-to-right adaptive rational DFS over $[-1, 1/3]$.
   - **Record Certificate:** `[V1 PASS] C_50a >= 78227/125000 = 0.625816` (`36` components, `137` breakpoints, **`22,918` gap-free leaves**: `R1=21,363, R2=1,550, R3=5`, `min_margin >= 152e-12`).
   - **Positive Control (`[Tir2026-50a-v2]`):** `[V1 PASS] C_50a >= 1564509/2500000 = 0.6258036` (`30,751` leaves, `min_margin >= 71e-12` — exact 1:1 match with published `[Tir2026-50a-v2]` figures).
3. **Verifier V2 (`verify_c50a_v2.py` — Algorithmically Independent, Zero Shared Code):**
   - Binary dyadic fixed-point $2^{96}$, Störmer–Gauss 3-term $\pi$ ($48\arctan\frac{1}{18} + 32\arctan\frac{1}{57} - 20\arctan\frac{1}{239}$), 4-step range-reduced squaring $\exp(-x) = (\exp(-x/16))^{16}$, binary restoring `isqrt` with explicit post-condition, bit-operator $8\times 8$ & $4\times 4$ Pauli checks, reverse Horner series evaluation, and gap-free right-to-left coverage from $+1/3$ down to $-1$.
   - **Record Certificate:** `[V2 PASS] C_50a >= 78227/125000 = 0.625816` (`22,918` gap-free leaves: `R1=21,363, R2=1,550, R3=5`, `min_margin >= 152e-12` — exact agreement with V1).
   - **Positive Control (`[Tir2026-50a-v2]`):** `[V2 PASS] C_50a >= 1564509/2500000 = 0.6258036` (`30,751` leaves, `min_margin >= 71e-12`).
4. **Independent 80-Digit `mpmath` Cross-Check (`crosscheck_mpmath_80.py`):**
   - Verifies $f_\phi(x) = \frac{\pi}{4} x\,{}_2F_1(\frac{1}{2}, \frac{1}{2}; 2; x^2)$ and all 6 distinct $\kappa$ Mehler–Hermite coefficients via direct 80-digit `mp.quad` angular integrals (completely independent of Wallis series), confirming 80-digit curve infimum `0.625816524768902677` at $s \approx -0.65288$ (`margin = +5.2477e-7`).
5. **14 Hostile Negative Controls (`test_negative_controls.py`):**
   - All 14 planted-error negative controls (`NC01..NC14`: weight-sum mismatch, negative weight, broken tangent Pythagorean frame, broken Bloch Pythagorean triple, `hyb_ps` $\tau < 1/2$, `d2_unif` $\tau_a < 1/3$, `d2_unif` $\tau_b > 1/2$, degenerate bin, bin $> 1/2$, corrupted $8\times 8$ Pauli sign, corrupted $4\times 4$ Bell sign, overtight `claimed_lb = 78228/125000`, JSON float injection, JSON `NaN` injection) are rejected by **both** V1 and V2 under `python3 -B -O -I -S`.

---

## 4. Exact Reproduction Commands

```bash
python3 -B -O -I -S audit_verifiers_ast.py
python3 -B -O -I -S verify_c50a_v1.py cert_c50a_col2026.json
python3 -B -O -I -S verify_c50a_v2.py cert_c50a_col2026.json
python3 -B -O -I -S test_negative_controls.py
python3 -B crosscheck_mpmath_80.py
```

---

## 5. SHA-256 Manifest

| File | SHA-256 |
| --- | --- |
| `cert_c50a_col2026.json` | `62cca2792ba2d64e9366657d2bef3ac59515dd33a0b65b4c4cf614735b59abac` |
| `verify_c50a_v1.py` | `0467fc8596307d90c087eb64d2da8203518567f23db010fd2222fc79a19f6672` |
| `verify_c50a_v2.py` | `6ff227f5439657ac479636a7b8b59c894067bcc078b3eaa62ea2a8830543b596` |
| `audit_verifiers_ast.py` | `552f7d61460b2f418458af543af0161d859639d5cffaa9d57d79d105bc4fcd16` |
| `crosscheck_mpmath_80.py` | `f352929cdf040d2c7607210352f108b4e9807fc448fe96a835bc6a6eaef56de2` |
| `test_negative_controls.py` | `942b6a8b1a4c9843116e69ba709e90760d097a7aa867dd8fb32d3c7a42bfd6a9` |

---

## 6. AI-Assistance & Dependency Disclosure

Builds on the Level-2 Quantum Lasserre SDP inputs and depth-1 commuting Pauli-rotation circuit framework of [PT21], [Eri50a2026b] (Lemma 4.1 / Theorem 3.1), [NW2026-50a], [Son2026-50a], [Iqb2026u], and [Tir2026-50a-v2]. Proof development for the zero-Edmonds $\Delta \le 2$ continuous-threshold matching (`d2_unif`) and hybrid equal-norm rank-1 partial-singlet (`hyb_ps`) mechanisms, column-generation LP optimization, both independent zero-float Python verifiers, the 80-digit `mpmath` cross-check, and the 14-case negative-control suite were prepared with AI assistance under Theo Coleman's direction and review. Marked `*` pending independent third-party replay.
