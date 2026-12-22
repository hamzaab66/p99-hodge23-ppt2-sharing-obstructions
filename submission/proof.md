# A Smaller Non-Entanglement-Breaking PPT Composition via Hodge $(2+3=5)$: Exact $S_{15}$ Certification, 6-Receiver Obstruction, a Dimension-16/17 PPT Channel Square, and Exact Proof-Method Obstructions for Problem 99

**Target Problem:** [OpenPhysics-Bench Frontier Problem 99 (`frontier-ppt2-antidegradable`)](https://openrsi.foundation/openrsi-physics/#task-frontier-ppt2-antidegradable) — *Can two trace-preserving PPT quantum channels compose to a non-antidegradable channel?*

**Claim Scope:** **Partial mathematical result.** The unrestricted Problem 99 question (existence or non-existence of a non-antidegradable PPT composition in dimension $d \le 12$) remains open. All theorems below are proved analytically and independently certified with **zero floating-point operations** (`verify_all.py` in pure Python standard library; `verify_2ext.py` in exact rational/integer arithmetic). All cited mathematical foundations predate the 2026-11-27 freeze date; post-freeze Physics Commons submissions and preprints are cited strictly for prior-art comparison and context.

---

## Abstract and Summary of Results

Following the September 2026 refutation of Christandl's $\mathrm{PPT}^2$ conjecture in dimension $10$ (via a Hodge $(2+2=4)$ lift $M_{10} \to M_6 \to M_{10}$ with a $100 \times 100$ rank-$80$ composite Choi matrix and a $d = 21$ trace-preserving PPT channel square), Problem 99 asks whether two trace-preserving PPT channels can compose to a *non-antidegradable* channel (no symmetric 2-receiver extension). Subsequent Physics Commons work showed that the exact OpenAI $d=10$ composition admits a symmetric 2-extension (`#509`) and no 10-extension (`#462`), placing its unflagged receiver sharing limit in $[2, 9]$.

We establish four exact theorems advancing both the constructive frontier and the proof-obstruction landscape of Problem 99:

1. **Theorem 1 (New Smaller Non-EB $\mathrm{PPT}\circ\mathrm{PPT}$ Family via Hodge $(2+3=5)$ and Dimension-16/17 PPT Channel Square):**
   From an explicit $6 \times 5$ integer symmetric PPT pencil $M_0, M_1, M_2 \in \mathbb{Z}^{6 \times 5}$ ($\max |M_{i,r,c}| = 24$), exterior-symmetric lifting via Hodge duality $\Lambda^2 \mathbb{C}^5 \cong \Lambda^3 \mathbb{C}^5 \cong \mathbb{C}^{10}$ produces PPT completely positive maps $\Phi_1 : M_6 \to M_{10}$ and $\Phi_2 : M_{10} \to M_{10}$ (and transposed $M_{10} \to M_{10} \to M_6$) whose exact integer composite Choi matrix $Z_{6 \times 10}$ has size **$60 \times 60$** (vs. $100 \times 100$), **rank $45$** (vs. $80$), and **kernel dimension $15$** (vs. $20$). Using exact rational quotient-ring multiplication matrices and Dedekind–Frobenius factorization at three verified good primes ($p \in \{53, 73, 103\}$), we prove $\operatorname{Gal}(X/\mathbb{Q}) = S_{15}$ and conclude that $\operatorname{ran}(Z_{6\times 10})$ and $\operatorname{ran}(Z_{10\times 6})$ contain **zero product vectors** (hence are strictly non-entanglement-breaking and have zero distillable secret key). Applying zero-leakage congruence normalization yields:
   - a trace-preserving PPT pair on $M_{10}(\mathbb{C})$ (plus an exact rational flagged pair on $M_{11}(\mathbb{C})$ in `certificate_d11.json`), and
   - a **single trace-preserving PPT channel $\Theta : M_{16}(\mathbb{C}) \to M_{16}(\mathbb{C})$** (and exact rational flagged channel on $M_{17}(\mathbb{C})$ in `certificate_d17_square.json`) whose square $\Theta^2$ is strictly non-entanglement-breaking, improving OpenAI Theorem 1.3's $d = 21$ to $d = 16$ (real, zero-leakage) / $d = 17$ (exact rational). *(Remark 1.4 notes that the same 2-block shift $\mathbb{C}^{10}\oplus\mathbb{C}^6$ also lowers OpenAI's $10\leftrightarrow 6$ pair to $d = 16/17$, though with only a 10-receiver obstruction rather than our 6-receiver obstruction.)*

2. **Theorem 2 (6-Receiver Obstruction and Certified 2-Extendibility — Sharing Limit $\in [2, 5]$):**
   By a self-contained 10-line induction on input dimension $d_A$, any bipartite operator on $\mathbb{C}^{d_A} \otimes \mathbb{C}^{d_B}$ whose kernel contains an unextendible product family admits **no $d_A$-receiver extension** (even without permutation symmetry). Applied to $Z_{6 \times 10}$ ($d_A = 6$), both the zero-leakage $M_{10}$ pair and the $M_{16}$ PPT square $\Theta^2$ admit **no 6-receiver extension**, tightening the best known unflagged non-EB $\mathrm{PPT}\circ\mathrm{PPT}$ sharing upper bound from $9$ down to **$5$**. Conversely, via an exact zero-float preconditioned Banach/Moore–Penrose lifting certificate (`verify_2ext.py`), we prove that $Z_{6 \times 10}$ **admits an exact symmetric 2-extension**, pinning the unflagged sharing limit of $Z_{6 \times 10}$ and $\Theta^2|_{M_6}$ to **$[2, 5]$** (with numerical $S_3$-decomposed FISTA evidence suggesting 3-extendibility as well).

3. **Theorem 3 (Complete Classification of $d \le 12$ Hodge Exterior-Power Lifts and Universal Support-Collapse No-Go Theorem):**
   We classify all exterior-power Hodge lift architectures $(a, b, k_1, k_2)$ with $a \ge 3$, $k_1 + k_2 = b \ge 3$, and $\max(d_A, d_M, d_B) \le 12$: **only two** beat the product-vector threshold $(d_A - 1) + (d_B - 1) < N$ — OpenAI's $(4, 4, 2, 2)$ ($N = 20$ in $\mathbb{P}^3$) and our $(3, 5, 2, 3)$ ($N = 15$ in $\mathbb{P}^2$). Moreover, for **every** $a \ge 3$ and **every** $k_1, k_2 \ge 1$ with $k_1 + k_2 = b \ge 3$, the diagonal rank-loss space $K_{\mathrm{diag}} = \operatorname{span}\{x^{\otimes k_1}\otimes x^{\otimes k_2}\}$ satisfies
   $$\dim K_{\mathrm{diag}} = \binom{a+b-1}{b} < \frac{1}{2}\, d_A (d_B + 1)$$
   (equality holds *only* at $k_1 = k_2 = 1$), forcing a strictly positive symmetric 2-extension support dimension $\dim \mathcal{H}_+ \ge d_B \cdot \frac{a(a-1)(a-2)}{12} > 0$. Thus no exterior-power Hodge lift of any dimension or order can ever obstruct antidegradability via diagonal support collapse.

4. **Theorem 4 (Exact Obstructions to Universal Antidegradability Proof Routes):**
   We rule out three natural proof strategies for universal antidegradability of $\mathrm{PPT}\circ\mathrm{PPT}$:
   - **(4a) Extremal 6-Term Bell-Pair Unital PPT Channel on $M_4$:** We construct an explicit unital rank-6 PPT projector $P_{\mathrm{ext}} = \sum_{k=1}^6 |\psi_k\rangle\langle\psi_k|$ ($2 P_{\mathrm{ext}} \in \{-1, 0, +1\}^{16 \times 16}$) such that $P_{\mathrm{ext}}^{T_A}$ is also a rank-6 Bell-pair projector, $\|R(\rho_{\mathrm{ext}})\|_1 = \frac{3}{2}$ (proved via $R(P_{\mathrm{ext}})^T R(P_{\mathrm{ext}}) = \frac{1}{4} I_{16} + 2|\Omega_4\rangle\langle\Omega_4|$), and all eight Left/Right $\times$ $\{P_{\mathrm{ext}}, P_{\mathrm{ext}}^{T_A}\}$ $\times$ $\{\mathrm{Sym}^2, \Lambda^2\}$ operators satisfy the exact integer minimal polynomials $M_+(16 M_+^2 - 20 M_+ + 5 I) = 0$ and $16 M_-^2 - 12 M_- + I = 0$. Consequently, the single witness $W_{\mathrm{opt}} = I_{16} - \bigl(2 - \frac{2}{\sqrt{5}}\bigr) P_{\mathrm{ext}}$ (and rational integer $W_{\mathbb{Q}} = 10 I_{16} - 11 P_{\mathrm{ext}}$) certifies violation $-\bigl(1 - \frac{2}{\sqrt{5}}\bigr) \approx -0.1055728$ of 2-extendibility, Right-$k$-DSE, and Left-$k$-DSE for all $k \ge 2$ ($\approx 600\times$ stronger than OpenAI's $4 \times 4$ map $L$), while $\mathcal{N}_{\mathrm{ext}}^2$ admits an explicit 36-term separable decomposition.
   - **(4b) Lifted Hodge Factors Strictly Violate Right-DSE:** Using a 100% zero-float pure-integer $60 \times 60$ witness (`right_dse_witness_openai_phi1.json`), we prove that **OpenAI's lifted channel $\Phi_1^{\mathrm{oai}} : M_{10} \to M_6$** strictly violates Right-DSE ($\operatorname{Tr}(J_1^{\mathrm{int}} W_{\mathrm{int}}) = -1{,}114{,}495{,}822 < 0$, with all four integer symmetry/PT blocks strictly diagonally dominant after integer Cholesky subtraction, minimum Gershgorin margin $2{,}475{,}078{,}309 > 0$). Thus exterior-square lifting does not automatically restore single-factor Right-DSE. (Numerically, our Hodge $(2+3=5)$ factor $\Psi_2 : M_{10} \to M_6$ also violates Right-DSE at $-3.80 \times 10^{-6}$, while OpenAI's $\Phi_2^{\mathrm{oai}} : M_6 \to M_{10}$ reaches primal Right-DSE residual $3.34 \times 10^{-5}$.)
   - **(4c) No Multi-Cut Bi-PPT Decomposability Certificate:** For any indecomposable 2-extendibility witness $W_{AB}$ (such as $W_{\mathbb{Q}}$ for $\rho_{\mathrm{ext}}$), the four-party state $X = \rho_{AB} \otimes \tau_{M_1 M_2}$ with $\tau = \frac{1}{d_M}\sum_{m=1}^{d_M} |mm\rangle\langle mm|$ is PSD and PPT across all $8$ nontrivial bipartitions of $A M_1 M_2 B$ while achieving $\operatorname{Tr}(W_{AB}\rho_{AB}) < 0$. Hence no multi-cut Bi-PPT decomposability certificate on $A M_1 M_2 B$ can establish universal antidegradability of $\mathrm{PPT}\circ\mathrm{PPT}$.

---

## 1. Theorem 1: The Hodge $(2+3=5)$ Non-EB Family and Dimension-16/17 PPT Channel Square

### 1.1 Explicit Integer $6 \times 5$ Symmetric PPT Pencil

Define the three $6 \times 5$ integer matrices ($\max |M_{i,r,c}| = 24$):
$$
M_0 = \begin{pmatrix}
3 & 0 & 0 & 0 & 0 \\
0 & 3 & 0 & 0 & 0 \\
0 & 0 & 3 & 0 & 0 \\
0 & 0 & 0 & 3 & 0 \\
0 & 0 & 0 & 0 & 3 \\
0 & 0 & 0 & 0 & 0
\end{pmatrix}, \quad
M_1 = \begin{pmatrix}
-6 & 0 & 0 & 0 & 0 \\
0 & -3 & 0 & 0 & 0 \\
0 & 0 & 0 & 0 & 0 \\
0 & 0 & 0 & 3 & 0 \\
0 & 0 & 0 & 0 & 6 \\
9 & 3 & 6 & 9 & 3
\end{pmatrix}, \quad
M_2 = \begin{pmatrix}
-3 & 21 & -15 & -15 & -6 \\
21 & 6 & -24 & -18 & -5 \\
-15 & -24 & 6 & 0 & -3 \\
-15 & -18 & 0 & -6 & -9 \\
-6 & -5 & -3 & -9 & 0 \\
6 & 9 & -6 & -9 & -6
\end{pmatrix}.
$$
*(Closed-form construction: $M_0 = 3\binom{I_5}{0}$, $M_1 = 3\binom{\operatorname{diag}(d)}{v_1^T}$, $M_2 = \binom{A_2}{3 v_2^T}$ with $d = (-2,-1,0,1,2)$, $v_1 = (3,1,2,3,1)$, $v_2 = (2,3,-2,-3,-2)$, $\operatorname{diag}(A_2) = 3(-1,2,2,-2,0)$, and $(A_2)_{ab} = 3(v_{2,a} v_{1,b} - v_{1,a} v_{2,b})/(d_a - d_b)$ for $a \ne b$.)*

**Lemma 1.1 (Exact Symmetry and PPT Base Map).** The matrices $M_0, M_1, M_2$ satisfy $M_i^T M_j = M_j^T M_i$ for all $i, j \in \{0, 1, 2\}$. Defining Kraus operators $K_r \in \mathbb{Z}^{5 \times 3}$ ($r = 0, \dots, 5$) by $(K_r)_{a, i} = (M_i)_{r, a}$, the completely positive map $L : M_3(\mathbb{C}) \to M_5(\mathbb{C})$, $L(X) = \sum_{r=0}^5 K_r X K_r^*$, satisfies $L(E_{ij}) = M_i^T M_j = (M_i^T M_j)^T$, so $T_5 \circ L = L$; in particular, $L$ is PPT.

*Proof.* Direct integer identity (`verify_all.py` `[T1.1 PASS]`): the upper $5 \times 5$ blocks satisfy $[3\operatorname{diag}(d), A_2]_{ab} = 3(d_a - d_b)(A_2)_{ab} = 9(v_{2,a} v_{1,b} - v_{1,a} v_{2,b}) = -(3 v_1)(3 v_2)^T + (3 v_2)(3 v_1)^T$, which cancels the rank-1 contribution of row $6$, ensuring $M_1^T M_2 = M_2^T M_1$. Symmetry of $M_0^T M_1$ and $M_0^T M_2$ is immediate since the upper $5\times 5$ blocks of $M_1$ and $M_2$ are symmetric. $\square$

### 1.2 Hodge $(2+3=5)$ Lift and Exact Integer Choi Matrices

Let $\iota_k : \mathrm{Sym}^k \mathbb{C}^3 \hookrightarrow (\mathbb{C}^3)^{\otimes k}$ be the inclusion using the integer monomial basis $|u_I\rangle = \sum_{p \in \mathrm{perms}(I)} |p\rangle$ for $I \in \binom{[3]+k-1}{k}$ (dimension $6$ for $k=2$, dimension $10$ for $k=3$), and let $\pi_k : (\mathbb{C}^5)^{\otimes k} \to \Lambda^k \mathbb{C}^5$ be projection onto the alternating basis $|w_A\rangle = \sum_{\sigma \in S_k} \operatorname{sgn}(\sigma) |A_{\sigma(1)}\dots A_{\sigma(k)}\rangle$ for $A \in \binom{[5]}{k}$ (dimension $10$ for both $k=2$ and $k=3$). Using this unnormalized integer basis differs from the orthonormal basis solely by a positive diagonal congruence $D_k \succ 0$ on $\mathrm{Sym}^k \mathbb{C}^3$ and scalar $(k!)^{-1}$ on $\Lambda^k \mathbb{C}^5$, preserving CP, PPT, $T$-invariance, Choi rank, separability, and $k$-extendibility.

Define the CP maps:
$$
\Phi_1 : M_6(\mathbb{C}) \to M_{10}(\mathbb{C}), \qquad \Phi_1(X) := \pi_2 \, L^{\otimes 2}(\iota_2 X \iota_2^*) \, \pi_2^*,
$$
$$
\Phi_2' : M_{10}(\mathbb{C}) \to M_{10}(\mathbb{C}), \qquad \Phi_2'(Y) := \pi_3 \, L^{\otimes 3}(\iota_3 Y \iota_3^*) \, \pi_3^*,
$$
and let $K : \Lambda^2 \mathbb{C}^5 \to \Lambda^3 \mathbb{C}^5$ be the signed Hodge star isomorphism defined by $w_A \wedge (K w_B) = \delta_{AB} \, e_0 \wedge e_1 \wedge e_2 \wedge e_3 \wedge e_4$ (a real signed permutation matrix, $K^T K = I_{10}$). Set
$$
\Phi_2 := (\Phi_2')^* \circ \mathrm{Ad}_K : M_{10}(\mathbb{C}) \to M_{10}(\mathbb{C}).
$$
Because $T_5 \circ L = L$ and the basis projections $\pi_k, \iota_k, K$ are real, both $\Phi_1$ and $\Phi_2$ are CP and exactly $T$-invariant ($T_{10} \circ \Phi_1 = \Phi_1$, $T_{10} \circ \Phi_2 = \Phi_2$), hence PPT. Their exact integer Choi matrices $J_1 \in \mathbb{Z}^{60 \times 60}$ (rank $15$), $J_2 \in \mathbb{Z}^{100 \times 100}$ (rank $20$), and composite Choi matrix $Z_{6 \times 10} = J(\Phi_2 \circ \Phi_1) \in \mathbb{Z}^{60 \times 60}$ (rank $45$, kernel dimension $15$) are verified PSD and $T$-invariant by exact rational $LDL^T$ (`verify_all.py` `[T1.5 PASS]`).

### 1.3 Zero-Float Proof of Zero Product Vectors in $\operatorname{ran}(Z_{6 \times 10})$ and $\operatorname{ran}(Z_{10 \times 6})$

For any $x = (x_0, x_1, x_2)^T \in \mathbb{C}^3 \setminus \{0\}$, set $M(x) := x_0 M_0 + x_1 M_1 + x_2 M_2 \in \mathbb{C}^{6 \times 5}$ and $W_x := \operatorname{rowspan}(M(x)) \subseteq \mathbb{C}^5$. Since $K_r x$ equals the $r$-th row of $M(x)$ and $M_i$ are real:
- For $u = x^{\otimes 2}$ (i.e., coordinate vector $u_I(x) = x^I$ in the $|u_I\rangle$ basis), $\bar{u} u^T = (\bar{x} x^T)^{\otimes 2}$, so $\Phi_1(\bar{u} u^T)$ is supported on $\Lambda^2(\overline{W_x})$.
- For $v = x^{\otimes 3}$ (coordinate vector $v_J(x) = x^J$), $v v^* = (x x^*)^{\otimes 3}$, so $\Phi_2'(v v^*)$ is supported on $\Lambda^3(W_x)$.
- Whenever $\operatorname{rank} M(x) \le 4$, $\dim W_x \le 4$, so for every $\alpha \in \Lambda^2(\overline{W_x})$ and $\beta \in \Lambda^3(W_x)$ we have $\bar{\alpha} \wedge \beta \in \Lambda^5(W_x) = \{0\}$, hence $\langle \alpha, K^* \beta \rangle = 0$ and
  $$\langle u(x) \otimes v(x) \mid Z_{6 \times 10} \mid u(x) \otimes v(x) \rangle = \operatorname{Tr}\bigl(K^* \Phi_2'(v v^*) K \Phi_1(\bar{u} u^T)\bigr) = 0.$$
Thus $u(x) \otimes v(x) \in \ker(Z_{6 \times 10})$ for every point $x$ in the rank-loss locus $X = \{[x] \in \mathbb{P}^2(\mathbb{C}) : \operatorname{rank} M(x) \le 4\}$.

**Theorem 1.2 (Zero-Float Non-EB Certification).** The rank-loss locus $X \subset \mathbb{P}^2(\mathbb{C})$ consists of $15$ distinct complex points in the affine chart $x_0 = 1$ with Galois group $\operatorname{Gal}(X/\mathbb{Q}) = S_{15}$, no nonzero polynomial of degree $\le 4$ vanishes on $X$, the $15$ product vectors $\{u(p) \otimes v(p) : p \in X\}$ span $\ker(Z_{6 \times 10})$, and neither $\operatorname{ran}(Z_{6 \times 10})$ nor $\operatorname{ran}(Z_{10 \times 6})$ contains any nonzero product vector. Consequently, $\Phi_2 \circ \Phi_1$ (and its transpose $\Psi_2 \circ \Psi_1$) is strictly non-entanglement-breaking and has zero distillable secret key.

*Proof.* Every algebraic check below is executed over $\mathbb{Q}$ and $\mathbb{F}_p$ with zero floating-point arithmetic in `verify_all.py`:

1. **No points at infinity (`[T1.2 PASS]`):** Let $m_0, \dots, m_5 \in \mathbb{Z}[x_1, x_2]$ be the six $5 \times 5$ minors of $M(1, x_1, x_2)$, and let $C_5 \in \mathbb{Z}^{6 \times 6}$ be the coefficient matrix of their homogeneous degree-$5$ parts $m_k(0, x_1, x_2)$ in the basis $\{x_1^5, x_1^4 x_2, \dots, x_2^5\}$. Exact Gaussian elimination gives
   $$\det(C_5) = -20\,474\,916\,615\,172\,622\,389\,282\,435\,584 \ne 0.$$
   Hence $m_0(0, x_1, x_2), \dots, m_5(0, x_1, x_2)$ span all of $\mathbb{C}[x_1, x_2]_5$ (including $x_1^5$ and $x_2^5$), so $X$ has no points on the line $x_0 = 0$. Moreover, multiplying by $C_5^{-1}$ reduces every degree-$5$ monomial modulo $I = (m_0, \dots, m_5)$ to a $\mathbb{Q}$-linear combination of the $15$ monomials $\mathcal{B} = \{x_1^i x_2^j : i + j \le 4\}$, so $\mathcal{B}$ spans $A := \mathbb{Q}[x_1, x_2]/I$.

2. **Exact 15-dimensional quotient ring (`[T1.3 PASS]`):** Using the reduction matrix $-C_5^{-1} C_{\mathrm{low}}$, form the $15 \times 15$ rational multiplication operators $T_{x_1}, T_{x_2} \in M_{15}(\mathbb{Q})$ on $\operatorname{span}(\mathcal{B})$. Direct rational multiplication verifies $T_{x_1} T_{x_2} = T_{x_2} T_{x_1}$, $\{b(T_{x_1}, T_{x_2}) e_1 : b \in \mathcal{B}\} = \{e_1, \dots, e_{15}\}$, and $m_k(1, T_{x_1}, T_{x_2}) e_1 = 0$ for $k = 0, \dots, 5$. By commutativity and cyclicity of $e_1$, $f \mapsto f(T_{x_1}, T_{x_2}) e_1$ is a surjective $\mathbb{Q}$-algebra homomorphism $A \twoheadrightarrow \mathbb{Q}^{15}$. Since $|\mathcal{B}| = 15$ spans $A$, $\mathcal{B}$ is a $\mathbb{Q}$-basis of $A$: **no nonzero polynomial of degree $\le 4$ lies in $I$**.

3. **Radicality and $\operatorname{Gal}(X/\mathbb{Q}) = S_{15}$ (`[T1.4 PASS]`):** The vectors $\{T_{x_2}^k e_1\}_{k=0}^{14}$ form a basis of $\mathbb{Q}^{15}$, giving the exact monic degree-$15$ characteristic (and minimal) polynomial $F(t) = \det(t I_{15} - T_{x_2}) \in \mathbb{Q}[t]$. Exact Euclidean division yields $\gcd(F, F') = 1$ in $\mathbb{Q}[t]$, so $T_{x_2}$ has $15$ distinct eigenvalues $\lambda_1, \dots, \lambda_{15} \in \mathbb{C}$, $T_{x_1} = h(T_{x_2})$ for a unique $h \in \mathbb{Q}[t]$ ($\deg h \le 14$), and $I = I(X)$ is radical with $X = \{(1 : h(\lambda_j) : \lambda_j)\}_{j=1}^{15}$. Clearing denominators to a primitive $\tilde{F} \in \mathbb{Z}[t]$, the three primes $p \in \{103, 53, 73\}$ do not divide $\operatorname{lc}(\tilde{F})$, leave $\tilde{F} \bmod p$ squarefree, and yield distinct-degree factorizations:
   - $p = 103$: degrees $[15]$ (a $15$-cycle $\implies G = \operatorname{Gal}(F/\mathbb{Q})$ is transitive),
   - $p = 53$: degrees $[1, 14]$ (a $14$-cycle fixing one root $\implies G$ is $2$-transitive, hence primitive),
   - $p = 73$: degrees $[1, 2, 5, 7]$ (whose $35$th power is a single transposition).
   By Dedekind's theorem and Jordan's theorem (a primitive subgroup of $S_n$ containing a transposition is $S_n$), $G = S_{15}$.

4. **Exact kernel identification (`[T1.6 PASS]`):** Let $V_{60 \times 15} \in \mathbb{Q}^{60 \times 15}$ be the matrix whose $(I, J)$-th row gives $x^I x^J \bmod I$ in basis $\mathcal{B}$. All $15$ standard unit rows appear in $V_{60 \times 15}$ (so $\operatorname{rank} V_{60 \times 15} = 15 = \dim \ker Z_{6 \times 10}$), and exact rational multiplication confirms $Z_{6 \times 10} V_{60 \times 15} = 0$. Hence $\ker(Z_{6 \times 10}) = \operatorname{span}\{u(p) \otimes v(p) : p \in X\}$.

5. **Zero product vectors in $\operatorname{ran}(Z_{6 \times 10})$:** A nonzero product vector $a \otimes b \in \mathbb{C}^6 \otimes \mathbb{C}^{10}$ lies in $\operatorname{ran}(Z_{6 \times 10}) = \ker(Z_{6 \times 10})^\perp$ if and only if $\langle u(p) \mid a \rangle \langle v(p) \mid b \rangle = 0$ for all $p \in X$, i.e., $q(p) c(p) = 0$ for all $p \in X$ where $q \in \mathbb{C}[x_0, x_1, x_2]_2$ and $c \in \mathbb{C}[x_0, x_1, x_2]_3$ are nonzero homogeneous polynomials of degrees $2$ and $3$. Set $S_q = \{p \in X : q(p) = 0\}$ and $S_c = \{p \in X : c(p) = 0\}$, so $|S_q| + |S_c| \ge 15$. Let $V_d \in K^{15 \times \binom{d+2}{2}}$ be the evaluation matrix of degree-$d$ monomials on $X$ over the splitting field $K$ of $F$. If $|S_q| \ge 6$, some $6 \times 6$ minor of $V_2$ vanishes in $K$; since $\operatorname{Gal}(K/\mathbb{Q}) = S_{15}$ acts transitively on all $6$-subsets of $X$, every $6 \times 6$ minor of $V_2$ vanishes, so $\operatorname{rank} V_2 \le 5$ and a nonzero conic vanishes on all of $X$, contradicting Step 2. Likewise, if $|S_c| \ge 10$, transitivity of $S_{15}$ on $10$-subsets forces $\operatorname{rank} V_3 \le 9$ and a nonzero cubic vanishing on all of $X$, contradicting Step 2. Thus $|S_q| \le 5$ and $|S_c| \le 9$, contradicting $|S_q| + |S_c| \ge 15$. Symmetry under swapping factors gives the identical conclusion for $Z_{10 \times 6}$. Finally, because $Z_{6 \times 10}$ is PPT and has no product vector in its range, it is strictly entangled and has zero distillable secret key (following the zero-key criterion for PPT states with no product vectors in range, e.g., OpenAI Sept 2026 Theorem 5.3). $\square$

### 1.4 Trace-Preserving Completions and a Dimension-16/17 PPT Channel Square

**Corollary 1.3 (Zero-Leakage $M_{10}$ Pair and Dimension-16 Single-Channel PPT Square).**
Let $H_2 := \Phi_2^*(I_{10}) \in \mathbb{Z}^{10 \times 10}$ and $G := \Phi_1^*(H_2) \in \mathbb{Z}^{6 \times 6}$. Exact rational $LDL^T$ (`verify_all.py` `[T1.7 PASS]`) certifies $H_2 \succ 0$ and $G \succ 0$. Define the real-congruence normalized maps
$$\widetilde{\Phi}_1(X) := H_2^{1/2}\,\Phi_1(G^{-1/2} X G^{-1/2})\,H_2^{1/2} : M_6 \to M_{10}, \qquad \widetilde{\Phi}_2(Y) := \Phi_2(H_2^{-1/2} Y H_2^{-1/2}) : M_{10} \to M_{10}.$$
Then:
1. Both $\widetilde{\Phi}_1$ and $\widetilde{\Phi}_2$ are CPTP and exactly $T$-invariant (hence PPT), and $(\widetilde{\Phi}_2 \circ \widetilde{\Phi}_1)(X) = (\Phi_2 \circ \Phi_1)(G^{-1/2} X G^{-1/2})$ has Choi matrix $(G^{-1/2} \otimes I_{10}) Z_{6 \times 10} (G^{-1/2} \otimes I_{10})$.
2. Padding $\widetilde{\Phi}_1$ to $\overline{\Phi}_1(X_6 \oplus X_4) := \widetilde{\Phi}_1(X_6) + \operatorname{Tr}(X_4) I_{10}/10$ yields two trace-preserving PPT channels on $M_{10}(\mathbb{C})$ whose composition is non-EB and restricts on $M_6 \oplus 0_4$ to $\widetilde{\Phi}_2 \circ \widetilde{\Phi}_1$.
3. On $\mathbb{C}^{16} = \mathbb{C}^6 \oplus \mathbb{C}^{10}$ (with projections $P_6, P_{10}$), the **single channel**
   $$\Theta(\rho) := 0_6 \oplus \bigl(\widetilde{\Phi}_1(P_6 \rho P_6) + \widetilde{\Phi}_2(P_{10} \rho P_{10})\bigr) : M_{16}(\mathbb{C}) \to M_{16}(\mathbb{C})$$
   is **trace-preserving** ($\operatorname{Tr}\Theta(\rho) = \operatorname{Tr}(P_6\rho P_6) + \operatorname{Tr}(P_{10}\rho P_{10}) = \operatorname{Tr}(\rho)$) and **exactly $T$-invariant (PPT)**, with square
   $$\Theta^2(\rho) = 0_6 \oplus \bigl((\widetilde{\Phi}_2 \circ \widetilde{\Phi}_1)(P_6 \rho P_6) + \widetilde{\Phi}_2^2(P_{10} \rho P_{10})\bigr),$$
   which is strictly non-EB (and by Theorem 2 below admits **no 6-receiver extension**).
4. **Exact rational completions without square roots (`[T1.8 PASS]`):** Adding one absorbing flag dimension yields exact integer-scaled trace-preserving PPT channels in the OpenPhysics-Bench JSON schema: a $d = 11$ pair (`certificate_d11.json`, scales $S_1 = 4{,}676{,}486$, $S_2 = 175{,}601{,}855$) and a $d = 17$ **single-channel PPT square** (`certificate_d17_square.json`, scale $S = 175{,}601{,}855$, block weight $c_1 = 37$) whose live $M_6 \to M_{10}$ corner equals $37 Z_{6 \times 10}$ entrywise.

*Remark 1.4 (Comparison with OpenAI Theorem 1.3).* OpenAI's $d = 21$ single-channel PPT square used $\mathbb{C}^{10} \oplus \mathbb{C}^{10} \oplus \mathbb{C}^1$. Applying the 2-block shift $\Theta_{\mathrm{oai}}(X_{10} \oplus Y_6) = \widetilde{\Phi}_2^{\mathrm{oai}}(Y_6) \oplus \widetilde{\Phi}_1^{\mathrm{oai}}(X_{10})$ directly to OpenAI's $10 \leftrightarrow 6$ pair also gives a $d = 16$ (zero-leakage) / $d = 17$ (exact rational) non-EB PPT square, though with a $10$-receiver obstruction rather than our $6$-receiver obstruction.

---

## 2. Theorem 2: 6-Receiver Obstruction and Certified 2-Extendibility (Sharing Limit $\in [2, 5]$)

### 2.1 Self-Contained Unextendible Product-Kernel Sharing Bound

**Theorem 2.1 (Input-Dimension Sharing Obstruction; cf. Soga `#462`).**
Let $\rho_{AB} \ge 0$ be a nonzero PSD operator on $\mathbb{C}^{d_A} \otimes \mathbb{C}^{d_B}$ whose kernel contains a set of product vectors $\mathcal{S} = \{|u_i\rangle \otimes |v_i\rangle : i \in I\}$ that is *unextendible* (no nonzero product vector $|a\rangle \otimes |b\rangle \in \mathbb{C}^{d_A} \otimes \mathbb{C}^{d_B}$ is orthogonal to all of $\mathcal{S}$). Then $\rho_{AB}$ admits **no $d_A$-receiver extension** $\sigma_{A B_1 \dots B_{d_A}} \ge 0$ satisfying $\operatorname{Tr}_{\setminus B_j}(\sigma) = \rho_{AB}$ for $j = 1, \dots, d_A$ (even without permutation symmetry).

*Proof.* We prove by induction on $d = \dim V_A \ge 1$ that if $r \ge d$ and $|\psi\rangle \in V_A \otimes (\mathbb{C}^{d_B})^{\otimes r}$ is a nonzero vector satisfying $(\langle u_i|_A \otimes \langle v_i|_{B_j}) |\psi\rangle = 0$ for all $i \in I$ and $j \in \{1, \dots, r\}$, then there exists a nonzero product vector $|a\rangle \otimes |b\rangle \in V_A \otimes \mathbb{C}^{d_B}$ orthogonal to all of $\mathcal{S}$.
- *Base case ($d = 1$):* Write $V_A = \mathbb{C}|a\rangle$ ($a \ne 0$), so $|\psi\rangle = |a\rangle \otimes |\phi\rangle$ with $|\phi\rangle \ne 0$. Choose $c_2, \dots, c_r \in \mathbb{C}^{d_B}$ so $|b\rangle := \langle c_2, \dots, c_r|_{B_2\dots B_r}|\phi\rangle \ne 0$. For every $i \in I$, slot $j = 1$ yields $0 = \langle u_i | a\rangle \langle v_i | b\rangle$, so $|a\rangle \otimes |b\rangle \perp \mathcal{S}$.
- *Inductive step ($d \ge 2$):* Set $I_{\mathrm{act}} := \{i \in I : u_i \not\perp V_A\}$.
  - *Case A:* There exists $i_0 \in I_{\mathrm{act}}$ such that $|\psi'\rangle := \langle v_{i_0}|_{B_1}|\psi\rangle \ne 0$ in $V_A \otimes (\mathbb{C}^{d_B})^{\otimes (r-1)}$. By the slot-$1$ condition, $\langle u_{i_0}|_A |\psi'\rangle = 0$, so $|\psi'\rangle \in V'_A \otimes (\mathbb{C}^{d_B})^{\otimes (r-1)}$ where $V'_A := V_A \cap u_{i_0}^\perp$ has $\dim V'_A = d - 1 \le r - 1$. Since $|\psi'\rangle$ inherits the annihilation conditions on slots $2, \dots, r$, the induction hypothesis gives a nonzero product vector in $V'_A \otimes \mathbb{C}^{d_B} \subseteq V_A \otimes \mathbb{C}^{d_B}$ orthogonal to $\mathcal{S}$.
  - *Case B:* $\langle v_i|_{B_1}|\psi\rangle = 0$ for all $i \in I_{\mathrm{act}}$. Since $|\psi\rangle \ne 0$, pick $|a\rangle \in V_A$ and $c_2, \dots, c_r \in \mathbb{C}^{d_B}$ such that $|b\rangle := \langle a|_A \langle c_2, \dots, c_r|_{B_2\dots B_r} |\psi\rangle \ne 0$. Then $\langle v_i | b\rangle = 0$ for every $i \in I_{\mathrm{act}}$, while $\langle u_i | a\rangle = 0$ for every $i \in I \setminus I_{\mathrm{act}}$ (since $u_i \perp V_A$). Thus $|a\rangle \otimes |b\rangle \perp \mathcal{S}$.

Finally, if a $d_A$-extension $\sigma \ge 0$ of $\rho_{AB}$ existed, any nonzero $|\psi\rangle \in \operatorname{ran}(\sigma)$ would satisfy $\operatorname{Tr}_{\setminus B_j}(|\psi\rangle\langle\psi|) \ll \rho_{AB}$ and hence $(\langle u_i|_A \otimes \langle v_i|_{B_j})|\psi\rangle = 0$ for all $i \in I$ and $j = 1, \dots, d_A$, contradicting unextendibility of $\mathcal{S}$. $\square$

**Corollary 2.2 (No 6-Receiver Extension).**
By Theorem 1.2, $\ker(Z_{6 \times 10})$ is spanned by $15$ product vectors with no orthogonal product vector, and $d_A = 6$. Therefore $Z_{6 \times 10}$, its zero-leakage $M_{10}$ channel embedding $\widetilde{\Phi}_2 \circ \overline{\Phi}_1$, and the $M_{16}$ PPT channel square $\Theta^2$ (since $\Theta^2(X_6 \oplus 0_{10})$ is supported entirely on $0_6 \oplus M_{10}$ with zero trace leakage) all admit **no 6-receiver extension**.

### 2.2 Zero-Float Certified Symmetric 2-Extension of $Z_{6 \times 10}$

**Theorem 2.3 (Exact Symmetric 2-Extension and Sharing Limit $\in [2, 5]$).**
The exact integer composite Choi matrix $Z_{6 \times 10}$ admits an exact symmetric 2-extension $\sigma_{A B_1 B_2} \ge 0$ ($\operatorname{Swap}_{B_1 B_2} \sigma \operatorname{Swap}_{B_1 B_2} = \sigma$, $\operatorname{Tr}_{B_2}(\sigma) = Z_{6 \times 10}$). Consequently, $\widetilde{\Phi}_2 \circ \widetilde{\Phi}_1 : M_6 \to M_{10}$ (and $\widetilde{\Phi}_2 \circ \overline{\Phi}_1$ on $M_{10}$) is antidegradable, and the exact unflagged receiver sharing limit of $Z_{6 \times 10}$ (and $\Theta^2|_{M_6}$) lies in **$[2, 5]$**.

*Proof (Finite-Dimensional Moore–Penrose / Banach Lifting, Zero-Float Verified in `verify_2ext.py`).*
1. Over $\mathbb{Q}$, $\ker(Z_{6 \times 10})$ has dimension $15$. The exact rational kernel-annihilated parity subspaces
   $$\mathcal{H}_+ = \bigl(\mathbb{Q}^6 \otimes \mathrm{Sym}^2 \mathbb{Q}^{10}\bigr) \cap \ker(K_0^T \otimes I_{10}), \qquad \mathcal{H}_- = \bigl(\mathbb{Q}^6 \otimes \Lambda^2 \mathbb{Q}^{10}\bigr) \cap \ker(K_0^T \otimes I_{10})$$
   have exact dimensions $\dim \mathcal{H}_+ = 180$ (out of $330$) and $\dim \mathcal{H}_- = 135$ (out of $270$; the $15$ syzygies arise from $v_i \wedge v_i = 0$ on $\Lambda^2$). Multiplying exact rational RREF bases by integer dyadic preconditioners $U_+ \in \mathbb{Z}^{180 \times 180}$, $U_- \in \mathbb{Z}^{135 \times 135}$ produces exact rational frames $B_+ \in \mathbb{Q}^{600 \times 180}$ and $B_- \in \mathbb{Q}^{600 \times 135}$ lying *identically* in $\mathcal{H}_+$ and $\mathcal{H}_-$ (zero kernel error, zero swap-parity error).
2. Let $V \in \mathbb{Q}^{60 \times 45}$ be the dyadic compression matrix stored in `hodge23_6x10_2ext_cert.npz`. Exact rational rank computation verifies $\operatorname{rank}_{\mathbb{Q}}(V^T Z_{6 \times 10}) = 45 = \operatorname{rank}(Z_{6 \times 10})$, so $V^T : \operatorname{ran}(Z_{6 \times 10}) \to \mathbb{R}^{45}$ is bijective and the compressed marginal map $\mathcal{M}_V(X_+, X_-) := V^T \operatorname{Tr}_{B_2}(B_+ X_+ B_+^T + B_- X_- B_-^T) V$ determines the full $60 \times 60$ marginal uniquely on $\operatorname{Sym}(\operatorname{ran} Z_{6 \times 10})$.
3. For the exact dyadic interior blocks $X_+^{(0)} \in \mathbb{Q}^{180 \times 180}$, $X_-^{(0)} \in \mathbb{Q}^{135 \times 135}$ (denominator $S_X = 2^{36}$) and $\delta = 215{,}494 / 2^{36} \approx 3.136 \times 10^{-6}$, exact arbitrary-precision integer Cholesky + Gershgorin diagonal dominance proves $X_+^{(0)} \succeq \delta I_{180}$ and $X_-^{(0)} \succeq \delta I_{135}$.
4. Exact rational Kraus contractions enclosed on the $2^{-44}$ dyadic grid (with exact rational Cauchy–Schwarz perturbation bounds) certify $R_{\mathrm{ub}} \le 2.346 \times 10^{-10}$ where $\Delta_V := V^T (Z_{6 \times 10} / S_T) V - \mathcal{M}_V(X_+^{(0)}, X_-^{(0)})$, and overflow-checked exact integer arithmetic on the $\sqrt{2}$-free $1035 \times 1035$ rational Gram matrix $G_{\mathrm{rat}} = D_2^{1/2} (\mathcal{M}_V \mathcal{M}_V^*) D_2^{1/2}$ ($D_2 = \operatorname{diag}(1 \text{ on diag}, 2 \text{ on off-diag})$) certifies $G_{\mathrm{rat}} - \frac{9}{128} D_2 - L_G L_G^T$ is strictly diagonally dominant (exact integer Gershgorin margin $30\,122\,951\,703\,627\,401 > 0$) while $\|\mathcal{M}_V \mathcal{M}_V^* - \widehat{G}\|_{\mathrm{op}} \le 3.150 \times 10^{-4} < \frac{1}{128}$, proving $\lambda_{\min}(\mathcal{M}_V \mathcal{M}_V^*) \ge \frac{1}{16}$ exactly.
5. Exact rational arithmetic verifies $R_{\mathrm{ub}}^2 \le 5.502 \times 10^{-20} < 6.146 \times 10^{-13} = \frac{1}{16}\delta^2$ (**certified safety factor $\ge 3{,}342\times$**, zero floats; verbatim output in `check_output.txt`). Thus the exact Moore–Penrose correction $(\delta X_+, \delta X_-) = \mathcal{M}_V^* (\mathcal{M}_V \mathcal{M}_V^*)^{-1} \Delta_V$ satisfies $\|\delta X_\pm\|_{\mathrm{op}} \le \|\delta X\|_F \le 4 \|\Delta_V\|_F < \delta$, so $X_\pm^{\mathrm{exact}} = X_\pm^{(0)} + \delta X_\pm \succ 0$ gives an exact symmetric 2-extension $\sigma = S_T (B_+ X_+^{\mathrm{exact}} B_+^T + B_- X_-^{\mathrm{exact}} B_-^T)$ with $\operatorname{Tr}_{B_2}(\sigma) = Z_{6 \times 10}$. $\square$

*(Numerical remark on 3-extendibility: Independent BLAS $S_3$-decomposed FISTA on $\mathrm{Sym}^3 \oplus \Lambda^3 \oplus \mathrm{Hook}(2,1)$ — non-certified, reported strictly as supporting evidence — achieved relative marginal residual $9.997 \times 10^{-6}$ on $Z_{10\times 6}$ and $1.019 \times 10^{-4}$ at iteration 600 on $Z_{6\times 10}$, suggesting the true sharing limit of $Z_{6 \times 10}$ lies in $\{3, 4, 5\}$.)*

---

## 3. Theorem 3: Classification of $d \le 12$ Hodge Lifts and Universal Support-Collapse Obstruction

Consider a general exterior-power Hodge lift from a symmetric $(m \times b)$ PPT pencil $L : M_a(\mathbb{C}) \to M_b(\mathbb{C})$ ($a \ge 3$, $b \ge 3$) with $k_1 + k_2 = b$ ($k_1, k_2 \ge 1$), mapping
$$\mathrm{Sym}^{k_1} \mathbb{C}^a \xrightarrow{\Phi_1} \Lambda^{k_1} \mathbb{C}^b \xrightarrow[\sim]{K} \Lambda^{k_2} \mathbb{C}^b \xrightarrow{\Phi_2} \mathrm{Sym}^{k_2} \mathbb{C}^a,$$
with local dimensions $d_A = \binom{a+k_1-1}{k_1}$, $d_M = \binom{b}{k_1}$, $d_B = \binom{a+k_2-1}{k_2}$. For isolated rank-loss points on $\mathbb{P}^{a-1}$ (codimension $a - 1 = m - b + 1$, so $m = b + a - 2$), the Porteous formula gives degree $N = \binom{b+a-2}{a-1}$, and eliminating product vectors in $\operatorname{ran}(Z)$ requires $(d_A - 1) + (d_B - 1) < N$.

**Theorem 3.1 (Exhaustive Classification in $d \le 12$ and Universal Support-Collapse No-Go).**
1. Among all architectures $(a, b, k_1, k_2)$ with $a \ge 3$, $k_1 + k_2 = b \ge 3$, $k_1 \le k_2$, and $\max(d_A, d_M, d_B) \le 12$, there are exactly $6$ valid tuples, and **only two** satisfy $(d_A - 1) + (d_B - 1) < N$:
   - $(a, b, k_1, k_2) = (4, 4, 2, 2)$: $10 \to 6 \to 10$, $N = 20$, $(d_A-1)+(d_B-1) = 18 < 20$ *(OpenAI Sept 2026)*;
   - $(a, b, k_1, k_2) = (3, 5, 2, 3)$: $6 \to 10 \to 10$ (and $10 \to 10 \to 6$), $N = 15$, $(d_A-1)+(d_B-1) = 14 < 15$ *(Theorem 1 above)*.
2. For **every** $a \ge 3$ and **every** $k_1, k_2 \ge 1$ with $k_1 + k_2 = b \ge 3$, let $K_{\mathrm{diag}} := \operatorname{span}\{x^{\otimes k_1} \otimes x^{\otimes k_2} : x \in \mathbb{C}^a\} \subseteq \mathrm{Sym}^{k_1}\mathbb{C}^a \otimes \mathrm{Sym}^{k_2}\mathbb{C}^a$. Then $\dim K_{\mathrm{diag}} = \binom{a+b-1}{b}$ satisfies
   $$\binom{a+b-1}{b} < \frac{1}{2}\, d_A (d_B + 1)$$
   (whereas equality holds *only* at $k_1 = k_2 = 1$). Consequently, any composite Choi state whose kernel is contained in $K_{\mathrm{diag}}$ has symmetric 2-extension support dimension
   $$\dim \mathcal{H}_+ \ge d_A \binom{d_B + 1}{2} - d_B \dim K_{\mathrm{diag}} \ge d_B \cdot \frac{a(a-1)(a-2)}{12} > 0,$$
   so **no exterior-power Hodge lift of any dimension or order can collapse $\mathcal{H}_+$ via diagonal rank-loss kernels**.

*Proof.* Part (1) is a finite enumeration verified in `verify_all.py` (`[T3.1 PASS]`). For Part (2), the Veronese multiplication map identifies $K_{\mathrm{diag}}$ isomorphically with $\mathrm{Sym}^b \mathbb{C}^a$, so $\dim K_{\mathrm{diag}} = \binom{a+b-1}{b}$, and each kernel vector imposes at most $d_B$ linear constraints on $\mathbb{C}^{d_A} \otimes \mathrm{Sym}^2 \mathbb{C}^{d_B}$, yielding $\dim \mathcal{H}_+ \ge d_B\bigl(\frac{1}{2} d_A(d_B + 1) - \binom{a+b-1}{b}\bigr)$. Set $R(a, k_1, k_2) := \binom{a+k_1+k_2-1}{k_1+k_2} / (d_A d_B) = \prod_{j=1}^{k_1} t_j(a, k_2)$, where
$$t_j(a, k_2) := \frac{j(a + k_2 + j - 1)}{(k_2 + j)(a + j - 1)} = 1 - \frac{k_2 (a - 1)}{(k_2 + j)(a + j - 1)} \in (0, 1)$$
is strictly decreasing in $a$.
- **Case $k_1 = 1, k_2 \ge 2$:** Here $d_A = a$. For $k_2 = 2$, direct expansion gives $\frac{1}{2} a\bigl(\binom{a+1}{2}+1\bigr) - \binom{a+2}{3} = \frac{a(a-1)(a-2)}{12} > 0$ for all $a \ge 3$. For $k_2 \ge 3$ and $a \ge 3$, writing $\binom{a+k_2}{k_2+1} = \frac{a+k_2}{k_2+1} d_B$ gives
  $$\frac{1}{2} a(d_B + 1) - \binom{a+k_2}{k_2+1} = \frac{a(k_2 - 1) - 2k_2}{2(k_2 + 1)}\, d_B + \frac{a}{2}.$$
  Since $\frac{a(k_2-1)-2k_2}{2(k_2+1)} = \frac{a-2}{2} - \frac{a-1}{k_2+1}$ is strictly increasing in $k_2$, its value for $k_2 \ge 3$ is at least $\frac{a-3}{4} \ge 0$. At $a = 3$ this yields $\ge \frac{3}{2} > \frac{1}{2} = \frac{3\cdot 2\cdot 1}{12}$; for $a \ge 4$ we have $\frac{a-3}{4} \ge \frac{1}{4}$ and $d_B = \binom{a+k_2-1}{k_2} \ge \binom{a+2}{3} = \frac{a(a+1)(a+2)}{6} > \frac{a(a-1)(a-2)}{3}$, so $\frac{a-3}{4} d_B > \frac{a(a-1)(a-2)}{12}$.
- **Case $k_1 \ge 2, k_2 = 1$:** Here $d_B = a$, so $\frac{1}{2} d_A (a+1) - \binom{a+k_1}{k_1+1} = d_A \cdot \frac{(a-1)(k_1-1)}{2(k_1+1)} \ge \binom{a+1}{2} \cdot \frac{a-1}{6} = \frac{a(a+1)(a-1)}{12} > \frac{a(a-1)(a-2)}{12}$.
- **Case $k_1 \ge 2, k_2 \ge 2$:** Since $t_j < 1$ and decreases in $a$, $R(a, k_1, k_2) \le t_1(3, k_2) t_2(3, k_2) = \frac{(k_2+3)(k_2+4)}{6(k_2+1)(k_2+2)} \le \frac{5 \cdot 6}{6 \cdot 3 \cdot 4} = \frac{5}{12} < \frac{1}{2}$. Thus $\frac{1}{2} d_A(d_B+1) - \binom{a+b-1}{b} \ge \frac{1}{12} d_A d_B + \frac{1}{2} d_A \ge \frac{1}{12} \binom{a+1}{2}^2 + \frac{a}{2} > \frac{a(a-1)(a-2)}{12}$.
- **Equality at $k_1 = k_2 = 1$:** $\binom{a+1}{2} = \frac{1}{2} a(a+1)$. $\square$

---

## 4. Theorem 4: Exact Obstructions to Universal Antidegradability Proof Routes

Recall that a bipartite PPT operator $J_{AB}$ is **Right-DSE** (decomposable symmetric-extendible; Sinapsi, July 2026) if $J_{AB} = \operatorname{Tr}_{B_2}(P_{A B_1 B_2} + Q_{A B_1 B_2}^{T_A})$ with $P, Q \ge 0$ invariant under swapping $B_1 \leftrightarrow B_2$ (and **Left-DSE** under swapping $A \leftrightarrow B$). By four lines of Choi link positivity, if *either* PPT factor $\Phi_1$ or $\Phi_2$ is Right-DSE, then $\Phi_2 \circ \Phi_1$ is automatically 2-extendible (antidegradable): if $\Phi_2 = \mathcal{E}_1 + \mathcal{E}_2 \circ T_M$ with $\mathcal{E}_i$ 2-extendible, then $\Phi_2 \circ \Phi_1 = \mathcal{E}_1 \circ \Phi_1 + \mathcal{E}_2 \circ (T_M \circ \Phi_1)$; if $J(\Phi_1) = \operatorname{Tr}_{M_2}(P + Q^{T_A})$, then $\sigma = (\mathrm{id}_A \otimes \Phi_2 \otimes \Phi_2)(P) + [(\mathrm{id}_A \otimes (T_B \circ \Phi_2)^{\otimes 2})(Q)]^T$ is a symmetric 2-extension of $J(\Phi_2 \circ \Phi_1)$.

### 4.1 Theorem 4a: Extremal 6-Term Bell-Pair Unital PPT Channel $\mathcal{N}_{\mathrm{ext}}$ on $M_4$

Define the six orthonormal Bell-type vectors in $\mathbb{C}^4 \otimes \mathbb{C}^4$:
$$
|\psi_1\rangle = \frac{|00\rangle + |11\rangle}{\sqrt{2}}, \quad
|\psi_2\rangle = \frac{|22\rangle + |33\rangle}{\sqrt{2}}, \quad
|\psi_3\rangle = \frac{|01\rangle - |23\rangle}{\sqrt{2}},
$$
$$
|\psi_4\rangle = \frac{|10\rangle + |32\rangle}{\sqrt{2}}, \quad
|\psi_5\rangle = \frac{|03\rangle - |30\rangle}{\sqrt{2}}, \quad
|\psi_6\rangle = \frac{|12\rangle - |21\rangle}{\sqrt{2}},
$$
and set $P_{\mathrm{ext}} := \sum_{k=1}^6 |\psi_k\rangle\langle\psi_k|$, normalized state $\rho_{\mathrm{ext}} := \frac{1}{6} P_{\mathrm{ext}}$, and Choi matrix $J_{\mathrm{ext}} := \frac{2}{3} P_{\mathrm{ext}}$ of a channel $\mathcal{N}_{\mathrm{ext}} : M_4(\mathbb{C}) \to M_4(\mathbb{C})$.

**Theorem 4.1 (Exact Analytic Non-DSE Extremal Channel on $M_4$).**
1. **Unital CPTP PPT:** $P_{\mathrm{ext}}^2 = P_{\mathrm{ext}}$, $(P_{\mathrm{ext}}^{T_A})^2 = P_{\mathrm{ext}}^{T_A}$ (its partial transpose is the rank-6 projector onto the six disjoint pairs $\frac{|00\rangle-|33\rangle}{\sqrt{2}}, \frac{|11\rangle-|22\rangle}{\sqrt{2}}, \frac{|01\rangle+|10\rangle}{\sqrt{2}}, \frac{|23\rangle+|32\rangle}{\sqrt{2}}, \frac{|03\rangle-|21\rangle}{\sqrt{2}}, \frac{|12\rangle+|30\rangle}{\sqrt{2}}$), and $\operatorname{Tr}_A(J_{\mathrm{ext}}) = \operatorname{Tr}_B(J_{\mathrm{ext}}) = I_4$.
2. **Exact CCNR Norm:** The realignment matrix satisfies $R(P_{\mathrm{ext}})^T R(P_{\mathrm{ext}}) = \frac{1}{4} I_{16} + 2|\Omega_4\rangle\langle\Omega_4|$, hence $\|R(\rho_{\mathrm{ext}})\|_1 = \frac{1}{6}(\frac{3}{2} + 15 \cdot \frac{1}{2}) = \frac{3}{2}$.
3. **Exact Simultaneous Violation of 2-Extendibility, Right-$k$-DSE, and Left-$k$-DSE ($\forall k \ge 2$):** Let $Q_+ : \mathbb{C}^4 \otimes \mathrm{Sym}^2 \mathbb{C}^4 \hookrightarrow \mathbb{C}^4 \otimes (\mathbb{C}^4)^{\otimes 2}$ and $Q_- : \mathbb{C}^4 \otimes \Lambda^2 \mathbb{C}^4 \hookrightarrow \mathbb{C}^4 \otimes (\mathbb{C}^4)^{\otimes 2}$ be the canonical isometric inclusions. For every $A \in \{P_{\mathrm{ext}}, P_{\mathrm{ext}}^{T_A}, F P_{\mathrm{ext}} F, F P_{\mathrm{ext}}^{T_A} F\}$ (where $F$ swaps $\mathbb{C}^4 \otimes \mathbb{C}^4$), the operators $M_+ := Q_+^T (A \otimes I_4) Q_+$ and $M_- := Q_-^T (A \otimes I_4) Q_-$ satisfy the exact minimal polynomials
   $$M_+ (16 M_+^2 - 20 M_+ + 5 I) = 0, \qquad 16 M_-^2 - 12 M_- + I = 0,$$
   so $\lambda_{\max}(M_+) = \frac{5 + \sqrt{5}}{8}$ and $\lambda_{\max}(M_-) = \frac{3 + \sqrt{5}}{8}$. Consequently, the witness
   $$W_{\mathrm{opt}} := I_{16} - \left(2 - \frac{2}{\sqrt{5}}\right) P_{\mathrm{ext}} \qquad (-I_{16} \preceq W_{\mathrm{opt}} \preceq I_{16})$$
   satisfies $Q_\pm^T (A \otimes I_4) Q_\pm \succeq 0$ for all $A \in \{W_{\mathrm{opt}}, W_{\mathrm{opt}}^{T_A}, F W_{\mathrm{opt}} F, F W_{\mathrm{opt}}^{T_A} F\}$ while achieving
   $$\operatorname{Tr}(\rho_{\mathrm{ext}} W_{\mathrm{opt}}) = -\left(1 - \frac{2}{\sqrt{5}}\right) \approx -0.105572809 < 0.$$
   (In pure rational integers, $W_{\mathbb{Q}} = 10 I_{16} - 11 P_{\mathrm{ext}}$ yields $\operatorname{Tr}(\rho_{\mathrm{ext}} W_{\mathbb{Q}}) = -1 < 0$ with all eight blocks strictly positive definite.)
4. **Explicitly Entanglement-Breaking Square:** The composite Choi matrix $9 J(\mathcal{N}_{\mathrm{ext}}^2)$ equals the exact sum of $24$ rank-1 complex product states (four phase-cancelling product states on each of the six pairs $(i,j)$, $0 \le i < j \le 3$, with signs $s_{01}=s_{03}=s_{12}=s_{23}=+1$, $s_{02}=s_{13}=-1$) plus $\sum_{a \ne b} |ab\rangle\langle ab|$, proving $\mathcal{N}_{\mathrm{ext}}^2$ is entanglement-breaking.

*Proof.* Every matrix identity, all eight minimal polynomials, the realignment identity, and the 36-term separable sum are verified with zero floats in `verify_all.py` (`[T4a PASS]`). $\square$

### 4.2 Theorem 4b: OpenAI's Lifted Channel $\Phi_1^{\mathrm{oai}} : M_{10} \to M_6$ Strictly Violates Right-DSE

**Theorem 4.2 (Zero-Float Refutation of Right-DSE for OpenAI's $\Phi_1^{\mathrm{oai}}$).**
Let $J_1^{\mathrm{oai}}$ be the Choi matrix of OpenAI's lifted PPT map $\Phi_1^{\mathrm{oai}} : M_{10}(\mathbb{C}) \to M_6(\mathbb{C})$ constructed from equation (7.1) of the OpenAI preprint. Neither $\Phi_1^{\mathrm{oai}}$ nor its separately trace-preserving input-congruence normalization $\widehat{\Phi}_1^{\mathrm{oai}}(X) = \Phi_1^{\mathrm{oai}}(H_1^{-1/2} X H_1^{-1/2})$ is Right-DSE.

*Proof.* Right-DSE is invariant under any invertible real congruence $S \otimes I_6$ on the input space $\mathbb{C}^{10}$ (since $(S \otimes I_6) \operatorname{Tr}_{B_2}(P + Q^{T_A}) (S^T \otimes I_6) = \operatorname{Tr}_{B_2}(P' + (Q')^{T_A})$ with $P', Q' \ge 0$ symmetric on $B_1 B_2$). Passing to the unnormalized integer basis of $\mathrm{Sym}^2 \mathbb{C}^4$ gives an exact integer Choi matrix $J_1^{\mathrm{int}} \in \mathbb{Z}^{60 \times 60}$ locally congruent on $\mathbb{C}^{10}$ to $J_1^{\mathrm{oai}}$. For the explicit symmetric integer matrix $W_{\mathrm{int}} \in \mathbb{Z}^{60 \times 60}$ stored in `right_dse_witness_openai_phi1.json`:
1. Exact integer inner product: $\operatorname{Tr}(J_1^{\mathrm{int}} W_{\mathrm{int}}) = -1{,}114{,}495{,}822 < 0$.
2. Exact integer Cholesky + Gershgorin diagonal dominance (`verify_all.py` `[T4b PASS]`): using the exact $\{-1, 0, +1\}$ integer bases $Q_+ \in \mathbb{Z}^{360 \times 210}$ of $\mathbb{Z}^{10} \otimes \mathrm{Sym}^2 \mathbb{Z}^6$ and $Q_- \in \mathbb{Z}^{360 \times 150}$ of $\mathbb{Z}^{10} \otimes \Lambda^2 \mathbb{Z}^6$, all four integer blocks $M_1 = Q_+^T(W_{\mathrm{int}} \otimes I_6)Q_+$, $M_2 = Q_-^T(W_{\mathrm{int}} \otimes I_6)Q_-$, $M_3 = Q_+^T(W_{\mathrm{int}}^{T_0} \otimes I_6)Q_+$, $M_4 = Q_-^T(W_{\mathrm{int}}^{T_0} \otimes I_6)Q_-$ satisfy $2^{24} M_k - L_k L_k^T$ strictly diagonally dominant with minimum integer Gershgorin margin $2{,}475{,}078{,}309 > 0$.

Hence $M_1, M_2, M_3, M_4 \succ 0$, so $\operatorname{Tr}(J W_{\mathrm{int}}) \ge 0$ for every Right-DSE operator $J$, proving $J_1^{\mathrm{int}}$ (and hence $\Phi_1^{\mathrm{oai}}$ and $\widehat{\Phi}_1^{\mathrm{oai}}$) is not Right-DSE. $\square$

*(Remark: Numerically via SCS, our Hodge $(2+3=5)$ factor $\Psi_2 : M_{10} \to M_6$ also yields a strictly negative certified Right-DSE dual bound $-3.800 \times 10^{-6}$, while OpenAI's second factor $\Phi_2^{\mathrm{oai}} : M_6 \to M_{10}$ gives a non-negative dual bound $+3.59 \times 10^{-6}$ with primal Right-DSE residual $3.34 \times 10^{-5}$. Determining whether $\Phi_2^{\mathrm{oai}}$ itself is exactly Right-DSE remains an interesting open question.)*

### 4.3 Theorem 4c: Impossibility of Multi-Cut Bi-PPT Decomposability Certificates

**Theorem 4.3 (Obstruction to Multi-Cut Bi-PPT Link Certificates).**
Let $W_{AB}$ be any Hermitian witness on $\mathbb{C}^{d_A} \otimes \mathbb{C}^{d_B}$ for which there exists a PPT state $\rho_{AB}$ with $\operatorname{Tr}(W_{AB} \rho_{AB}) < 0$ (for example, $W_{\mathbb{Q}}$ and $\rho_{\mathrm{ext}}$ of Theorem 4.1). Then for every intermediate dimension $d_M \ge 1$, the lifted witness $\widetilde{W} := W_{AB} \otimes |\Omega_{d_M}\rangle\langle\Omega_{d_M}|_{M_1 M_2}$ cannot be written as a sum $\sum_{S \subseteq \{A, M_1, M_2, B\}} P_S^{T_S}$ with $P_S \ge 0$ (even summing over all $16$ subsets $S$, equivalently all $8$ nontrivial bipartition cuts of $A M_1 M_2 B$).

*Proof.* Define the four-party state $X := \rho_{AB} \otimes \tau_{M_1 M_2}$ where $\tau_{M_1 M_2} := \frac{1}{d_M}\sum_{m=0}^{d_M-1} |mm\rangle\langle mm|$. Because $\tau_{M_1 M_2}$ is diagonal in the computational basis, $\tau^{T_{M_1}} = \tau^{T_{M_2}} = \tau \ge 0$. Because $\rho_{AB}$ is PPT, $\rho_{AB}^{T_A} \ge 0$ and $\rho_{AB}^{T_B} = (\rho_{AB}^{T_A})^T \ge 0$. Hence for every subset $S \subseteq \{A, M_1, M_2, B\}$, $X^{T_S} = \rho_{AB}^{T_{S \cap \{A, B\}}} \otimes \tau_{M_1 M_2} \ge 0$, so $\operatorname{Tr}(P_S^{T_S} X) = \operatorname{Tr}(P_S X^{T_S}) \ge 0$ for every $P_S \ge 0$. Yet $\operatorname{Tr}(\tau_{M_1 M_2} |\Omega_{d_M}\rangle\langle\Omega_{d_M}|) = 1/d_M > 0$, so
$$\operatorname{Tr}(\widetilde{W} X) = \frac{1}{d_M} \operatorname{Tr}(W_{AB} \rho_{AB}) < 0.$$
Thus no multi-cut Bi-PPT decomposability certificate on $A M_1 M_2 B$ can ever witness $\operatorname{Tr}(W_{AB} J(\Phi_2 \circ \Phi_1)) \ge 0$ against an indecomposable 2-extendibility witness $W_{AB}$. $\square$

---

## 5. Summary of Negative Counterexample Search Across 17+ Families ($d \le 12$)

To contextualize Theorems 1–4, we also conducted extensive numerical searches (reported strictly as non-certified exploration, separate from the zero-float proofs above) across 17+ structured and unstructured PPT composition families in $d = 4, \dots, 12$:
- OpenAI Prop 6.1 ($10\to 6\to 10$) and reverse ($6\to 10\to 6$), plus random middle filters;
- Real/complex, symmetric/asymmetric Prop 6.1 lifts of $\rho_{\mathrm{ext}}$;
- 15+ rank-5 $4\times 4$ symmetric PPT pencils ($\operatorname{rank} Z = 24\text{--}30$, audited with full-space SCS);
- 18+ Hodge $(1+3=4)$ ($3\to 4\to 10$, $10\to 4\to 3$) and Hodge $(2+2=4)$ ($6\to 6\to 6$) lifts;
- Non-symmetric full-tensor exterior lifts ($9\to 6\to 9$, $12\to 6\to 12$);
- Hodge $(2+3=5)$ ($6\to 10\to 10$, $10\to 10\to 6$, both closed-form pencils and full-rank non-2-ext $3\times 5$ symmetric PPT states);
- Generalized Prop 9.1 commuting-Hermitian gadgets (Peres–Mermin 9 Paulis/rank-2 projections, Mermin 3-qubit star, 12 two-qubit Paulis);
- Analytic Horodecki PPT private bits ($d = 4, 6, 8$);
- Weyl-covariant PPT channels ($d = 4, 5, 6$), including extremal $d = 5$ single factors with complete support collapse ($\mathcal{H}_+ = \mathcal{H}_- = \{0\}$) composed directly and sandwiched by 22 non-Weyl unitaries (DFT and 20 Haar $U \in U(5)$);
- 30 random $GL_4(\mathbb{C})/U(4)$ sandwiches of $\rho_{\mathrm{ext}}$;
- Two-copy entangling-unitary compositions ($9\times 9$ `UPB3 x UPB3`, $12\times 12$ `UPB3 x rho_ext4`);
- Locked-trace CPTP+PPT alternating SDP seesaw in real $(4,4,4)$ through $(6,4,3), (5,5,4)$ and complex $(5,5,5)$.

Every valid composition tested admitted a symmetric 2-extension within solver tolerance.

---

## 6. Sources and Prior Art

**Pre-freeze foundations (prior to 2026-11-27):**
- M. Christandl, *PPT square conjecture*, BIRS Workshop 12w5084 (2012), Problem G.
- B. M. Terhal, A. C. Doherty, and D. Schwab, *Local Hidden Variable Theories for Quantum States*, Phys. Rev. Lett. 90, 157903 (2003), [arXiv:quant-ph/0210053](https://arxiv.org/abs/quant-ph/0210053).
- A. C. Doherty, P. A. Parrilo, and F. M. Spedalieri, *A complete family of separability criteria*, Phys. Rev. A 69, 022308 (2004), [arXiv:quant-ph/0308032](https://arxiv.org/abs/quant-ph/0308032).
- G. O. Myhr and N. Lütkenhaus, *Spectrum conditions for symmetric extendible states*, Phys. Rev. A 79, 062307 (2009), [arXiv:0812.3667](https://arxiv.org/abs/0812.3667).
- [MathOverflow Question #512916](https://mathoverflow.net/questions/512916/is-it-known-whether-the-composition-of-two-ppt-channels-is-always-antidegradable) (*Is it known whether the composition of two PPT channels is always antidegradable?*, 2026-07-05) and Sinapsi PPT² notes (`https://sinapsi.wiki/w/ppt2/`).
- OpenAI preprint (2026-09-27), [*Entanglement with zero distillable secret key in local dimension ten*](https://github.com/openai/math/tree/main/preprints/Entanglement-with-zero-distillable-secret-key-in-local-dimension-ten-September-27-2026), Sections 6–8 and eq. (7.1).

**Post-freeze Physics Commons context (cited strictly for comparison, with no historical benchmark credit claimed):**
- Y. Soga, [Physics Commons Issue #462](https://github.com/OpenRSI-Foundation/physics-commons/issues/462) (product-kernel finite sharing bound and zero-leakage congruence normalization) and [#1046](https://github.com/OpenRSI-Foundation/physics-commons/issues/1046).
- D. Titov, [Physics Commons Issue #508](https://github.com/OpenRSI-Foundation/physics-commons/issues/508) (`certificate.json` format and flagged receiver bounds) and [#509](https://github.com/OpenRSI-Foundation/physics-commons/issues/509) (certified 2-extension for the exact OpenAI $d=10$ composition).
- B. Chen, [Physics Commons Issue #852](https://github.com/OpenRSI-Foundation/physics-commons/issues/852) and [#1017](https://github.com/OpenRSI-Foundation/physics-commons/issues/1017) (weighted-flip PPT compositions).
- P. Jiang, [Physics Commons Issue #1028](https://github.com/OpenRSI-Foundation/physics-commons/issues/1028).
- S. Das, S. Bäuml, and K. Horodecki, *The composition of any two PPT channels is key breaking*, [arXiv:2612.02372](https://arxiv.org/html/2612.02372v1) (Dec 2, 2026, cited for context only).
