# Problem 99: A Smaller Non-Entanglement-Breaking PPT Composition via Hodge (2+3=5), 6-Receiver Obstruction, a Dimension-16/17 PPT Square, and Exact Proof-Method Obstructions

Submission package for [OpenPhysics-Bench Frontier Problem 99 (`frontier-ppt2-antidegradable`)](https://openrsi.foundation/openrsi-physics/#task-frontier-ppt2-antidegradable): *"Can two trace-preserving PPT quantum channels compose to a non-antidegradable channel?"*

**Claim:** Partial mathematical result (the unrestricted existence or non-existence of a non-antidegradable PPT composition in dimension $d \le 12$ remains open).

## Main Results (All Certified with Zero Floating-Point Operations)

1. **Theorem 1 — New Smaller Non-EB $\mathrm{PPT}\circ\mathrm{PPT}$ Family via Hodge $(2+3=5)$ & Dimension-16/17 PPT Channel Square:**
   - Explicit $6 \times 5$ integer symmetric PPT pencil $M_0, M_1, M_2 \in \mathbb{Z}^{6 \times 5}$ ($\max|M_{i,r,c}| = 24$) lifting via $\Lambda^2 \mathbb{C}^5 \cong \Lambda^3 \mathbb{C}^5 \cong \mathbb{C}^{10}$ to a **$60 \times 60$, rank-$45$, kernel-$15$** composite Choi matrix $Z_{6 \times 10}$ (vs. OpenAI's $100 \times 100$, rank-$80$, kernel-$20$).
   - Zero-float proof of $\operatorname{Gal}(X/\mathbb{Q}) = S_{15}$ (via exact $15\times 15$ commuting multiplication matrices $T_{x_1} T_{x_2} = T_{x_2} T_{x_1}$ and verified good primes $p \in \{53, 73, 103\}$) and exact symbolic kernel identity $Z_{6 \times 10} V_{60 \times 15} = 0$, proving **zero product vectors** in $\operatorname{ran}(Z_{6 \times 10})$ and $\operatorname{ran}(Z_{10 \times 6})$ (strictly non-EB and zero distillable secret key).
   - Zero-leakage congruence normalization yields a CPTP PPT pair on $M_{10}(\mathbb{C})$ and a **single trace-preserving PPT channel $\Theta : M_{16}(\mathbb{C}) \to M_{16}(\mathbb{C})$** whose square $\Theta^2$ is non-EB and admits no 6-receiver extension (plus exact rational flagged JSON certificates on $M_{11}$ and $M_{17}$, improving OpenAI Theorem 1.3's $d = 21$).
2. **Theorem 2 — Tightest Unflagged Sharing Bound for Non-EB $\mathrm{PPT}\circ\mathrm{PPT}$ (Sharing Limit $\in [2, 5]$):**
   - Self-contained 10-line induction proof ruling out any (even non-symmetric) **6-receiver extension** of $Z_{6 \times 10}$, the $M_{10}$ embedding, and the $M_{16}$ PPT square $\Theta^2$, tightening the unflagged non-EB $\mathrm{PPT}\circ\mathrm{PPT}$ upper bound from $9$ down to **$5$**.
   - Zero-float preconditioned Banach/Moore–Penrose certificate (`verify_2ext.py`) proving $Z_{6 \times 10}$ admits an exact symmetric 2-extension, pinning the unflagged sharing limit to **$[2, 5]$**.
3. **Theorem 3 — Complete Classification of $d \le 12$ Hodge Lifts & Universal Support-Collapse Obstruction:**
   - Only $(4, 4, 2, 2)$ (OpenAI) and $(3, 5, 2, 3)$ (ours) beat the product-vector threshold in $d \le 12$.
   - Combinatorial proof that $\binom{a+b-1}{b} < \frac{1}{2} d_A (d_B + 1)$ for all $a \ge 3$ and $k_1 + k_2 = b \ge 3$ (equality only at $k_1 = k_2 = 1$), forcing $\dim \mathcal{H}_+ \ge d_B \cdot \frac{a(a-1)(a-2)}{12} > 0$ across all dimensions and orders.
4. **Theorem 4 — Exact Obstructions to Universal Antidegradability Proofs:**
   - **(4a)** Explicit 6-term Bell-pair unital rank-6 PPT channel $\mathcal{N}_{\mathrm{ext}} : M_4 \to M_4$ ($2 P_{\mathrm{ext}} \in \{-1, 0, +1\}^{16\times 16}$, $\|R(\rho_{\mathrm{ext}})\|_1 = \frac{3}{2}$) violating 2-extendibility, Right-$k$-DSE, and Left-$k$-DSE ($\forall k \ge 2$) by exact $-\bigl(1 - \frac{2}{\sqrt{5}}\bigr) \approx -0.1055728$ (proved via all 8 exact integer minimal polynomials), while $9 J(\mathcal{N}_{\mathrm{ext}}^2)$ has an explicit 36-term separable decomposition.
   - **(4b)** Pure-integer zero-float dual refutation (`right_dse_witness_openai_phi1.json`) proving OpenAI's lifted factor $\Phi_1^{\mathrm{oai}} : M_{10} \to M_6$ strictly violates Right-DSE ($\operatorname{Tr}(J_1^{\mathrm{int}} W_{\mathrm{int}}) = -1{,}114{,}495{,}822 < 0$, all four integer symmetry/PT blocks strictly diagonally dominant after Cholesky subtraction with minimum Gershgorin margin $2{,}475{,}078{,}309 > 0$).
   - **(4c)** 3-line proof that no multi-cut Bi-PPT decomposability certificate on $A M_1 M_2 B$ can rule out an indecomposable 2-extendibility witness $W_{AB}$.

## Reproduction Commands

1. **Pure Python standard-library zero-float verification** (Theorems 1, 3, 4a, 4b, 4c, and independent readback of `certificate_d11.json`, `certificate_d17_square.json`, and `right_dse_witness_openai_phi1.json`; requires **zero third-party packages**, ~7 seconds):
   ```sh
   python3 -B submission/verify_all.py
   python3 -BO submission/verify_all.py
   python3 -BOO submission/verify_all.py
   ```

2. **Zero-float exact rational/integer 2-extension verification** (Theorem 2 for $Z_{6 \times 10}$; requires `sympy` for exact `DomainMatrix(QQ)` nullspace and `numpy` strictly for exact integer/object arrays, zero floating-point operations in any check):
   ```sh
   python3 -B submission/verify_2ext.py
   python3 -BO submission/verify_2ext.py
   python3 -BOO submission/verify_2ext.py
   ```

Full verbatim outputs of both verifiers are recorded in [`check_output.txt`](check_output.txt).

## Package Manifest

- `README.md` — Overview, reproduction instructions, and file manifest.
- `submission/proof.md` — Complete self-contained mathematical paper (Theorems 1–4, proofs, and prior-art comparison).
- `submission/verify_all.py` — Pure Python standard-library zero-float verifier for Theorems 1, 3, 4a, 4b, 4c and JSON certificates.
- `submission/verify_2ext.py` — Zero-float exact rational/integer verifier for the symmetric 2-extension of $Z_{6 \times 10}$ (Theorem 2).
- `submission/certificate_d11.json` — Exact integer-scaled CPTP PPT pair on $M_{11}(\mathbb{C})$ in OpenPhysics-Bench JSON schema.
- `submission/certificate_d17_square.json` — Exact integer-scaled single-channel CPTP PPT square $\Theta$ on $M_{17}(\mathbb{C})$ in OpenPhysics-Bench JSON schema.
- `submission/right_dse_witness_openai_phi1.json` — Pure-integer zero-float Right-DSE refutation witness and Cholesky factors for OpenAI $\Phi_1^{\mathrm{oai}} : M_{10} \to M_6$.
- `submission/hodge23_6x10_2ext_cert.npz` — Exact integer dyadic frames, interior blocks, and Cholesky factors for $Z_{6 \times 10}$ 2-extension verification.
- `check_output.txt` — Verbatim stdout of running `verify_all.py` and `verify_2ext.py` plus SHA-256 checksums.
- `log.md` — Dated research work log.
