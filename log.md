# Work Log — OpenRSI Physics Commons Problem 99 (`frontier-ppt2-antidegradable`)

**Goal:** Decide/resolve Problem 99: find two trace-preserving PPT quantum channels $\Phi_1, \Phi_2 : M_d(\mathbb{C}) \to M_d(\mathbb{C})$ with $d \le 12$ whose composition $\Phi_2 \circ \Phi_1$ is **not antidegradable** (i.e., its Choi state has no symmetric 2-extension), certified by exact Choi matrices and an exact dual witness against a symmetric extension (or uncover a decisive universal structural obstruction).

## 2026-12-21 — Phase 1: Literature Review & Prior Submissions Survey

### Prior Problem 99 submissions reviewed (GitHub `OpenRSI-Foundation/physics-commons`)
- **#462 (Soga, 2026-12-10, Grade B):** Proved that if a state's kernel contains an unextendible family of product vectors, it admits no $r$-receiver extension ($r =$ input dimension); showed two-qutrit UPB complements have sharing limit 2 and rank-4 two-qutrit PPT states fail 3-extendibility. Applied to the OpenAI $d=10$ pair (rules out 10 receivers).
- **#508 (Titov, 2026-12-11, Grade B):** Constructed a 3-receiver extension for the OpenAI $d=21$ PPT square and $[38, 349]$ sharing bounds for a flagged $d=11$ composition. Also gives an explicit `certificate.json` format accepted by the official checker (L0).
- **#509 (Titov, 2026-12-11, Grade B):** Proved the exact OpenAI $d=10$ Choi state $Z$ (rank 80 in $\mathbb{C}^{10} \otimes \mathbb{C}^{10}$) **admits a symmetric 2-extension**, so that particular composition is antidegradable (sharing limit $\in [2, 9]$).
- **#852 (Chen, 2026-12-13, Grade B) & #1017 (Chen, 2026-12-15, Grade C, Lean 4):** Proved weighted-flip PPT compositions (with arbitrary within-part unitary mixing) are always EB/antidegradable; characterized exact $k$-shareability on triangle-free weighted-flip supports.
- **#1028 (Jiang, 2026-12-15, Challenge upheld):** Clarified wording in Problem 99 description (PPT channels cannot transmit *distillable* entanglement, though bound entanglement can remain).
- **#1046 (Soga, 2026-12-15, Grade B):** Exact $m$-receiver shareability thresholds for the two-qutrit Horodecki $J_\alpha$ family.

### Key pre-freeze sources reviewed
- MathOverflow #512916 (2026-07-05): Poses whether the composition of two PPT channels is always antidegradable; links to `sinapsi.wiki/w/ppt2/`.
- OpenAI preprint (2026-09-27, released 2026-10-06), *"Entanglement with zero distillable secret key in local dimension ten"*: Refuted PPT² in $d=10$ via $\Phi_1: M_{10} \to M_6$ ($\mathrm{Sym}^2 \mathbb{C}^4 \to \Lambda^2 \mathbb{C}^4$ via tensor square of a $6 \times 4$ matrix pencil $L$) and $\Phi_2 = R^\dagger: M_6 \to M_{10}$, giving rank-80 Choi state $Z$ with no product vector in its range.

### Key Initial Insight (Dimension / Codimension Geometry)
- In `#509`, the OpenAI $d=10$ Choi state $Z$ has rank 80 (kernel dim 20). The symmetric-extension support subspace $\mathcal{H}_+ \oplus \mathcal{H}_-$ inside $\mathbb{C}^{10} \otimes \mathbb{C}^{10} \otimes \mathbb{C}^{10}$ still has dimension $350 + 270 = 620$, giving a huge interior of valid 2-extensions for an 80-rank marginal.
- **Crucial hypothesis to test:** Can we construct or optimize a pair of PPT channels $(\Phi_1, \Phi_2)$ in $d \le 12$ whose composition $\Phi_2 \circ \Phi_1$ has EITHER:
  1. **Much lower Choi rank / larger kernel** (e.g., via a sharper pencil/algebraic construction or rank-constrained optimization), shrinking $\mathcal{H}_\pm = \mathrm{ran}(E_\pm) \cap \ker(P_0 \otimes I)$ to collapse 2-extendibility; OR
  2. **Stronger non-extendibility** found by direct alternating SDP / seesaw optimization maximizing the violation of a 2-extendibility dual witness $W$ (without requiring $\ker$ collapse)!
- **Also check:** Whether an algebraic obstruction actually makes *every* PPT composition antidegradable (if our intensive searches hit a hard wall, we must diagnose WHY!).

## 2026-12-21 — Phase 2: Algebraic Diagnostics, DSE Necessary Conditions & Rank-5 Pencils

1. **Exact OpenAI $d=10$ reproduction & reverse composition (`test_dse_and_openai.py`):**
   - Reconstructed $\Phi_1: M_{10}\to M_6$ and $\Phi_2: M_6\to M_{10}$ verbatim (`Z[0,0]=10077696`, `rank=80`, `ker=20`, `H+=350`, `H-=270`, matching `#509`).
   - Tested reverse composition $Z_{\text{rev}} = J(\Phi_1 \circ \Phi_2)$ on $M_6$: full rank 36, CCNR `0.5974`, 2-extendible (`dual = 1.57e-10`).
   - Tested random middle filters $Q_{\text{mid}} \in M_6(\mathbb{C})$ (ranks 2–6): broke Hodge orthogonality, raised `rank(Z)` to 99–100.

2. **Two single-factor DSE necessary conditions — BOTH strictly violated by $4\times 4$ PPT maps (`test_dse_and_openai.py`):**
   - Verified OpenAI's underlying $4\times 4$ rank-6 PPT map $L$ is strictly non-2-extendible (`-0.000371`), violates Right-DSE (`-0.000177`), AND violates Left-4-DSE (`-0.000171`).
   - Polished $L$ in the $4\times 4$ real PPT cone: obtained a rank-6 $4\times 4$ PPT state with `2ext = -0.004503`, Right-DSE `-0.002538`, Left-4-DSE `-0.002538`. Its single-step $4\times 4$ compositions all had rank 16 and 2-ext dual `0`.
   - Tested whether $|\Omega_d\rangle\langle\Omega_d|/d$ admits an 8-way decomposable symmetric extension (which would immediately prove universal PPT∘PPT antidegradability): **FALSE** for $d=2$ (`-1/3`), $d=3$ (`-1/2`), $d=4$ (`-3/5`).

3. **Rank-5 $4\times 4$ symmetric PPT pencils (`test_rank5_pencil.py`):**
   - Derived algebraic commutation equations $[A_i, A_j] = v_j v_i^T - v_i v_j^T$ for $5\times 4$ PPT pencils.
   - Found genuinely entangled non-2-extendible rank-5 $4\times 4$ PPT maps (`seed=0`: `2ext=-0.000441`; `seed=6`: `2ext=-0.001012`). Their Prop 6.1 lifts had dramatically reduced rank and support (`rank(Z)=24..30`, `H+=36..66`, `H-=9..40`), yet all 4 tested (`seeds 0,1,6,13`) still admitted symmetric 2-extensions (`2ext_res <= 5.66e-6`).
   - Identified the algebraic barrier for symmetric Prop 6.1 diagonal kernels: every $\hat{x}\otimes\hat{x}$ lies in $\mathrm{Sym}^4(\mathbb{C}^4)$ (dim 35), imposing at most $35\times 10 = 350$ constraints on $\mathcal{H}_+$ (550) and $\mathcal{H}_-$ (450).

## 2026-12-21 — Phase 3: High-Speed Engine (`fast_core.py`) & Systematic Multi-Front Sweeps

1. **Commuting-Hermitian generalized Prop 9.1 gadgets (`exp_commuting_and_pm.py`):**
   - Proved that for any Hermitian $P_1, \dots, P_n \in M_D(\mathbb{C})$ and real symmetric $G = [g_{ij}] \succeq 0$ supported on the commutation graph of $\{P_i\}$, $H_{ij} = g_{ij} P_i P_j$ defines a PPT map $\Psi: M_n \to M_D$.
   - Tested Peres–Mermin 9 Paulis & rank-2 projections ($n=9, D=4$), Mermin 3-qubit star ($n=10, D=8$), and 12 two-qubit Paulis ($n=12, D=4$): all had full or near-full rank (`80..144`) and were 2-extendible (`|dual| <= 1.4e-9`).

2. **Pure-NumPy FISTA 2-ext solver + CCNR PPT harvester (`fast_core.py`):**
   - Implemented adaptive-restart FISTA on reduced support $\mathcal{H}_+ \oplus \mathcal{H}_-$ with exact dual certificate extraction (`dual_cert = Tr(R T) - min(0, min_ev(M^dag R))`).
   - Benchmarked on OpenAI $d=10$ (`H+=350, H-=270`): converged to `res=9.98e-6` in 211 iters (52.8s). Benchmarked on OpenAI $4\times 4$ $L$: certified non-2-ext `dual_cert=-1.335e-3`, `min_ev=-4.5e-17` in 0.18s.
   - CCNR-maximization harvester reliably harvests strong non-2-ext PPT states in milliseconds, discovering an extremal rank-6 $4\times 4$ PPT state with `val_2ext = -0.10557` ($\approx -(1 - 2/\sqrt{5})$, 280× stronger than OpenAI's $L$).

3. **Exhaustive Multi-Front Counterexample Sweeps (17+ Families in $d = 4..12$) — ALL 2-Extendible:**
   - **Prop 6.1 & symmetric/asymmetric $4\times 4$ lifts (`exp_master_lifts.py`):** Extremal rank-6 $4\times 4$ PPT projector (real & complex, symmetric $L \times L$, asymmetric $S_1 \ne S_2$, $L_1 \times L_2$) — all 2-extendible (`rank=80/100`, `res=6.6e-6`).
   - **Rank-5 $4\times 4$ symmetric pencils (`exp_r5_compress.py`):** 15+ real pencils (`rank=24..30`, `H+=36..66`, `H-=9..40`) — all 2-extendible (audited Seeds 1 & 12 via full-space SCS with zero tolerance truncation: `val=1.6e-8, 9.5e-9`; caught & fixed false-positive FISTA truncation bug at `tol=1e-7`).
   - **Hodge $(1+3=4)$ & $(2+2=4)$ from $3\times 4$ pencils (`exp_lifts_BCDE.py`, `exp_rank5_and_hodge6.py`):** 18+ real & complex rank-5/6 $3\times 4$ PPT maps (`3->4->10`, `10->4->3`, `6->6->6`) — all 2-extendible (`res <= 9.4e-6`).
   - **Non-symmetric full-tensor exterior lifts (`exp_lifts_BCDE.py`):** `9->6->9` and `12->6->12` — all 2-extendible (`res <= 5.9e-6`).
   - **Analytic Horodecki PPT private bits (`exp_pbit_and_16way.py`):** $d=4,6,8$ with structured & random middle unitaries — all 2-extendible.
   - **Weyl-covariant (Bell-diagonal) PPT channels (`exp_weyl_and_d10.py`, `exp_final_sweep_weyl_and_complex.py`):** $d=4,5,6$; single extremal Weyl $d=5$ achieved complete support collapse (`H+=0, H-=0`) and strong non-2-ext (`rank=11/25, dual=-0.034`), yet all direct convolutions AND 22 non-Weyl unitary sandwiches (`Identity`, `DFT_5`, 20 Haar $U \in U(5)$) jumped to full rank `25/25` and were 2-extendible (`res <= 3.8e-6`).
   - **$GL_4(\mathbb{C})$-sandwiched extremal PPT pairs (`exp_cptp_and_gl.py`):** 30 random $A \in GL_4(\mathbb{C})/U(4)$ on $\rho_{\text{ext}}$ — all 2-extendible (`max res = 9.4e-6`).
   - **Two-copy entangling-unitary compositions (`exp_cptp_and_gl.py`):** $9\times 9$ (`UPB3 x UPB3`, 4 random unitaries, `res <= 8.9e-6`) and $12\times 12$ (`UPB3 x rho_ext4`, `PPT_min=-2.85e-12`, `res=4.35e-5`; caught & fixed earlier `tensor_choi` einsum ordering bug).
   - **Locked-trace CPTP+PPT alternating seesaw (`exp_cptp_and_gl.py`, `exp_final_sweep_weyl_and_complex.py`):** Real `(4,4,4)`, `(4,5,4)`, `(4,6,4)`, `(5,4,4)`, `(6,4,3)`, `(5,5,4)` and complex `(5,5,5)` warm-started from `Weyl d=5` — all pinned $\ge 0$ (`cert >= -7.6e-7`; caught & fixed earlier unnormalized trace-collapse artifacts in `exp_dinkelbach_seesaw.py`).

## 2026-12-22 — Phase 4: Discovery of Four Original Structural & Constructive Theorems

1. **Theorem 1 — New Closed-Form Hodge $(2+3=5)$ Non-EB PPT∘PPT Family ($60\times 60$, rank 45) & Smaller PPT Channel Square ($d=16$ real / $d=17$ exact rational):**
   - Constructed a one-line exact integer $6 \times 5$ symmetric PPT pencil $M_0, M_1, M_2 \in \mathbb{Z}^{6 \times 5}$ (`max|entry| = 24`, exact $M_i^T M_j = M_j^T M_i$) lifting via Hodge $(2+3=5)$ on $\mathbb{C}^5$ ($\Lambda^2 \mathbb{C}^5 \cong \Lambda^3 \mathbb{C}^5 \cong \mathbb{C}^{10}$) to $\Phi_1: M_6 \to M_{10}$, $\Phi_2: M_{10} \to M_{10}$ (and transposed $10\to 10\to 6$).
   - **Zero-float pure-stdlib proof (`test_zero_float_hodge23.py`, 0.95s):**
     - $\det(C_5) = -20474916615172622389282435584 \ne 0 \implies$ zero rank-loss points at infinity ($x_0 = 0$).
     - Exact commuting $15\times 15$ rational multiplication matrices $T_{x_1} T_{x_2} = T_{x_2} T_{x_1}$ with all 6 quintic minors vanishing $\implies \mathbb{Q}[x_1, x_2]/I \cong \mathbb{Q}^{15}$ with basis all 15 monomials of degree $\le 4$.
     - Exact degree-15 characteristic polynomial $F(t) \in \mathbb{Q}[t]$ with $\gcd(F, F') = 1$ (radical, $|X| = 15$ distinct points in $\mathbb{A}^2(\mathbb{C})$).
     - Exact Dedekind–Frobenius factorization at three verified good primes ($p=103: [15]$; $p=53: [1,14]$; $p=73: [1,2,5,7]$) certifies $\operatorname{Gal}(F/\mathbb{Q}) = S_{15}$ by Jordan's theorem $\implies$ no conic vanishes on $\ge 6$ points, no cubic vanishes on $\ge 10$ points; since $5 + 9 = 14 < 15$, **zero product vectors lie in $\operatorname{ran}(Z_{6\times 10})$ and $\operatorname{ran}(Z_{10\times 6})$** $\implies$ strictly non-EB (and zero distillable secret key).
     - Exact integer Choi matrices $J_1$ ($60\times 60$, rank 15), $J_2$ ($100\times 100$), $Z_{6\times 10}$ ($60\times 60$, rank 45, ker 15) certified PSD and $T$-invariant via exact rational $LDL^T$; $H_1, H_2, G=\Phi_1^*(H_2)$ certified strictly positive definite.
   - **Smaller Single-Channel PPT Square:** 2-block shift $\Theta(X_6 \oplus Y_{10}) = 0_6 \oplus (\widetilde{\Phi}_1(X_6) + \widetilde{\Phi}_2(Y_{10}))$ gives a zero-leakage CPTP PPT channel on **$M_{16}(\mathbb{C})$** whose square $\Theta^2$ is non-EB and admits **no 6-receiver extension** (plus exact rational flagged square `certificate_d17_square.json` on **$M_{17}(\mathbb{C})$** and $d=11$ exact rational pair `certificate_d11.json`), strictly improving OpenAI Theorem 1.3's $d = 21$. (Note: 2-block shift $\mathbb{C}^{10}\oplus\mathbb{C}^6$ also lowers OpenAI's $10\leftrightarrow 6$ pair to $d=16/17$, though with only a 10-receiver obstruction rather than our 6-receiver obstruction.)

2. **Theorem 2 — Tightest Known Unflagged Finite-Receiver Sharing Bound for Non-EB PPT∘PPT (`NO 6-Extension`):**
   - Self-contained 10-line induction proof on $\dim V_A = d_A = 6$: any state on $\mathbb{C}^{d_A} \otimes \mathbb{C}^{d_B}$ with an unextendible product kernel admits no (even non-symmetric) $d_A$-receiver extension.
   - Applied to $Z_{6\times 10}$ (and the embedded $M_{10}$ pair and $M_{16}$ PPT square $\Theta^2$): **strictly rules out 6 receivers**, tightening the unflagged non-EB PPT∘PPT upper bound from 9 (OpenAI $d=10$, `#462`+`#509`) down to **5**!
   - Also verified numerically via BLAS $S_3$-decomposed FISTA (`exp_fast_3ext_and_checks.py`) that `Clean_Int_Hodge23_10to6` (`H_Sym^3=245, H_Alt^3=52, H_Hook=250`) reaches `res=9.997e-6` and `Clean_Int_Hodge23_6to10` (`H_Sym^3=495, H_Alt^3=182, H_Hook=630`) reaches `res=1.019e-4` at iter 600.

3. **Theorem 3 — Complete Classification of $d \le 12$ Hodge Exterior-Power Lifts & Universal Support-Collapse No-Go Theorem:**
   - Proved that among all exterior-power Hodge lifts $(a, b, k_1, k_2)$ with $k_1+k_2=b$ and $\max(d_A, d_M, d_B) \le 12$, ONLY $(4,4,2,2)$ (OpenAI) and $(3,5,2,3)$ (ours) beat the product-vector threshold $(d_A-1)+(d_B-1) < N$.
   - Proved combinatorially for ALL $a \ge 3$ and ALL $k_1, k_2 \ge 1$ with $k_1 + k_2 = b \ge 3$ that $\binom{a+b-1}{b} < \frac{1}{2}\binom{a+k_1-1}{k_1}\bigl(\binom{a+k_2-1}{k_2}+1\bigr)$ (equality ONLY at $k_1=k_2=1$), with explicit gap $\dim H_+ \ge d_B \cdot \frac{a(a-1)(a-2)}{12} > 0$, ruling out support-collapse counterexamples across the entire infinite Hodge lift hierarchy.

4. **Theorem 4 — Exact Obstructions to Universal Antidegradability Proofs (Zero-Float Certified):**
   - **4a (6-Term Bell-Pair Unital Rank-6 PPT Projector $\mathcal{N}_{\text{ext}}: M_4 \to M_4$):** Discovered exact closed-form projector $P_{\text{ext}} = \sum_{k=1}^6 |\psi_k\rangle\langle\psi_k|$ ($2 P_{\text{ext}} \in \{-1,0,+1\}^{16\times 16}$, both $P_{\text{ext}}$ and $P_{\text{ext}}^{T_A}$ are rank-6 Bell-pair projectors, $\operatorname{Tr}_A = \operatorname{Tr}_B = \frac{3}{2}I_4$, exact $\|R(\rho_{\text{ext}})\|_1 = \frac{3}{2}$ via $R(P)^T R(P) = \frac{1}{4}I_{16} + 2|\Omega_4\rangle\langle\Omega_4|$). Proved via exact integer matrix minimal polynomials $M_+(16M_+^2 - 20M_+ + 5I) = 0$ and $16M_-^2 - 12M_- + I = 0$ on all 8 Left/Right $\times$ $P/P^{T_A}$ $\times$ $\mathrm{Sym}^2/\Lambda^2$ blocks that $W_{\text{opt}} = I_{16} - (2 - 2/\sqrt{5}) P_{\text{ext}}$ (and integer $10 I_{16} - 11 P_{\text{ext}}$) certifies violation $-(1 - 2/\sqrt{5}) \approx -0.1055728$ of 2-extendibility, Right-$k$-DSE, and Left-$k$-DSE ($\forall k \ge 2$) — 600× stronger than OpenAI's $4\times 4$ $L$ — while $\mathcal{N}_{\text{ext}}^2$ has an explicit 36-term separable decomposition!
   - **4b (OpenAI's Lifted Factor $\Phi_1^{\text{oai}}: M_{10}\to M_6$ Strictly Violates Right-DSE):** Extracted and certified a 100% zero-float pure-integer $60\times 60$ dual witness (`right_dse_witness_openai_phi1.json`) with exact integer inner product $\operatorname{Tr}(J_1^{\text{int}} W_{\text{int}}) = -1{,}114{,}495{,}822 < 0$ and all four exact integer symmetry/PT blocks strictly PSD via exact integer Cholesky + Gershgorin diagonal dominance (`min_margin > 2.47e9 > 0`), refuting any single-factor Right-DSE explanation of `#509`.
   - **4c (No Multi-Cut Bi-PPT Decomposability Certificate):** Proved in 3 lines that $X = \rho_{AB} \otimes \tau_{M_1 M_2}$ ($\tau = \frac{1}{d_M}\sum |mm\rangle\langle mm|$) is PSD and PPT across all 8 nontrivial bipartitions of $A M_1 M_2 B$ while achieving $\operatorname{Tr}(W_{AB}\rho_{AB}) < 0$ for any indecomposable 2-ext witness $W_{AB}$.

## 2026-12-22 — Phase 5: Exact Zero-Float Certification & Submission Packaging
- Generated and verified exact integer JSON certificates `certificate_d11.json` (51 KB) and `certificate_d17_square.json` (216 KB) in official OpenPhysics-Bench schema (`build_certificates_json.py`).
- Generated and verified zero-float pure-integer Right-DSE refutation certificate `right_dse_witness_openai_phi1.json` (508 KB, `rationalize_right_dse_openai.py`), with `Tr(J1_int W_int) = -1,114,495,822 < 0` and minimum integer Gershgorin margin `2,475,078,309 > 0` across all 4 blocks.
- Audited Right-DSE on `OpenAI_Phi2_6to10` (dual bound `+3.59e-6`, primal rel err `3.34e-5`) and `Hodge23_Phi2_10to6` (certified negative dual bound `-3.800e-6`, `check_openai_phi2_dse.py`).
- Built and zero-float verified the exact preconditioned symmetric 2-extension certificate `hodge23_6x10_2ext_cert.npz` (`verify_2ext.py`): exact QQ support `H+=180/330, H-=135/270`, exact `rank(V^T Z) = 45`, exact integer PSD floor `delta = 215494 / 2^36`, exact residual enclosure `R_ub <= 2.346e-10`, exact $\sqrt{2}$-free $1035\times 1035$ Gram Gershgorin margin `30,122,951,703,627,401 > 0` ($\lambda_{\min}(G_V) \ge 1/16$), exact Banach lifting safety factor `>= 3,342x`.
- Packaged clean submission directory `/home/antigravity/openrsi/p99/submission_pkg/` and verified both `verify_all.py` (pure Python stdlib, ~6.6s) and `verify_2ext.py` (exact rational/integer, ~40s) under `-B`, `-BO`, and `-BOO` flags; saved verbatim output and SHA-256 checksums to `check_output.txt`.


