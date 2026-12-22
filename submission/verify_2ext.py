#!/usr/bin/env python3
"""
100% ZERO-FLOAT EXACT RATIONAL / INTEGER VERIFIER for Theorem 2 (Symmetric 2-Extension of Z_{6x10})!

Dependencies: Python 3 stdlib + SymPy DomainMatrix (exact QQ arithmetic) + NumPy (ONLY exact integer
arrays / object arrays — ZERO floating-point operations in any check!).
All checks use explicit RuntimeError guards so verification behaves identically under -B / -BO / -BOO.

Mathematical Proof Certified:
  1. Reconstructs exact integer Z_{6x10} (60x60, rank 45, ker 15) from the clean integer pencil M_0, M_1, M_2.
  2. Computes exact rational kernel K_0 (15x60) and exact rational kernel-annihilated parity subspaces
     H_+(Z) subset Q^6 x Sym^2(Q^10) (dim 180) and H_-(Z) subset Q^6 x Alt^2(Q^10) (dim 135) via DomainMatrix(QQ).
  3. Forms exact rational preconditioned frames B_+ = B_+^{orig} U_+, B_- = B_-^{orig} U_- (lying IDENTICALLY
     in H_+(Z) and H_-(Z) with ZERO kernel error and ZERO parity error!).
  4. Verifies exact rational injectivity rank(V^T Z) == 45 over Q, so for any symmetric S with S K_0 = 0,
     V^T S V = 0 <=> S = 0.
  5. Computes exact rational Kraus operators W_s[b] = V^T B_s[:, b, :] over Q, rounds each rational entry to
     exact dyadic integer grid 2^{-30} using pure integer arithmetic, and computes exact rational upper bounds
     eps_p, eps_m on ||W_s - W_s_hat||_F (every entry error <= 2^{-31}).
  6. Verifies exact integer PSD floors X_p^{(0)} >= delta*I_180 and X_m^{(0)} >= delta*I_135 (delta = 215494/2^36)
     via exact arbitrary-precision integer Cholesky + Gershgorin diagonal dominance.
  7. Computes exact integer marginal residual ||V^T(Z/S_T)V - M_hat(X^{(0)})||_F plus exact rational
     perturbation enclosure for ||M_V(X^{(0)}) - M_hat(X^{(0)})||_F, yielding exact rational upper bound
     R_ub >= ||Delta_V||_F.
  8. Computes exact integer Gram matrix G_hat = M_hat M_hat^* (1035x1035) using overflow-checked exact
     int64 / Python int arithmetic, verifies G_hat - (1/16) I - L_G L_G^T is strictly diagonally dominant
     with margin gm_G > exact rational operator-norm perturbation bound E_G_ub on ||G_V - G_hat||_op,
     proving lambda_min(G_V) >= mu_cert = 1/16 EXACTLY!
  9. Checks the single exact rational Banach/Moore-Penrose lifting inequality:
       R_ub^2 < (1/16) * delta^2
     proving that X^{exact} = X^{(0)} + M_V^* G_V^{-1} Delta_V is STRICTLY POSITIVE DEFINITE and yields
     an EXACT symmetric 2-extension sigma = B_+ X_+^{exact} B_+^T + B_- X_-^{exact} B_-^T of Z_{6x10}!
"""
from fractions import Fraction
import itertools, math, os, sys, time
import numpy as np
from sympy.polys.matrices import DomainMatrix
from sympy import QQ

def check(cond, msg):
    if not cond:
        raise RuntimeError(f"2-EXT VERIFICATION FAILED: {msg}")

def exact_round_qq_to_dyadic(q, bits):
    """Exact integer rounding of SymPy QQ rational q to nearest integer multiple of 2^{-bits}, ZERO floats!"""
    num = int(q.numerator) << bits
    den = int(q.denominator)
    # Nearest integer: floor((2*num + den) / (2*den))
    rounded = (2 * num + den) // (2 * den)
    # Exact error = |q - rounded / 2^bits| = |num - rounded*den| / (den * 2^bits) <= 1 / 2^{bits+1}
    err_num = abs(num - rounded * den)
    check(2 * err_num <= den, "dyadic rounding error bound violated")
    return rounded

def build_exact_Z60_from_pencil():
    d = [-2, -1, 0, 1, 2]; v1 = [3, 1, 2, 3, 1]; v2 = [2, 3, -2, -3, -2]; a2d = [-1, 2, 2, -2, 0]
    M0 = [[3 if (r == c and r < 5) else 0 for c in range(5)] for r in range(6)]
    M1 = [[3*d[r] if (r == c and r < 5) else (3*v1[c] if r == 5 else 0) for c in range(5)] for r in range(6)]
    M2 = [[0]*5 for _ in range(6)]
    for a in range(5):
        M2[a][a] = 3 * a2d[a]
        for b in range(5):
            if a != b: M2[a][b] = 3 * (v2[a]*v1[b] - v1[a]*v2[b]) // (d[a] - d[b])
        M2[5][a] = 3 * v2[a]
    K_int = [[[M[r][a] for M in (M0, M1, M2)] for a in range(5)] for r in range(6)]
    def build_k(k):
        sym_c = list(itertools.combinations_with_replacement(range(3), k))
        alt_c = list(itertools.combinations(range(5), k))
        d_in, d_out = len(sym_c), len(alt_c)
        sym_perms = [list(set(itertools.permutations(c))) for c in sym_c]
        n = d_in * d_out
        J = [[0]*n for _ in range(n)]
        for r_tup in itertools.product(range(6), repeat=k):
            vec = [0]*n
            for idx_I, perms_I in enumerate(sym_perms):
                for idx_A, cA in enumerate(alt_c):
                    s = 0
                    if k == 2:
                        K0r, K1r = K_int[r_tup[0]], K_int[r_tup[1]]
                        a0, a1 = cA
                        for p0, p1 in perms_I:
                            s += K0r[a0][p0]*K1r[a1][p1] - K0r[a1][p0]*K1r[a0][p1]
                    else:
                        K0r, K1r, K2r = K_int[r_tup[0]], K_int[r_tup[1]], K_int[r_tup[2]]
                        a0, a1, a2 = cA
                        for p0, p1, p2 in perms_I:
                            m00, m01, m02 = K0r[a0][p0], K1r[a0][p1], K2r[a0][p2]
                            m10, m11, m12 = K0r[a1][p0], K1r[a1][p1], K2r[a1][p2]
                            m20, m21, m22 = K0r[a2][p0], K1r[a2][p1], K2r[a2][p2]
                            s += (m00*(m11*m22 - m12*m21) - m01*(m10*m22 - m12*m20) + m02*(m10*m21 - m11*m20))
                    vec[idx_I * d_out + idx_A] = s
            for p in range(n):
                vp = vec[p]
                if vp:
                    rp = J[p]
                    for q in range(p, n):
                        if vec[q]: rp[q] += vp * vec[q]
        for p in range(n):
            for q in range(p): J[p][q] = J[q][p]
        return J
    J1 = build_k(2); J_S3 = build_k(3)
    c2 = list(itertools.combinations(range(5), 2)); c3 = list(itertools.combinations(range(5), 3))
    idx3 = {c: i for i, c in enumerate(c3)}
    K_map = {}
    for col, c in enumerate(c2):
        comp = tuple(x for x in range(5) if x not in c)
        tup = c + comp
        inv = sum(1 for i in range(5) for j in range(i+1, 5) if tup[i] > tup[j])
        K_map[col] = (idx3[comp], -1 if (inv % 2) else 1)
    J2 = [[0]*100 for _ in range(100)]
    for m in range(10):
        km, sm = K_map[m]
        for n in range(10):
            kn, sn = K_map[n]
            sgn = sm * sn
            for b in range(10):
                for bp in range(10):
                    J2[m*10+b][n*10+bp] = sgn * J_S3[b*10+km][bp*10+kn]
    Z60 = [[0]*60 for _ in range(60)]
    for i in range(6):
        for j in range(i, 6):
            for b in range(10):
                for bp in range(10):
                    s = 0
                    for m in range(10):
                        im = i*10+m; mb = m*10+b
                        for n in range(10):
                            v1 = J1[im][j*10+n]
                            if v1: s += v1 * J2[mb][n*10+bp]
                    Z60[i*10+b][j*10+bp] = Z60[j*10+bp][i*10+b] = s
    gZ = math.gcd(*[abs(x) for row in Z60 for x in row if x != 0])
    return [[x // gZ for x in row] for row in Z60], gZ

def exact_obj_matmul(A, B):
    """Exact Python arbitrary-precision integer matrix multiply via object arrays."""
    return A.astype(object) @ B.astype(object)

def exact_split_matmul(A_obj, B_obj):
    """
    Overflow-checked 100% exact integer matrix product A_obj @ B_obj using base-2^18 signed chunks
    in C-level int64 (every sub-product satisfies |a_i|*|b_j|*k < 2^18 * 2^18 * 2048 = 2^47 << 2^62!).
    Handles arbitrary-bit Python integers with ZERO floating-point operations and ZERO overflow!
    """
    A_arr = np.asarray(A_obj, dtype=object)
    B_arr = np.asarray(B_obj, dtype=object)
    k = A_arr.shape[1]
    BASE_BITS = 18
    BASE = 1 << BASE_BITS
    MASK = BASE - 1
    def decompose(M):
        chunks = []
        # Extract base-2^18 chunks (centered or unsigned + sign bit via remainder? Use centered in [-BASE/2, BASE/2]!)
        cur = M.copy()
        half = BASE >> 1
        while True:
            # Check if all zero
            mx = max((abs(int(x)) for x in cur.ravel()), default=0)
            if mx == 0:
                break
            # Exact centered digit: d = ((x + half) & MASK) - half in [-half, half-1]
            c = np.empty(cur.shape, dtype=np.int64)
            nxt = np.empty(cur.shape, dtype=object)
            for idx in np.ndindex(cur.shape):
                v = int(cur[idx])
                d = ((v + half) & MASK) - half
                c[idx] = d
                nxt[idx] = (v - d) >> BASE_BITS
            chunks.append(c)
            cur = nxt
        return chunks if chunks else [np.zeros(M.shape, dtype=np.int64)]
    A_ch = decompose(A_arr)
    B_ch = decompose(B_arr)
    for X in A_ch:
        mx = int(np.max(np.abs(X))) if X.size else 0
        for Y in B_ch:
            my = int(np.max(np.abs(Y))) if Y.size else 0
            check(mx * my * k < (1 << 62), f"int64 chunk overflow: {mx}*{my}*{k}")
    out = np.zeros((A_arr.shape[0], B_arr.shape[1]), dtype=object)
    for i, Ai in enumerate(A_ch):
        for j, Bj in enumerate(B_ch):
            prod = (Ai @ Bj).astype(object)
            shift = (i + j) * BASE_BITS
            if shift: prod = prod * (1 << shift)
            out = out + prod
    return out

def main():
    t0 = time.time()
    sub_dir = os.path.dirname(os.path.abspath(__file__))
    print("======================================================================")
    print("ZERO-FLOAT EXACT 2-EXTENSION VERIFIER FOR HODGE (2+3=5) Z_{6x10}")
    print(f"Python {sys.version.split()[0]} | Optimize flag: {sys.flags.optimize}")
    print("======================================================================")

    # 1. Rebuild exact integer Z_{6x10} and exact QQ kernel K_0 (15 x 60)
    Z_int, gZ = build_exact_Z60_from_pencil()
    dA, dB, n, r = 6, 10, 60, 45
    DM_Z = DomainMatrix([[QQ(x) for x in row] for row in Z_int], (n, n), QQ)
    NS_Z = DM_Z.nullspace()
    check(NS_Z.shape == (15, 60), f"kernel shape {NS_Z.shape}")
    K0_qq = NS_Z.to_list()
    print(f"[2EXT.1 PASS] Exact integer Z_{{6x10}} rebuilt (gcd={gZ}), exact QQ kernel dim = 15 ({time.time()-t0:.2f}s).")

    # 2. Exact rational kernel-annihilated support spaces H+ (180) and H- (135)
    sym_p = [(i, j) for i in range(dB) for j in range(i, dB)]
    alt_p = [(i, j) for i in range(dB) for j in range(i+1, dB)]
    def exact_H(pairs, is_sym):
        ms = len(pairs); rows_dict = {}
        for k in range(15):
            rk = K0_qq[k]
            for b2 in range(dB):
                r_idx = k * dB + b2; rm = {}
                for a in range(dA):
                    base = a * dB
                    for p_idx, (i, j) in enumerate(pairs):
                        val = QQ(0)
                        if j == b2: val += rk[base + i]
                        if i == b2 and i != j: val += rk[base + j] if is_sym else -rk[base + j]
                        if val: rm[a * ms + p_idx] = val
                if rm: rows_dict[r_idx] = rm
        return DomainMatrix(rows_dict, (15 * dB, dA * ms), QQ).nullspace()

    t1 = time.time()
    NS_p = exact_H(sym_p, True)  # 180 x 330
    NS_m = exact_H(alt_p, False) # 135 x 270
    hp, hm = NS_p.shape[0], NS_m.shape[0]
    check((hp, hm) == (180, 135), f"support dims {(hp, hm)}")
    print(f"[2EXT.2 PASS] Exact rational support spaces H+={hp}/330, H-={hm}/270 verified ({time.time()-t1:.2f}s).")

    # 3. Load exact integer certificate arrays
    cert_path = os.path.join(sub_dir, "hodge23_6x10_2ext_cert.npz")
    data = np.load(cert_path)
    S_U_bits = int(data["S_U_bits"]); cp_exp = int(data["cp_exp"]); cm_exp = int(data["cm_exp"])
    S_T = int(data["S_T"]); S_X = int(data["S_X"]); S_L = int(data["S_L"])
    p_shift = int(data["p_shift"]); delta_int = int(data["delta_int"])
    Up_int = data["Up_int"].astype(np.int64)
    Um_int = data["Um_int"].astype(np.int64)
    V_int  = data["V_int"].astype(np.int64) # 60 x 45
    Xp_int = data["Xp_int"].astype(np.int64)
    Xm_int = data["Xm_int"].astype(np.int64)
    L_p_int = data["L_p_int"].astype(np.int64)
    L_m_int = data["L_m_int"].astype(np.int64)

    # Check symmetry of Xp_int, Xm_int
    check(np.array_equal(Xp_int, Xp_int.T) and np.array_equal(Xm_int, Xm_int.T), "X not symmetric")

    # 4. Exact rational injectivity of V on ran(Z_int): rank(V_int^T Z_int) == 45 over Q!
    VZ_int = V_int.T.astype(object) @ np.array(Z_int, dtype=object) # 45 x 60 exact integers
    DM_VZ = DomainMatrix([[QQ(int(x)) for x in row] for row in VZ_int], (r, n), QQ)
    rk_VZ = DM_VZ.rank()
    check(rk_VZ == 45, f"V^T Z rank {rk_VZ} != 45")
    print(f"[2EXT.3 PASS] Exact rational injectivity rank(V^T Z) = {rk_VZ} == 45 verified over Q.")

    # 5. Exact arbitrary-precision integer PSD floor checks on Xp_int and Xm_int!
    t2 = time.time()
    for lbl, X_i, L_i in [("Xp", Xp_int, L_p_int), ("Xm", Xm_int, L_m_int)]:
        h = X_i.shape[0]
        M_i = X_i.astype(object).copy()
        for idx in range(h): M_i[idx, idx] -= delta_int
        E = (S_L * S_L) * M_i - exact_obj_matmul(L_i, L_i.T)
        gm = min(E[i, i] - sum(abs(E[i, j]) for j in range(h) if j != i) for i in range(h))
        check(gm > 0, f"{lbl} Gershgorin margin {gm} <= 0")
    delta_q = Fraction(delta_int, S_X)
    print(f"[2EXT.4 PASS] Exact integer PSD floors X_p, X_m >= delta*I verified (delta = {delta_int}/{S_X}, {time.time()-t2:.2f}s).")

    # 6. Compute EXACT rational Kraus matrices W_s[b] = V^T B_s_pre[:, b, :] over Q,
    #    then dyadic-quantize to W_s_hat = W_s_int / 2^{W_bits} with ZERO-FLOAT exact error enclosure!
    # Notice: B_s_pre = B_s_orig @ (U_s_int * 2^{exp_s - S_U_bits})
    #   where B_s_orig[a, b1, b2, j] = sum_p U_sec[b1, b2, p] * NS_s[j, a*ms + p]
    #   So W_s_orig[b2][col_r, j] = sum_{a, b1} V_exact[a*dB + b1, col_r] * B_s_orig[a, b1, b2, j]
    #   And W_s[b2] = W_s_orig[b2] @ U_s_exact!
    # Do the contraction (V_int^T @ B_s_orig) FIRST using DomainMatrix over QQ (tiny sparse matrix!),
    # then multiply by U_s_int over QQ — super fast (~2 seconds)!
    t3 = time.time()
    W_bits = 44 # grid 2^{-44} -> entry error <= 2^{-45} ~ 2.8e-14!
    S_W_grid = 1 << W_bits

    def build_exact_and_dyadic_W(NS_s, pairs, is_sym, U_int, u_exp):
        ms = len(pairs); h = NS_s.shape[0]
        D_s, NS_zz = NS_s.clear_denoms()
        D_s_int = int(D_s.element)
        check(D_s_int > 0, "clear_denoms denominator must be > 0")
        NS_int_T = np.array([[int(x) for x in row] for row in NS_zz.to_list()], dtype=object).T
        C_int = NS_int_T @ U_int.astype(object)
        tot_shift = W_bits + (p_shift - 14) + (u_exp - S_U_bits)
        W_hat_int = np.zeros((dB, r, h), dtype=object)
        for b2 in range(dB):
            Wb_int = np.zeros((r, h), dtype=object)
            for col_r in range(r):
                acc = np.zeros(h, dtype=object)
                for a in range(dA):
                    base = a * dB
                    for p_idx, (i, j) in enumerate(pairs):
                        val_i = 0
                        if j == b2: val_i += int(V_int[base + i, col_r])
                        if i == b2 and i != j: val_i += int(V_int[base + j, col_r]) if is_sym else -int(V_int[base + j, col_r])
                        if val_i:
                            acc += val_i * C_int[a * ms + p_idx]
                Wb_int[col_r] = acc
            for rr in range(r):
                for cc in range(h):
                    val = int(Wb_int[rr, cc])
                    if tot_shift >= 0:
                        num = val << tot_shift; den = D_s_int
                    else:
                        num = val; den = D_s_int << (-tot_shift)
                    rounded = (2 * num + den) // (2 * den)
                    check(2 * abs(num - rounded * den) <= den, "dyadic rounding error bound violated")
                    W_hat_int[b2, rr, cc] = rounded
        eps_sq = Fraction(dB * r * h, 1 << (2 * W_bits + 2))
        return W_hat_int, eps_sq

    Wp_hat_int, eps_p_sq = build_exact_and_dyadic_W(NS_p, sym_p, True,  Up_int, cp_exp)
    Wm_hat_int, eps_m_sq = build_exact_and_dyadic_W(NS_m, alt_p, False, Um_int, cm_exp)
    print(f"[2EXT.5 PASS] Exact QQ Kraus tensors W_p, W_m computed & dyadic-enclosed at 2^-{W_bits} ({time.time()-t3:.2f}s).")

    # 7. Exact rational residual bound R_ub >= ||V^T(Z/S_T)V - M_V(X_p, X_m)||_F!
    t4 = time.time()
    VTZV_int = exact_obj_matmul(exact_obj_matmul(V_int.T, np.array(Z_int, dtype=object)), V_int)
    v_pow2 = 2 * (p_shift - 14)
    v_scale_q = Fraction(1 << v_pow2, S_T) if v_pow2 >= 0 else Fraction(1, S_T * (1 << (-v_pow2)))
    T_tgt_q = [[Fraction(int(VTZV_int[i, j])) * v_scale_q for j in range(r)] for i in range(r)]

    T_rec_int = np.zeros((r, r), dtype=object)
    for b in range(dB):
        T_rec_int += exact_obj_matmul(exact_obj_matmul(Wp_hat_int[b], Xp_int), Wp_hat_int[b].T)
        T_rec_int += exact_obj_matmul(exact_obj_matmul(Wm_hat_int[b], Xm_int), Wm_hat_int[b].T)
    rec_den = (S_W_grid * S_W_grid) * S_X
    res_hat_sq = Fraction(0)
    for i in range(r):
        for j in range(r):
            diff = T_tgt_q[i][j] - Fraction(int(T_rec_int[i, j]), rec_den)
            res_hat_sq += diff * diff

    def rat_sqrt_ub(q):
        sc = 1 << 100
        v = (q.numerator * sc + q.denominator - 1) // q.denominator
        return Fraction(math.isqrt(v) + 1, 1 << 50)

    def frob_sq_int(A, den):
        s = sum(int(x) * int(x) for x in A.ravel())
        return Fraction(s, den * den)

    Wp_frob_ub = rat_sqrt_ub(frob_sq_int(Wp_hat_int, S_W_grid))
    Wm_frob_ub = rat_sqrt_ub(frob_sq_int(Wm_hat_int, S_W_grid))
    Xp_frob_ub = rat_sqrt_ub(frob_sq_int(Xp_int, S_X))
    Xm_frob_ub = rat_sqrt_ub(frob_sq_int(Xm_int, S_X))
    eps_p_ub = rat_sqrt_ub(eps_p_sq)
    eps_m_ub = rat_sqrt_ub(eps_m_sq)

    dM_p_ub = (2 * Wp_frob_ub + eps_p_ub) * eps_p_ub
    dM_m_ub = (2 * Wm_frob_ub + eps_m_ub) * eps_m_ub
    res_hat_ub = rat_sqrt_ub(res_hat_sq)
    R_ub = res_hat_ub + dM_p_ub * Xp_frob_ub + dM_m_ub * Xm_frob_ub
    print(f"[2EXT.6 PASS] Exact rational residual enclosure ({time.time()-t4:.2f}s):")
    print(f"              ||Delta_hat||_F <= {float(res_hat_ub):.3e}, ||M-M_hat||*||X|| <= {float(dM_p_ub*Xp_frob_ub + dM_m_ub*Xm_frob_ub):.3e}")
    print(f"              => EXACT R_ub >= ||Delta_V||_F : R_ub <= {float(R_ub):.3e}")

    # 8. Exact integer Gram matrix G_rat (1035 x 1035, ZERO sqrt(2)!) using G_bits=32, D_bits=30!
    t5 = time.time()
    G_bits = 32
    shift_g = W_bits - G_bits # 12 bits
    Wp_g = np.array([[[int(x) >> shift_g for x in row] for row in mat] for mat in Wp_hat_int], dtype=object)
    Wm_g = np.array([[[int(x) >> shift_g for x in row] for row in mat] for mat in Wm_hat_int], dtype=object)
    eps_gp_ub = rat_sqrt_ub(Fraction(dB * r * hp, 1 << (2 * G_bits)))
    eps_gm_ub = rat_sqrt_ub(Fraction(dB * r * hm, 1 << (2 * G_bits)))

    D_rows = []
    for W_g in (Wp_g, Wm_g):
        for b in range(dB):
            for c in range(dB):
                D_bc = exact_split_matmul(W_g[b], W_g[c].T)
                D_rows.append(D_bc.reshape(r * r))
    D_stack = np.array(D_rows, dtype=object) # (200, 2025) scale = 2^{64}
    D_bits = 30
    D_shift = 2 * G_bits - D_bits # 34 bits
    D_q_obj = np.array([[int(x) >> D_shift for x in row] for row in D_stack], dtype=object)
    T4_obj = exact_split_matmul(D_q_obj.T, D_q_obj) # (2025, 2025) scale = 2^{60}
    T4_4 = T4_obj.reshape(r, r, r, r)

    tri_i, tri_j = np.triu_indices(r)
    m = len(tri_i)
    check(m == 1035, "m != 1035")
    T4_re = T4_4.transpose(0, 2, 1, 3).reshape(r*r, r*r)
    G_rat_obj = np.zeros((m, m), dtype=object)
    Row_T = np.empty((m, r*r), dtype=object)
    for u, (i, j) in enumerate(zip(tri_i, tri_j)):
        Row_T[u] = T4_re[i*r + i] if i == j else (T4_re[i*r + j] + T4_re[j*r + i])
    for v, (k, l) in enumerate(zip(tri_i, tri_j)):
        G_rat_obj[:, v] = Row_T[:, k*r + k] if k == l else (Row_T[:, k*r + l] + Row_T[:, l*r + k])

    Wpg_frob_ub = rat_sqrt_ub(frob_sq_int(Wp_g, 1 << G_bits))
    Wmg_frob_ub = rat_sqrt_ub(frob_sq_int(Wm_g, 1 << G_bits))
    M_g_op_ub = Wpg_frob_ub * Wpg_frob_ub + Wmg_frob_ub * Wmg_frob_ub
    dM_g_ub = (2 * Wpg_frob_ub + eps_gp_ub) * eps_gp_ub + (2 * Wmg_frob_ub + eps_gm_ub) * eps_gm_ub
    err_G_stepA = (2 * M_g_op_ub + dM_g_ub) * dM_g_ub
    dD_ub = Fraction(r, 1 << D_bits)
    err_G_stepB = Fraction(0)
    for t in range(D_q_obj.shape[0]):
        dt_frob = rat_sqrt_ub(frob_sq_int(D_q_obj[t], 1 << D_bits))
        err_G_stepB += (2 * dt_frob + dD_ub) * dD_ub
    err_G_total = err_G_stepA + err_G_stepB

    check("L_Grat_int" in data, "L_Grat_int missing from cert npz")
    L_Grat_int = data["L_Grat_int"].astype(np.int64)
    S_LGr = int(data["S_LGr"]) # 2^16
    check(err_G_total < Fraction(1, 128), f"Gram perturbation bound too large: {float(err_G_total):.3e}")
    scale_60 = 1 << (2 * D_bits) # 2^60
    check(scale_60 % (S_LGr * S_LGr) == 0 and scale_60 % 128 == 0, "power-of-2 divisibility")
    q_LG = scale_60 // (S_LGr * S_LGr) # 2^28
    mu_9_128_scaled = (9 * scale_60) // 128
    LGLGT = exact_split_matmul(L_Grat_int, L_Grat_int.T)
    E_G = G_rat_obj - q_LG * LGLGT
    for u, (i, j) in enumerate(zip(tri_i, tri_j)):
        w_u = 1 if i == j else 2
        E_G[u, u] -= w_u * mu_9_128_scaled
    gm_G = min(E_G[u, u] - sum(abs(E_G[u, v]) for v in range(m) if v != u) for u in range(m))
    check(gm_G > 0, f"Exact integer Gershgorin failed on G_rat: {gm_G}")
    print(f"[2EXT.7 PASS] Exact integer 1035x1035 Gram G_rat verified ({time.time()-t5:.2f}s):")
    print(f"              Exact rational ||G_V - G_q||_op <= {float(err_G_total):.3e} < 1/128")
    print(f"              Exact integer Gershgorin margin on G_rat - (9/128)D_2 - L L^T = {gm_G} > 0 => lambda_min(G_V) >= 1/16 EXACTLY!")

    # 9. FINAL EXACT RATIONAL BANACH / MOORE-PENROSE LIFTING INEQUALITY!
    # We need R_ub^2 < (1/16) * delta_q^2!
    lhs_banach = R_ub * R_ub
    rhs_banach = Fraction(1, 16) * delta_q * delta_q
    check(lhs_banach < rhs_banach, f"Banach lifting failed: {float(lhs_banach)} >= {float(rhs_banach)}")
    ratio_safety = math.isqrt((rhs_banach // lhs_banach))
    print(f"[2EXT.8 PASS] EXACT RATIONAL BANACH LIFTING INEQUALITY SATISFIED:")
    print(f"              ||Delta_V||_F^2 <= {float(lhs_banach):.3e}  <  (1/16)*delta^2 = {float(rhs_banach):.3e}")
    print(f"              CERTIFIED SAFETY FACTOR >= {ratio_safety}x (ZERO FLOATS!)")
    print(f"\n*** ZERO-FLOAT PROOF COMPLETE: Z_{{6x10}} ADMITS AN EXACT SYMMETRIC 2-EXTENSION ({time.time()-t0:.2f}s) ***")

if __name__ == "__main__":
    main()
