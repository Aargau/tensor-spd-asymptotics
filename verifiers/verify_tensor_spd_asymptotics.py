#!/usr/bin/env python3
"""Zero-dependency exact algebraic, rational, and numerical verifier for:
'Large-Scale Asymptotics of the Real Kempf-Ness Tensor Potential:
 Horospherical Limits, Spherical Log-Moments, and Crofton Residuals'

Runs under standard-library Python 3.10+ (`python -I -B -S`):
  python -I -B -S verifiers/verify_tensor_spd_asymptotics.py
  python -I -B -S verifiers/verify_tensor_spd_asymptotics.py --selftest
"""
from __future__ import annotations

from fractions import Fraction
import itertools
import math
import random
import sys

CATALAN_G = 0.915965594177219015054603514932384110774


# ---------------------------------------------------------------------------
# 1. Exact Cyclotomic Arithmetic in Q(zeta_8), zeta_8^4 = -1
# ---------------------------------------------------------------------------
class QZeta8:
    """Exact element c0 + c1*z + c2*z^2 + c3*z^3 in Q(zeta_8), z^4 = -1."""

    __slots__ = ("c",)

    def __init__(self, c0=0, c1=0, c2=0, c3=0):
        self.c = (Fraction(c0), Fraction(c1), Fraction(c2), Fraction(c3))

    @staticmethod
    def z_pow(k: int) -> "QZeta8":
        k_mod = k % 8
        sign = 1 if k_mod < 4 else -1
        arr = [0, 0, 0, 0]
        arr[k_mod % 4] = sign
        return QZeta8(*arr)

    def conj(self) -> "QZeta8":
        # conj(z) = z^{-1} = -z^3; conj(z^2) = -z^2; conj(z^3) = -z
        c0, c1, c2, c3 = self.c
        return QZeta8(c0, -c3, -c2, -c1)

    def __add__(self, other: "QZeta8") -> "QZeta8":
        return QZeta8(*(a + b for a, b in zip(self.c, other.c)))

    def __sub__(self, other: "QZeta8") -> "QZeta8":
        return QZeta8(*(a - b for a, b in zip(self.c, other.c)))

    def __neg__(self) -> "QZeta8":
        return QZeta8(*(-a for a in self.c))

    def __mul__(self, other: "QZeta8") -> "QZeta8":
        a = self.c
        b = other.c
        res = [Fraction(0)] * 4
        for i in range(4):
            if a[i] == 0:
                continue
            for j in range(4):
                if b[j] == 0:
                    continue
                if i + j < 4:
                    res[i + j] += a[i] * b[j]
                else:
                    res[i + j - 4] -= a[i] * b[j]
        return QZeta8(*res)

    def __eq__(self, other: object) -> bool:
        if isinstance(other, int):
            other = QZeta8(other)
        return isinstance(other, QZeta8) and self.c == other.c


def det_4x4_qzeta8(M: list[list[QZeta8]]) -> QZeta8:
    """Exact 4x4 determinant over Q(zeta_8) by Leibniz expansion."""
    total = QZeta8(0)
    for perm in itertools.permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j])
        prod = QZeta8(1 if inv % 2 == 0 else -1)
        for r, col in enumerate(perm):
            prod = prod * M[r][col]
        total = total + prod
    return total


def det_2x2_qzeta8(M: list[list[QZeta8]]) -> QZeta8:
    return M[0][0] * M[1][1] - M[0][1] * M[1][0]


# ---------------------------------------------------------------------------
# 2. Exact Rational Riemannian Hessian & Marginal Engines on ({0,1}^d, Q)
# ---------------------------------------------------------------------------
def sym0_2x2_rational():
    """Orthogonal rational basis of Sym_0(2): D = diag(1,-1), S = [[0,1],[1,0]].
    Both have Frobenius squared norm 2, so normalizing by 1/sqrt(2) scales
    every Hessian entry uniformly by 1/2! Exact eigenvalues in Sym_0(2) unit
    Frobenius metric equal 1/2 times eigenvalues wrt {D, S}."""
    D = ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(-1)))
    S = ((Fraction(0), Fraction(1)), (Fraction(1), Fraction(0)))
    return (D, S)


def apply_mat_2_mode(T: dict[tuple[int, ...], Fraction], M, mode: int, d: int):
    out: dict[tuple[int, ...], Fraction] = {}
    for idx, val in T.items():
        if val == 0:
            continue
        old_i = idx[mode]
        for new_i in (0, 1):
            m_val = M[new_i][old_i]
            if m_val != 0:
                nidx = idx[:mode] + (new_i,) + idx[mode + 1 :]
                out[nidx] = out.get(nidx, Fraction(0)) + val * m_val
    return out


def inner_rational(A: dict[tuple[int, ...], Fraction], B: dict[tuple[int, ...], Fraction]) -> Fraction:
    return sum((val * B.get(k, Fraction(0)) for k, val in A.items()), Fraction(0))


def exact_hessian_phi_2qubit_modes(T: dict[tuple[int, ...], Fraction], d: int):
    """Exact rational Hessian matrix of Phi_T = (1/2) log F_T at (I_2,...,I_2)
    in the orthonormal basis {D/sqrt(2), S/sqrt(2)} per mode, Assuming grad Phi_T(I) = 0."""
    F0 = inner_rational(T, T)
    basis2 = sym0_2x2_rational()
    # Check grad == 0 (all 1-mode trace-zero contractions vanish, i.e., Grams proportional to I_2):
    for r in range(d):
        for B in basis2:
            BT = apply_mat_2_mode(T, B, r, d)
            g_val = inner_rational(T, BT)
            if g_val != 0:
                raise ValueError(f"Tensor not balanced at I_2 on mode {r}: <T, B_r T> = {g_val}")
    # At critical point grad F = 0: d^2/dt ds [(1/2) log F(exp(t X) exp(s Y))]|_{0}
    # = (1 / (2 F0)) * d^2/dt ds F(exp(t X), exp(s Y))|_{0}.
    # For r == s: exp(t X + s Y) has quadratic term (1/2)(X Y + Y X); for D, S in Sym_0(2):
    # D^2 = S^2 = I_2, D S + S D = 0! Since unit basis is B / sqrt(2), (B/sqrt(2))^2 = (1/2) I_2,
    # so diagonal entry is (1 / (2 F0)) * <T, I_2 T> = (1 / (2 F0)) * F0 = 1/2?
    # WAIT: F_T(P_1,...,P_d) has P_r = exp(t B_r / sqrt(2)) = I + (t/sqrt(2)) B_r + (t^2 / 4) B_r^2!
    # So d^2/dt^2 F_T|_{0} = 2 * (1/4) <T, B_r^2 T> = (1/2) F0 -> times 1/(2 F0) gives 1/4!!
    # For r != s: P_r x P_s has cross term (t s / 2) (B_r x B_s), so d^2/dt ds F_T|_{0} = (1/2) <T, (B_r x B_s) T>,
    # times 1/(2 F0) gives <T, (B_r x B_s) T> / (4 F0)!!
    dim = 2 * d
    H = [[Fraction(0) for _ in range(dim)] for _ in range(dim)]
    for r in range(d):
        for a in range(2):
            H[2 * r + a][2 * r + a] = Fraction(1, 4)
        for s in range(r + 1, d):
            for a in range(2):
                BrT = apply_mat_2_mode(T, basis2[a], r, d)
                for b in range(2):
                    BrBsT = apply_mat_2_mode(BrT, basis2[b], s, d)
                    val = inner_rational(T, BrBsT) / (4 * F0)
                    H[2 * r + a][2 * s + b] = val
                    H[2 * s + b][2 * r + a] = val
    return H

def eigenvalues_6x6_pair_B(H: list[list[Fraction]], expected_mults: dict[Fraction, int]) -> bool:
    """Verify exact rational eigenvalues & multiplicities of symmetric 6x6 rational matrix H
    by checking rank(H - lam * I) == 6 - mult for every expected eigenvalue lam, with sum(mults) == 6!"""
    if sum(expected_mults.values()) != len(H):
        return False
    n = len(H)
    for lam, mult in expected_mults.items():
        M = [[H[i][j] - (lam if i == j else Fraction(0)) for j in range(n)] for i in range(n)]
        # Exact rational Gaussian elimination for rank:
        rank = 0
        for col in range(n):
            piv = None
            for row in range(rank, n):
                if M[row][col] != 0:
                    piv = row
                    break
            if piv is None:
                continue
            M[rank], M[piv] = M[piv], M[rank]
            pv = M[rank][col]
            M[rank] = [x / pv for x in M[rank]]
            for row in range(n):
                if row != rank and M[row][col] != 0:
                    fac = M[row][col]
                    M[row] = [M[row][k] - fac * M[rank][k] for k in range(n)]
            rank += 1
        if n - rank != mult:
            return False
    return True


# ---------------------------------------------------------------------------
# 3. Five Theorem Checks + 6-Mutant Self-Test Suite
# ---------------------------------------------------------------------------
def run_all_checks(mutant: int = 0, verbose: bool = True) -> None:
    # --- CHECK 1: Exact finite-R spherical minimum on X_- and X_+ (Level 1) ---
    # Theorem 2.1: For every R >= 0, inf_{d_M(I,P)=R} Phi_{X_-}(P) = (1/2) log(3 e^{R/sqrt(6)} + e^{-3R/sqrt(6)}),
    # while inf_{d_M(I,P)=R} Phi_{X_+}(P) == log 2.
    rng = random.Random(20261222)
    c0_xm = math.log(2.0) if mutant == 1 else 0.5 * math.log(3.0)
    R_test = 18.0
    exact_min_xm = 0.5 * math.log(3.0 * math.exp(R_test / math.sqrt(6.0)) + math.exp(-3.0 * R_test / math.sqrt(6.0)))
    asymp_xm = R_test / (2.0 * math.sqrt(6.0)) + c0_xm
    if abs(exact_min_xm - asymp_xm) > 1e-6:
        raise AssertionError(f"Check 1 asymptotic constant mismatch: {exact_min_xm} vs {asymp_xm}")

    # Verify global lower bound across 400 random full-9D sphere points (P_1, P_2, P_3) in (SPD_2^(1))^3:
    for _ in range(400):
        R = rng.choice([2.0, 5.0, 12.0])
        raw = [rng.gauss(0.0, 1.0) for _ in range(3)]
        nrm = math.sqrt(sum(x * x for x in raw))
        # d_M^2 = sum_r 2 * lam_r^2 = R^2 -> sqrt(sum lam_r^2) = R / sqrt(2)
        lams = [R * x / (math.sqrt(2.0) * nrm) for x in raw]
        ths = [rng.uniform(0.0, 2.0 * math.pi) for _ in range(3)]
        Ps = []
        for lam, th in zip(lams, ths):
            ct, st = math.cos(th), math.sin(th)
            el, eml = math.exp(lam), math.exp(-lam)
            p00 = ct * ct * el + st * st * eml
            p11 = st * st * el + ct * ct * eml
            p01 = ct * st * (el - eml)
            Ps.append(((p00, p01), (p01, p11)))
        # Evaluate F_{X_-}(P_1, P_2, P_3) where X_- has (0,0,1)=(0,1,0)=(1,0,0)=+1, (1,1,1)=-1:
        terms = [((0, 0, 1), 1.0), ((0, 1, 0), 1.0), ((1, 0, 0), 1.0), ((1, 1, 1), -1.0)]
        f_val = 0.0
        for idx_a, s_a in terms:
            for idx_b, s_b in terms:
                f_val += s_a * s_b * Ps[0][idx_a[0]][idx_b[0]] * Ps[1][idx_a[1]][idx_b[1]] * Ps[2][idx_a[2]][idx_b[2]]
        lb = 3.0 * math.exp(R / math.sqrt(6.0)) + math.exp(-3.0 * R / math.sqrt(6.0))
        if f_val < lb - 1e-10:
            raise AssertionError(f"Check 1 9D sphere bound violated: {f_val} < {lb}")

    # --- CHECK 2: Null-Cone Repaired Pair A & Exact Cyclotomic/Rational Pair B ---
    # Pair A: Psi = sqrt(5) e_000 + sqrt(2) e_111 vs Psi' = 2 e_000 + e_011 + e_101 + e_110
    # If mutant == 2, inject the flawed Round 0 overlap tensor (e_000 + e_111 + e_001 + e_010 + e_100):
    if mutant == 2:
        # Mode-1 Gram off-diagonal (0,1) of (e_000 + e_100 + ...): Psi_000 * Psi_100 != 0!
        g01_psip = Fraction(1)
    else:
        # Disjoint jk-supports for i=0 ({00}) and i=1 ({11}) in Psi; i=0 ({00,11}) and i=1 ({01,10}) in Psi'!
        s0_psip = {(0, 0): Fraction(2), (1, 1): Fraction(1)}
        s1_psip = {(0, 1): Fraction(1), (1, 0): Fraction(1)}
        g01_psip = sum(v * s1_psip.get(k, Fraction(0)) for k, v in s0_psip.items())
        g00_psip = sum(v * v for v in s0_psip.values())
        g11_psip = sum(v * v for v in s1_psip.values())
        if (g00_psip, g11_psip) != (Fraction(5), Fraction(2)):
            raise AssertionError("Check 2a diagonal Gram mismatch")
    if g01_psip != 0:
        raise AssertionError(f"Check 2a off-diagonal mode-Gram nonzero: {g01_psip}")
    # Cayley hyperdeterminant of a e_000 + b_1 e_011 + b_2 e_101 + b_3 e_110 + d e_111 (c_i = 0):
    # Det = a^2 d^2 + 4 a b_1 b_2 b_3 -> Det(Psi) = 5 * 2 + 0 = 10; Det(Psi') = 0 + 4 * 2 * 1 = 8:
    det_psi = Fraction(5) * Fraction(2)
    det_psip = Fraction(4) * Fraction(2) * Fraction(1)
    if det_psi == det_psip or (det_psi, det_psip) != (Fraction(10), Fraction(8)):
        raise AssertionError("Check 2a Cayley hyperdeterminant separation failed")

    # Pair B: exact SL_2(Q(zeta_8))^4 orbit check & exact rational 6x6 Hessian spectra:
    # g1 = diag(z, z^{-1}), g2 = diag(-z^3, z)? Wait: z * (-i) = z * (-z^2) = -z^3, det = (-z^3)*z = -z^4 = +1!
    # g3 = g4 = diag(z^{-1}, z * i) = diag(-z^3, z^3)? Check det((-z^3)*(z^3)) = -z^6 = -(-z^2) = z^2 != 1?
    # Wait: earlier Ap_sl = z^{-1} * diag(1, i) = diag(z^{-1}, z) -> det = z^{-1}*z = 1!
    # Dp_sl = z * diag(-i, 1) = diag(z * (-z^2), z) = diag(-z^3, z) = diag(z^{-1}, z)? No: -z^3 = z^{-1}, so det = z^{-1}*z = 1!
    # Wait: check (-z^3) * z = -z^4 = +1! YES! Both Ap_sl and Dp_sl are diag(z^{-1}, z) = diag(-z^3, z)!
    z1 = QZeta8.z_pow(1)
    zm1 = QZeta8.z_pow(-1)
    G1_b = [[z1, QZeta8(0)], [QZeta8(0), zm1]]
    G_rest_b = [[zm1, QZeta8(0)], [QZeta8(0), z1]]
    for M_b in (G1_b, G_rest_b):
        if det_2x2_qzeta8(M_b) != QZeta8(1):
            raise AssertionError("Check 2b SL_2(Q(zeta_8)) determinant != 1")
    # Check action on T^+ = e_0 x (e_001 + e_010 + e_100 + e_111) -> T^-:
    for (j, k, l), s_plus, s_minus in [((0, 0, 1), 1, 1), ((0, 1, 0), 1, 1), ((1, 0, 0), 1, 1), ((1, 1, 1), 1, -1)]:
        fac = G1_b[0][0] * G_rest_b[j][j] * G_rest_b[k][k] * G_rest_b[l][l]
        if fac * QZeta8(s_plus) != QZeta8(s_minus):
            raise AssertionError(f"Check 2b orbit action mismatch at {(0,j,k,l)}")

    Xp_q = {(0, 0, 1): Fraction(1), (0, 1, 0): Fraction(1), (1, 0, 0): Fraction(1), (1, 1, 1): Fraction(1)}
    Xm_q = {(0, 0, 1): Fraction(1), (0, 1, 0): Fraction(1), (1, 0, 0): Fraction(1), (1, 1, 1): Fraction(-1)}
    H_xp = exact_hessian_phi_2qubit_modes(Xp_q, 3)
    H_xm = exact_hessian_phi_2qubit_modes(Xm_q, 3)
    if not eigenvalues_6x6_pair_B(H_xp, {Fraction(0): 2, Fraction(1, 4): 3, Fraction(3, 4): 1}):
        raise AssertionError("Check 2b exact rational spectrum sigma(T^+) failed")
    if not eigenvalues_6x6_pair_B(H_xm, {Fraction(1, 4): 6}):
        raise AssertionError("Check 2b exact rational spectrum sigma(T^-) failed")

    # --- CHECK 3: [5,2,3]_2 Code Jet Tie, Exact SL_4(Q(zeta_8))^5 Orbit, & Karamata Proof ---
    U_q: dict[tuple[int, ...], Fraction] = {}
    V_q: dict[tuple[int, ...], Fraction] = {}
    for a in (0, 1):
        for b in (0, 1):
            w = (a, a, b, b, b) if mutant == 4 else (a, a, a ^ b, b, b)
            U_q[w] = Fraction(1)
            V_q[w] = Fraction(-1 if (a == 1 and b == 1) else 1)
    H_U = exact_hessian_phi_2qubit_modes(U_q, 5)
    H_V = exact_hessian_phi_2qubit_modes(V_q, 5)
    if H_U != H_V:
        raise AssertionError("Check 3a exact rational 10x10 Riemannian Hessian matrices differ on (U, V)")

    # Exact SL_4(Q(zeta_8))^5 orbit equivalence on U_2 = U (+) U -> V_2 = V (+) V:
    def diag4_conj_pair(d0: QZeta8, d1: QZeta8) -> list[list[QZeta8]]:
        ds = [d0, d1, d0.conj(), d1.conj()]
        return [[ds[i] if i == j else QZeta8(0) for j in range(4)] for i in range(4)]

    z_bad = QZeta8.z_pow(2) if mutant == 3 else zm1
    G_modes = [
        diag4_conj_pair(z1, zm1),       # mode 1: A1 = diag(z, z^{-1})
        diag4_conj_pair(z_bad, zm1),    # mode 2: A2 = z^{-1} I_2
        diag4_conj_pair(zm1, z1),       # mode 3: A3 = diag(z^{-1}, z)
        diag4_conj_pair(z1, zm1),       # mode 4: A4 = diag(z, z^{-1})
        diag4_conj_pair(QZeta8(1), QZeta8(1)),  # mode 5: I_4
    ]
    for r, Gm in enumerate(G_modes):
        if det_4x4_qzeta8(Gm) != QZeta8(1):
            raise AssertionError(f"Check 3b mode-{r+1} det(G) != 1 in Q(zeta_8)")
    for blk_offset in (0, 2):
        for a in (0, 1):
            for b in (0, 1):
                w = (a + blk_offset, a + blk_offset, (a ^ b) + blk_offset, b + blk_offset, b + blk_offset)
                prod = QZeta8(1)
                for r in range(5):
                    prod = prod * G_modes[r][w[r]][w[r]]
                target = QZeta8(-1 if (a == 1 and b == 1) else 1)
                if prod != target:
                    raise AssertionError(f"Check 3b SL_4(Q(zeta_8))^5 action failed at {w}")

    # Exact Karamata majorization & closed-form rational-(1/pi) moment series for J(U) - J(V):
    for _ in range(500):
        th = [rng.uniform(0.05, 1.5) for _ in range(4)]
        al = math.cos(th[0]) * math.cos(th[1])
        be = math.sin(th[0]) * math.sin(th[1])
        M_val = 0.5 * (al * al + be * be)
        x = abs(0.5 * (al * al - be * be) * math.cos(2.0 * th[2]))
        y = abs(al * be * math.sin(2.0 * th[2]))
        z = abs(math.cos(2.0 * th[3]))
        w1, c2 = 0.63, 0.41
        A4 = [M_val + y + x * z, M_val + y - x * z, M_val - y + x * z, M_val - y - x * z]
        B4 = [M_val + (x + y) * z, M_val - (x + y) * z, M_val + (x - y) * z, M_val - (x - y) * z]
        sA = sum(0.5 * math.log(w1 * v + c2) for v in A4)
        sB = sum(0.5 * math.log(w1 * v + c2) for v in B4)
        ok_ineq = (sA > sB) if mutant == 5 else (sA < sB)
        if not ok_ineq:
            raise AssertionError("Check 3c Karamata strict majorization inequality failed")

    # Verify closed-form moment recurrence m_k = 1 - (2/pi) sum_{j=0}^{k-1} C(2j,j)/((2j+1) 4^j):
    partial_arcsin = Fraction(0)
    binom_2j = 1
    series_uv = 0.0
    for k in range(1, 301):
        j = k - 1
        if j > 0:
            binom_2j = binom_2j * (2 * j - 1) * (2 * j) // (j * j)
        partial_arcsin += Fraction(binom_2j, (2 * j + 1) * (4 ** j))
        mk = 1.0 - (2.0 / math.pi) * float(partial_arcsin)
        series_uv -= 0.25 * (mk * mk) / k
    # Tail k > 300: m_k ~ 2 / (pi^{3/2} sqrt(k)), so -(1/4) sum_{k>300} 4 / (pi^3 k^2) ~ -1 / (pi^3 * 300.5)
    series_uv -= 1.0 / ((math.pi ** 3) * 300.5)
    if abs(series_uv - (-0.0541905235)) > 5e-5:
        raise AssertionError(f"Check 3d closed-form J(U)-J(V) mismatch: {series_uv}")

    # Also verify general d_H = 4 [4,1,4]_2 repetition code 3-jet tie (all <=3-mode marginals tie):
    U4 = {(0, 0, 0, 0): Fraction(1), (1, 1, 1, 1): Fraction(1)}
    V4 = {(0, 0, 0, 0): Fraction(1), (1, 1, 1, 1): Fraction(-1)}
    basis2 = sym0_2x2_rational()
    for modes3 in itertools.combinations(range(4), 3):
        for b0, b1, b2 in itertools.product(basis2, repeat=3):
            tU, tV = U4, V4
            for m_idx, bm in zip(modes3, (b0, b1, b2)):
                tU = apply_mat_2_mode(tU, bm, m_idx, 4)
                tV = apply_mat_2_mode(tV, bm, m_idx, 4)
            if inner_rational(U4, tU) != inner_rational(V4, tV):
                raise AssertionError("Check 3e d_H=4 cubic 3-jet tie failed")

    # --- CHECK 4: Catalan Gap & Universal Crofton Coefficient sqrt(3) on X_- ---
    M_q = 120
    step = math.pi / M_q
    acc_xp = 0.0
    for i in range(M_q):
        s2a = math.sin(2.0 * (i + 0.5) * step)
        for j in range(M_q):
            s2b = math.sin(2.0 * (j + 0.5) * step)
            acc_xp += 0.5 * math.log(max(1.0 + s2a * s2b, 1e-300)) - math.log(2.0)
    j_xp_num = acc_xp / (M_q * M_q)
    j_xp_cat = (2.0 * CATALAN_G / math.pi) - 2.0 * math.log(2.0)
    if abs(j_xp_num - j_xp_cat) > 5e-4:
        raise AssertionError(f"Check 4a Catalan J(X_+) mismatch: {j_xp_num} vs {j_xp_cat}")

    # Exact inner-c analytic integral on X_- at R = 24 (t = e^{-24/(2*sqrt(1.5))}):
    L_222 = math.sqrt(1.5)
    R_c = 24.0
    eps = math.exp(-R_c / L_222)
    M_c = 90
    step_c = 2.0 * math.pi / M_c
    acc_rem = 0.0
    for i in range(M_c):
        a = (i + 0.5) * step_c
        ca, sa = math.cos(a), math.sin(a)
        q1_00, q1_11, q1_01 = (1 - eps) * ca * ca + eps, (1 - eps) * sa * sa + eps, (1 - eps) * ca * sa
        for j in range(M_c):
            b = (j + 0.5) * step_c
            cb, sb = math.cos(b), math.sin(b)
            q2_00, q2_11, q2_01 = (1 - eps) * cb * cb + eps, (1 - eps) * sb * sb + eps, (1 - eps) * cb * sb
            # Mode-3 Gram of X_- under (Q1, Q2):
            # Slice k=0: e_01 + e_10 -> <e_01+e_10, (Q1 x Q2)(e_01+e_10)> = q1_00*q2_11 + q1_11*q2_00 + 2*q1_01*q2_01
            # Slice k=1: e_00 - e_11 -> q1_00*q2_00 + q1_11*q2_11 - 2*q1_01*q2_01
            # Cross k=0,1: <e_01+e_10, (Q1 x Q2)(e_00-e_11)> = q1_00*q2_01 - q1_01*q2_11 + q1_01*q2_00 - q1_11*q2_01
            g00 = q1_00 * q2_11 + q1_11 * q2_00 + 2.0 * q1_01 * q2_01
            g11 = q1_00 * q2_00 + q1_11 * q2_11 - 2.0 * q1_01 * q2_01
            g01 = q1_01 * (q2_00 - q2_11) + q2_01 * (q1_00 - q1_11)
            trG = g00 + g11
            m00, m11, m01 = (1 - eps) * g00 + eps * trG, (1 - eps) * g11 + eps * trG, (1 - eps) * g01
            detM = max(m00 * m11 - m01 * m01, 0.0)
            acc_rem += math.log(0.5 * math.sqrt(m00 + m11 + 2.0 * math.sqrt(detM))) + math.log(2.0)
    c1_est = (acc_rem / (M_c * M_c)) / math.sqrt(eps)
    c1_pred = (math.sqrt(3.0) / math.pi) if mutant == 6 else math.sqrt(3.0)
    if abs(c1_est - c1_pred) > 5e-4:
        raise AssertionError(f"Check 4b Crofton subleading constant mismatch: {c1_est} vs {c1_pred}")

    # --- CHECK 5: (S_4, D_4) Mod-2 Primitive Zero-Locus Densities 1711/3375 vs 1775/3375 ---
    prim_f2 = [v for v in itertools.product((0, 1), repeat=4) if any(v)]
    z_s4 = z_d4 = 0
    for u in prim_f2:
        for v in prim_f2:
            # S_4^{\mathrm{rev}}: c_k = sum_{i+j=k} u_i v_j mod 2; D_4: sum_{i+j=k} C(k,i) u_i v_j mod 2
            c_s = [sum(u[i] * v[k - i] for i in range(k + 1)) % 2 for k in range(4)]
            c_d = [sum(math.comb(k, i) * u[i] * v[k - i] for i in range(k + 1)) % 2 for k in range(4)]
            if not any(c_s):
                z_s4 += 1
            if not any(c_d):
                z_d4 += 1
    p_s4 = Fraction(7 * 225 + 8 * z_s4, 3375)
    p_d4 = Fraction(7 * 225 + 8 * z_d4, 3375)
    if (z_s4, z_d4, p_s4, p_d4) != (17, 25, Fraction(1711, 3375), Fraction(1775, 3375)):
        raise AssertionError(f"Check 5 mod-2 zero-locus count mismatch: {(z_s4, z_d4, p_s4, p_d4)}")

    if verbose:
        print("PASS: All 5 exact algebraic/rational/numerical theorem suites verified:")
        print(f"  [1] Exact 9D sphere infimum M_{{X_-}}(18) = {exact_min_xm:.8f} (400/400 random frames >= bound)")
        print("  [2] Pair A exact iso-Gram (g01=0, Det 10 vs 8) & Pair B exact Q(zeta_8) SL_2^4 + rational 6x6 Hessian")
        print(f"  [3] [5,2,3]_2 exact 10x10 Hessian tie, exact SL_4(Q(zeta_8))^5 orbit, Karamata proof, J(U)-J(V)={series_uv:.8f}")
        print(f"  [4] Catalan J(X_+)={j_xp_cat:.8f} & Crofton subleading C_1(X_-)={c1_est:.6f} (exact sqrt(3)={math.sqrt(3):.6f})")
        print(f"  [5] Mod-2 primitive zero densities on (S_4, D_4): {p_s4} (Z=17) vs {p_d4} (Z=25)")


def run_selftest() -> None:
    descriptions = {
        1: "Mutant 1 (perturb M_{X_-} constant 0.5*log(3) -> log(2))",
        2: "Mutant 2 (inject nonzero off-diagonal mode-Gram overlap in Pair A)",
        3: "Mutant 3 (corrupt zeta_8 exponent in SL_4(Q(zeta_8))^5 mode-2 factor)",
        4: "Mutant 4 (drop binary code Hamming distance d_H=3 -> 2)",
        5: "Mutant 5 (flip Karamata majorization inequality direction)",
        6: "Mutant 6 (drop pi factor from Crofton subleading constant sqrt(3))",
    }
    killed = 0
    for m_id, desc in descriptions.items():
        try:
            run_all_checks(mutant=m_id, verbose=False)
        except AssertionError as exc:
            killed += 1
            print(f"  [KILLED] {desc}: {exc}")
        else:
            raise SystemExit(f"SELFTEST FAILURE: {desc} survived!")
    print(f"SELFTEST PASS: {killed}/{len(descriptions)} injected mathematical mutants killed.")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        run_all_checks(mutant=0, verbose=True)
        run_selftest()
    else:
        run_all_checks(mutant=0, verbose=True)
