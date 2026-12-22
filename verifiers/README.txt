Ancillary Verification Suite — Large-Scale Asymptotics of the Real Kempf-Ness Tensor Potential
==============================================================================================

Requirements
------------
- Python 3.10 or newer (standard library only: `fractions`, `itertools`, `math`, `random`, `sys`; zero third-party packages).

Commands
--------
Run from the repository/package root (or with `anc/` in place of `verifiers/` in the arXiv/Hexagon bundle):

  python -I -B -S verifiers/verify_tensor_spd_asymptotics.py
  python -I -B -S verifiers/verify_tensor_spd_asymptotics.py --selftest

What Is Verified
----------------
1. Exact finite-R spherical minimum on (SPD_2^(1))^3 for X_- = W - e_111:
   M_{X_-}(R) = (1/2) log(3 exp(R/sqrt(6)) + exp(-3R/sqrt(6))), cross-checked against 400 random 9D sphere points.
2. Null-cone horospherical invariants (Theorem 3.1):
   - Pair A: exact rational mode-Gram equality (diag(7,0), diag(5,2)^3, zero off-diagonals) and Cayley hyperdeterminants 10 vs. 8.
   - Pair B: exact symbolic Q(zeta_8) orbit equivalence in SL_2(C)^4 and exact rational 6x6 Riemannian Hessian spectra.
3. [5,2,3]_2 binary-code pair (U, V) and doubled pair (U_2, V_2) in (R^4)^5 (Theorem 4.2 & Proposition 4.1):
   - Exact rational 10x10 Riemannian Hessian tie and d_H = 4 cubic 3-jet tie.
   - Exact symbolic Q(zeta_8) orbit equivalence in SL_4(C)^5 (det G_r = 1, exact zero remainder).
   - Analytic Karamata 4-point majorization inequality and closed-form rational-(1/pi) moment series for J(U) - J(V).
4. Universal real Crofton subleading law (Theorem 5.1):
   - Catalan constant evaluation J(X_+) = 2G/pi - 2 log 2 and Crofton subleading coefficient sqrt(3) on X_-.
5. Mod-2 primitive zero-locus densities on (S_4, D_4): exact exhaustive count 1711/3375 (Z=17) vs. 1775/3375 (Z=25).
6. `--selftest`: injects 6 distinct mathematical falsehood mutants and verifies all 6 exit nonzero.
