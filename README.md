# Large-Scale Asymptotics of the Real Kempf--Ness Tensor Potential: Horospherical Limits, Spherical Log-Moments, and Crofton Residuals

Companion verification archive for:

> **Justin Bronder**, *Large-Scale Asymptotics of the Real Kempf--Ness Tensor Potential: Horospherical Limits, Spherical Log-Moments, and Crofton Residuals* (December 22, 2026).

---

## Main Results

For a nonzero real tensor $T \in \bigotimes_{r=1}^d \mathbb{R}^{n_r}$ ($d \ge 3$, $n_r \ge 2$), consider the logarithmic positive-definite quadratic functional $\Phi_T(P_1,\dots,P_d) = \frac{1}{2}\log\langle T, (P_1\otimes\cdots\otimes P_d)T\rangle$ on the unit-determinant product symmetric space $\mathcal{M} = \prod_{r=1}^d \mathrm{SPD}_{n_r}^{(1)}$ under $\mathcal{G} = \prod_{r=1}^d \mathrm{SL}_{n_r}(\mathbb{R})$. We establish the constant and exponentially decaying subleading asymptotics of $\Phi_T$ as $R = d_{\mathcal{M}}(I,P) \to \infty$ under spherical minimization $M_T(R) = \inf_{d_{\mathcal{M}}(I,P)=R}\Phi_T(P)$ and Haar-averaged rank-one geodesic rays $A_T(R) = \mathbb{E}_u[\Phi_T(P_u(R))]$:

1. **Exact finite-$R$ spherical minimum & doubled collapse (Proposition 2.1):** On $(\mathrm{SPD}_2^{(1)})^3$, $M_{X_+}(R) \equiv \log 2$ whereas $M_{X_-}(R) = \frac{1}{2}\log(3e^{R/\sqrt{6}} + e^{-3R/\sqrt{6}}) = \frac{R}{2\sqrt{6}} + \frac{1}{2}\log 3 + O(e^{-4R/\sqrt{6}})$ for every $R \ge 0$ ($X_\pm = W \pm e_{111}$). Doubling to $T_\pm = X_\pm \oplus X_\pm \in (\mathbb{R}^4)^{\otimes 3}$ places $T_+$ and $T_-$ in the same complex $\mathrm{SL}_4(\mathbb{C})^3$ orbit and collapses $M_{T_+}(R) = M_{T_-}(R) = \frac{1}{2}\log 8$.
2. **Null-cone horospherical asymptotics & Levi Hessian spectra (Theorem 3.1):** On the nonzero real null cone, the top weight projection $T_0$ along the unique steepest-descent direction $\xi^* \in \partial_\infty\mathcal{M}$ (slope $-M(T) < 0$) is $L^\perp$-semistable over $\mathbb{R}$, yielding $M_T(R) = -M(T)R + \rho(T) + o(1)$ with $\rho(T) = \frac{1}{2}\log\mathrm{cap}_{L^\perp}(T_0) > -\infty$ and zero $\log R$ drift. The Levi Hessian spectrum $\sigma(T)$ at a minimal closed-orbit representative separates $T^\pm = e_0\otimes X_\pm \in (\mathbb{R}^2)^{\otimes 4}$ inside a single complex $\mathrm{SL}_2(\mathbb{C})^4$ orbit ($\{0,0,\frac{1}{4},\frac{1}{4},\frac{1}{4},\frac{3}{4}\}$ vs. $\{\frac{1}{4}\}^{\times 6}$).
3. **Code $m$-jet ties & analytic Karamata separation in one complex $\mathrm{SL}_4(\mathbb{C})^5$ orbit (Proposition 4.2, Theorem 4.3, Corollary 4.4):** Sign twists on balanced binary codes of minimum Hamming distance $d_{\mathrm{H}} \ge m + 1$ share identical covariant Taylor jets of $\Phi_T$ up to order $m$ at $I$. For the $[5,2,3]_2$ code pair $(U, V) \in (\mathbb{R}^2)^{\otimes 5}$ and doubled pair $(U_2, V_2) = (U\oplus U, V\oplus V) \in (\mathbb{R}^4)^{\otimes 5}$, $U_2$ and $V_2$ lie in the same $\mathrm{SL}_4(\mathbb{C})^5$ orbit over $\mathbb{Q}(\zeta_8)$ and share mode Grams $2I_4$, capacity $8$, $M_T(R) \equiv \frac{1}{2}\log 8$, and identical $45\times 45$ Riemannian Hessians at $I$, while Karamata $4$-point majorization proves $\mathcal{J}_{\mathrm{bal}}(U^{\oplus k}) < \mathcal{J}_{\mathrm{bal}}(V^{\oplus k})$ analytically for every $k \ge 1$ (with $\mathcal{J}(V) = \frac{4G}{\pi} - 4\log 2$ and $\mathcal{J}(U) - \mathcal{J}(V) = -\frac{1}{4}\sum_{q=1}^\infty m_q^2/q \approx -0.05419052$, and null-cone extension $\mathcal{J}_{\mathrm{horo}}$).
4. **Universal next-order real Crofton hypersurface law (Theorem 5.1 & Remark 5.2):** For every nonzero real tensor $T$, $\mathrm{codim}_{\mathcal{S}}\,\mathrm{Sing}(Z_{\mathbb{R}}(T)) \ge 2$ and
   $$A_T(R) = \frac{L}{2}R + \mathcal{J}(T) + \pi\,\frac{\mathcal{H}^{N-1}(Z_{\mathbb{R}}(T))}{\mathrm{Vol}(\mathcal{S})}\,e^{-R/(2L)} + o\bigl(e^{-R/(2L)}\bigr)$$
   (equaling $\sqrt{3}\,e^{-R/(2L)}$ on $X_-$). Truncated polynomial multiplication $S_d$ and divided-power multiplication $D_d$ lie in the same real $\mathrm{SL}_d(\mathbb{R})^3$ orbit (so all real $\mathcal{G}$-invariants tie), whereas modulo $2$ at $d = 4$ their non-isomorphic $\mathbb{F}_2$-algebras have primitive zero-locus densities $\frac{1711}{3375}$ vs. $\frac{1775}{3375} = \frac{71}{135}$.

---

## Directory Layout

- `paper/` — Authoritative LaTeX manuscript (`tensor_spd_asymptotics.tex` and compiled `.pdf`).
- `verifiers/verify_tensor_spd_asymptotics.py` — Zero-dependency standard-library Python 3.10+ (`python -I -B -S`) exact rational, symbolic $\mathbb{Q}(\zeta_8)$, and numerical verifier, including a 6-mutant self-test (`--selftest`).
- `SHA256SUMS` — Byte-exact SHA-256 checksums of tracked files.

---

## Quick Reproduction

```powershell
python -I -B -S verifiers/verify_tensor_spd_asymptotics.py
python -I -B -S verifiers/verify_tensor_spd_asymptotics.py --selftest
```

## License

Apache License 2.0 (`LICENSE`).
