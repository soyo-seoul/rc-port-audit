# Centered residual certificate

[soyo-seoul](https://github.com/soyo-seoul) · [Scope, experiments and prior work](README.md)

For each network, assume symmetric positive definite grounded conductance with nonpositive off-diagonals, diagonal nonnegative capacitance and distinct aligned ports. Subscripts i and p denote internal and port blocks. Angular frequencies are nonnegative. The port admittance is the Schur complement $Y=G_{pp}+jwC_p+G_{pi}H$ and $Z=Y^{-1}$. We certify the spectral norm of $E=Z_b(Y_a-Y_b)=(Z_b-Z_a)Y_a$. The reference is network a. Differentiating gives $Y'=j(C_p+H^T C_i H)$ with ordinary transpose.

#### Generalized Theorem (Centered Second-Order Resolvent Bound)
Fix any band $[l, r] \subseteq [0, \text{hi}]$, center $w_0 \in [l, r]$, and half-width $h = \max(w_0 - l, r - w_0)$ so $|\delta| = |w - w_0| \le h$.

**Lemma (Exact Centered Remainder & $K_l$-Ostrowski Bound).** For any grounded RC network with real symmetric M-matrix $G$ and diagonal $C \ge 0$, let $A_0 = G_{ii} + jw_0 C_i$, $A = G_{ii} + jw C_i$, and $H(w) = -A^{-1} G_{ip}$. From the exact identity $A^{-1} = A_0^{-1} - j\delta A_0^{-1} C_i A_0^{-1} - \delta^2 A_0^{-1} C_i A^{-1} C_i A_0^{-1}$:
$$Y(w) = Y(w_0) + \delta Y'(w_0) + R(w; w_0), \qquad R(w; w_0) = \delta^2 H(w_0)^T C_i (G_{ii} + jw C_i)^{-1} C_i H(w_0).$$
Define the real symmetric M-matrix $K_l = G_{ii} + \text{diag}(\Delta_{l,k})$ with $0 \le \Delta_{l,k} \le \sqrt{G_{ii,kk}^2 + l^2 C_k^2} - G_{ii,kk}$. For all $w \ge l$, $\mathcal{M}(G_{ii} + jw C_i) \ge K_l \ge G_{ii}$, so by Ostrowski's theorem $|(G_{ii} + jw C_i)^{-1}| \le K_l^{-1}$ entrywise. Thus, for all $w \in [l, r]$,

$$|R(w; w_0)| \le \delta^2 M(w_0,l) \le h^2 M(w_0,l), \qquad M(w_0,l) := |H(w_0)|^T C_i K_l^{-1} C_i |H(w_0)|.$$

These inequalities hold entrywise by the triangle inequality and inverse
comparison above. Write $M_s$ for this nonnegative matrix evaluated on
network $s \in \{a,b\}$ with its own $H$, $C_i$ and $K_l$.
The centered remainder is **$O(h^2)$**. If every interior capacitance is
positive and each $\Delta_{l,k}$ takes its stated upper endpoint, the
smallest diagonal increment grows at least linearly for sufficiently
large $l$, so $\|K_l^{-1}\|_2 = O(1/l)$. The general bound permits zero
capacitances or zero increments and needs no such decay.

**Theorem (Cancellation-Preserving Band Bounds).** Let $E_0 = E(w_0)$, $D_1 = Y_a'(w_0) - Y_b'(w_0)(I + E_0)$, $E_1 = E'(w_0) = Z_b(w_0) D_1$, $L_b = Z_b(w_0) Y_b'(w_0)$, and $\Delta_b(w) = Y_b(w) - Y_b(w_0)$. Left-multiplying by $Y_b(w)$ verifies two exact identities:
$$E(w) - E_0 = Z_b(w)\big[\delta D_1 + R_a - R_b(I + E_0)\big],$$
$$E(w) - (E_0 + \delta E_1) = Z_b(w)\big[R_a - R_b(I + E_0 + \delta E_1) - \delta^2 Y_b'(w_0) E_1\big].$$
All cancellations between $Y_a', Y_b', E_0,$ and $Z_b(w_0)$ occur inside $E_0, D_1, E_1$ *before* taking norms. By convexity of $\|\cdot\|_2$, $\|E_0 + \delta E_1\|_2 \le u_1 := \max(\|E_0 + h E_1\|_2, \|E_0 - h E_1\|_2)$ and $\|I + E_0 + \delta E_1\|_2 \le v_1 := \max(\|I + E_0 + h E_1\|_2, \|I + E_0 - h E_1\|_2)$. With $z = \min(\text{row}(Z_b(0)), 1/(l c_{\min}))$ (ignoring the second term if $l c_{\min} = 0$), and $m_s = \text{row}(M_s(w_0, l))$:
- **Bound A (1st-order):** $\|E(w)\|_2 \le \|E_0\|_2 + z\big(h\|D_1\|_2 + h^2(m_a + m_b \|I+E_0\|_2)\big)$.
- **Bound B (2nd-order, global $z$):** $\|E(w)\|_2 \le u_1 + z h^2\big(m_a + m_b v_1 + \|Y_b'(w_0) E_1\|_2\big)$.
- **Bound C (2nd-order, local Neumann, impedance-scale invariant):** Using $Z_b(w) = (I + Z_b(w_0)\Delta_b(w))^{-1} Z_b(w_0)$, if $\rho := h\|L_b\|_2 + h^2 \min(\|Z_b(w_0)\|_2 m_b, \text{schur}(|Z_b(w_0)| M_b)) < 1$, then
  $$\|E(w)\|_2 \le u_1 + \frac{h^2}{1 - \rho}\Big(\text{schur}(|Z_b(w_0)| M_a) + \min\big(\text{schur}(|Z_b(w_0)| M_b) v_1,\, \text{schur}(|Z_b(w_0)| M_b(|I+E_0| + h|E_1|))\big) + \|L_b E_1\|_2\Big).$$

Take the minimum of the applicable bounds. Here row and col mean maximum absolute row and column sums, and schur means the square root of their product. Absolute values on matrices are entrywise. The remainder majorants are symmetric so their row bounds suffice. For mixed products use both row and column bounds.

The DC comparison follows by applying the same inverse domination to the full nodal matrix and restricting to ports. For the second impedance bound, drive the ports with voltages $x$ and take interior voltages $Hx$. The imaginary part of the resulting complex power $x^*Y_b x$ is at least $w c_{\min}\|x\|^2$, using the smallest direct port capacitance of b. Cauchy-Schwarz gives the reciprocal bound when the denominator is positive. For C, factor the centered inverse and sum the geometric series in the norm of $Z_b(w_0)\Delta_b$. The two estimates on the reduced remainder come from bounding the affine factor in spectral norm or entrywise before taking the Schur bound.

The implementation uses fixed-point enclosures and adaptive bisection. A band count limit may yield INCONCLUSIVE. There is no assumed decay for zero-capacitance nodes or general logarithmic bound on the number of bands.
