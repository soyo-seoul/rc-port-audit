# Projection benchmark derivation

[soyo-seoul](https://github.com/soyo-seoul) · [Research note 3](README.md)

## What is checked

- **Za:** the exact rational SPEF tree, with R in ohms and C in farads.
- **Zb:** the exact Galerkin projection onto the range of the stored binary64 `V`, with every entry of `V` read as an exact dyadic number. `V` comes from the basis function in ae_reviewed.py. A change of basis does not alter Zb.
- **Not checked:**
  - the rounded matrices `V.T@G@V`, `V.T@C@V` and `V.T@B`
  - the ideal infinite-precision Krylov space

## Proof

**1. Tree coordinates.** Label each edge by its child node.
- Set z_e = (x_e − x_parent)/√R_e. Then xᵀGx = ‖z‖², so G becomes exactly I.
- With s = ω/ω_max, A = I + jsM. Here M_ef = √(R_e R_f)·ω_max·(capacitance below the deeper edge) if one edge is an ancestor of the other or they are equal, and 0 otherwise.
- The port matrix is b_ek = √R_e when edge e lies on the path from port k to ground.
- This is an exact O(n) sparse factorization of G. Subtree capacitances are summed as Fractions, and each entry of M and b is then rounded with a relative bound.
- M is stored dense because n ≤ 206.

**2. Inverse bounds.** The Hermitian part of A is I, so K = A⁻¹ satisfies ‖K‖ ≤ 1 for all real s.
- Let K_b = U(UᵀAU)⁻¹Uᵀ and y = K_b f. Then ‖y‖² = Re y\*f, so ‖K_b f‖ ≤ ‖Uᵀf‖/σ_min(U).
- Hence a computed residual directly bounds the solution error, with no condition number. The eigendecompositions only supply guesses.

**3. Residual identity.** For any X and ρ = B − AX, Z = BᵀX + Xᵀρ + ρᵀKρ. For the Galerkin X_b, X_bᵀρ = 0 and Kρ = X − X_b. Therefore Zb − Za = −ρᵀKρ = ρᵀ(X_b − X), which is the form the code uses.

**4. Cell bound.** Fix a centre, let δ be the offset, and let W be any float matrix (here ≈ Za⁻¹). Define P = MX, P_b = MX_b and:

- E₀ = (Zb₀ − Za₀)W, F₀ = Za₀W − I
- N = −jPᵀXW, T₀ = −j(P_bᵀX_bW − PᵀXW), T = T₀ − E₀N

The resolvent identity gives ZaW = I + F, where F = F₀ + δN + δ²R_a and ‖R_a‖ ≤ r_a = ‖P‖‖PW‖. It also gives (Zb − Za)W = E₀ + δT₀ + δ²Q, where ‖Q‖ ≤ q_b + r_a and q_b = ‖P_b‖‖P_bW‖. Since E = (Zb − Za)W(I + F)⁻¹,

E − E₀ − δT = [δ²(Q − E₀R_a) − E₀F₀ − δTF](I + F)⁻¹.

With f = ‖F₀‖ + h‖N‖ + h²r_a < 1, every |δ| ≤ h satisfies

‖E‖ ≤ ‖E₀‖ + h‖T‖ + [h²(q_b + r_a + ‖E₀‖r_a) + ‖E₀‖‖F₀‖ + h‖T‖f]/(1 − f).

f < 1 also proves that W and Za are invertible. The bound increases with h, so one evaluation certifies a whole interval.

**5. Verdicts.**
- **PASS:** closed intervals, rounded inward, cover all of [0, 1], each with a bound below 1/10.
- **FAIL:** at an exact rational ω, ‖E‖ ≥ ‖E₀‖/(1 + ‖F₀‖) > 1/10, using a verified test vector.
- **INCONCLUSIVE:** everything else.

**6. Rounding.** Each ball radius bounds the spectral norm of the error. Products use the standard inner-product bound with an inflated constant, plus propagated radii. Upper spectral norms come from the verified residual HQ − QΛ and the defect Q\*Q − I.

## Limitations

- Rigor assumes IEEE binary64 round-to-nearest and conventional BLAS products (any summation order, FMA allowed). Strassen-type or faulty BLAS is not covered. This is not a formal proof of the software stack.
- Very small port-to-port resistances make W large and inflate the radii. That can only cause INCONCLUSIVE, not a false verdict.
- A supremum equal or very close to 1/10 may exhaust the budget.
- `upper=1/10` is the certified band bound. `max_center` covers the sampled centres only.

The implementation uses an energy transform from the tree, then dense linear algebra. The recorded centre estimate is a rounded diagnostic. Only the threshold verdict is used.
