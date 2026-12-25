# Continuous-frequency relative error for passive matrix triples

[soyo-seoul](https://github.com/soyo-seoul) · [Research note 3](README.md)

Assume real symmetric positive definite G, symmetric positive semidefinite C, and full-column-rank B, with aligned port coordinates. Write Z = BᵀKB and j² = −1. Norms are spectral unless specified otherwise.

## 1. Exact criterion
Let A(w) = G + jwC and K = A⁻¹. By simultaneous congruence, G = LLᵀ and K = L⁻ᵀ(I + jwM)⁻¹L⁻¹ with M ⪰ 0. For x = KBu, Re u\*Zu = x\*Gx > 0, so Za(w) is invertible at every finite w.

Let D = Zb − Za and E = D Za⁻¹. Then

‖E‖₂ ≤ tol ⇔ D\*D ⪯ tol² Za\*Za.

- The inverse is on the **right**. Using Za⁻¹D gives a different quantity.
- `*` is the conjugate transpose. Z itself is complex *symmetric*, not Hermitian.

## 2. Centered lemma
Take a cell [lo, up] with centre c, δ = w − c, |δ| ≤ h, X = K(c)B and V = CX. The resolvent identity gives, exactly,

Z(w) = Z₀ + δZ₁ + R, with Z₁ = −jBᵀK(c)CK(c)B and R = −δ²VᵀK(w)V.

**Remainder.** In the simultaneous eigenbasis, |1/(1+jwλ)| ≤ √2/(1+wλ), and (G+wC)⁻¹ ⪯ (G+lo·C)⁻¹. With Q = V\*(G+lo·C)⁻¹V, Cauchy–Schwarz gives, for any W,

‖RW‖ ≤ (3/2) δ² √tr(Q) √tr(W\*QW) =: δ² r(W).

Using lo·C, not G alone, keeps this scale-invariant at high frequency.

**Relative error.** Put W = Za₀⁻¹, S = Zb₀W, E₀ = S − I, N = Za₁W, T = Zb₁W − SN and F = Za(w)W − I = δN + RaW. Multiplying out,

E(w) = E₀ + δT + [(Rb − S·Ra)W − δTF](I+F)⁻¹.

The value and slope differences are formed *before* norms are taken, so all zeroth- and first-order cancellation is kept. With f = h‖N‖ + h²ra(W) < 1, the rest is at most

e = (h²(rb(W) + ‖S‖ra(W)) + h‖T‖f)/(1−f) = O(h²).

‖E₀+δT‖ is convex in δ, so its maximum is at a cell end.

**Cell PASS:** ‖E₀ ± hT‖ ≤ tol − e, tested as an exact PSD condition.
**FAIL:** ‖E₀‖ > tol at a rational c, which is an exactly recheckable witness.

## 3. Infinity, including singular C
Let N span ker C and Q complete the basis. Define

- P = N(NᵀGN)⁻¹Nᵀ and Γ = Q(QᵀCQ)⁻¹Qᵀ
- H = (I−GP)B, Σ = G−GPG and D∞ = BᵀPB

Eliminating N gives, with t = 1/w,

Z = D∞ − jtJ(t), J(t) = J₀ + jtJ₁ + O(t²), J₀ = HᵀΓH, J₁ = HᵀΓΣΓH.

Let U = [U₁ U₀] be invertible with U₀ spanning ker D∞a.

- If D∞b U₀ ≠ 0, the relative error is **unbounded**, so FAIL.
- Otherwise set Y(t) = Z·U·diag(I, (j/t)I). This right factor cancels in E, so E = (Yb−Ya)Ya⁻¹.
- Y is regular at t = 0, with Y₀ = [D∞U₁, J₀U₀] and Y₁ = [−jJ₀U₁, jJ₁U₀].
- Ya₀ is always nonsingular. If D∞U₁x + J₀U₀y = 0, multiplying by U₀ᵀ gives QᵀHU₀y = 0. Since NᵀH = 0 and [Q,N] is invertible, HU₀y = 0. Also D∞U₀ = 0 gives NᵀBU₀y = 0. Together BU₀y = 0, so y = 0 and then x = 0.

With V = ΣΓH, gV² = tr VᵀΓV and gH² = tr J₀, the tail remainder is

‖RW‖ ≤ t² gV(gH‖U₁W₁‖ + gV‖U₀W₀‖).

The lemma of section 2 therefore applies on t ∈ [0, τ], and [0, 1/τ] is handled by finite cells.


The reference code handles finite intervals and the reciprocal tail in one breadth-first queue. When the tail cannot yet be certified it subdivides the tail and adds the corresponding finite band. A strict violation at the limiting value implies a violation at finite frequency by continuity. A tie or budget exhaustion can produce INCONCLUSIVE.
