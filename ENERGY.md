# Energy filter rounding analysis

Research draft by soyo-seoul. Gemini Neon High supplied this derivation.
Claude Opus 5.6 Max identified corrections to the faithful summation bound,
a zero-flow inequality and a square-root margin. This version includes those
changes. The proof assumes IEEE binary64 round-to-nearest ties-to-even with
gradual underflow, faithful fsum and sqrt, and exact rational input semantics.
It is an informal analysis. No assertion of formal verification or priority.

### 1. Scaling, Conductance Perturbation, and `_thresholds`
Let $u = 2^{-53}$, $\eta = 2^{-1074}$, $N = n$, $E = |\text{res}|$, with $N + E < 2^{20}$ (else `_scaled_network` returns `(None, None)`). For exact $r = p/q > 0$, $e = \text{bit\_length}(p) - \text{bit\_length}(q)$ satisfies $2^{e-1} < r < 2^{e+1}$. With $\text{high} - \text{low} \le 200$ and $m = \lfloor(\text{low}+\text{high})/2\rfloor$, every resistor has $-100 \le e - m \le 100$, so $r\cdot\text{scale} = r 2^{-m} \in (2^{-101}, 2^{101})$ and leaf float conductances $g_i = \text{fl}(1/(r_i\cdot\text{scale})) \in [2^{-101}, 2^{101}]$ have relative error $\le u$.

Each active edge in `adj` (initial or after contractions) sums a disjoint subset of $k \le E$ original resistors via a binary addition tree of positive floats, staying in $[2^{-101}, 2^{122}]$ (no underflow/overflow) and satisfying
$$(1-u)^E g_e^* \le g_e \le (1+u)^E g_e^*.$$
By Rayleigh monotonicity and degree-$-1$ homogeneity, the exact resistance $R_{pq}$ of the float network satisfies $(1-u)^E R_{pq} \le R_{pq}^{\text{exact}}\cdot\text{scale} \le (1+u)^E R_{pq}$ and $R_{pq} \in (2^{-122}, 2^{121})$ (path length $< N$, cut conductance $< 2^{122}$).

In `_thresholds`, $t = (1-\text{limit})\cdot\text{ohms}\cdot\text{scale} \in (0, 2^{121})$ and $\text{slop} = (E+4)2^{-51} = 4(E+4)u < 2^{-30}$ satisfy $1+\text{slop} > (1-u)^{-E}$ and $1-\text{slop} < (1+u)^{-E}$ since $Eu < 2^{-33}$. Correctly rounded `float(Fraction)` plus outward `nextafter` gives $\text{accept} > t(1+\text{slop})$ and $\text{reject} < t(1-\text{slop})$, including extreme $\text{limit}\to 1$ where underflow to $0.0$ yields $\text{accept}=\eta > t(1+\text{slop})$ and $\text{reject}=0.0 < t(1-\text{slop})$.

---

### 2. Variational Enclosure and Bounds in `_enclose`
For the active float-network Laplacian $L$, $b = e_p - e_q$, exact solution $x^* = L^+ b$, and **any** finite $x$:
$$R_{pq} = \text{middle}^* + \text{gap}^*, \quad \text{middle}^* = 2(x_p - x_q) - x^\top L x, \quad \text{gap}^* = (x^*-x)^\top L(x^*-x) = (r^*)^\top L^+ r^* \ge 0,$$
where $r^* = b - Lx$. By Thomson's principle on the spanning tree $T$ rooted at `ground` (always active since `ports[0]` is protected), $\text{gap}^* \le \sum_{(v,p,g)\in T} (f^T_v)^2/g$ with $|f^T_v| \le \sum_{w\in\text{sub}(v)} |r^*_w|$.

**Finiteness / overflow gate:** Passing `middle + error + gap < 2**400` forces all operands to be finite and non-`NaN`:
- Every active node has degree $\ge 1$ (connected graph, $\ge 2$ protected ports), so any non-finite $x_v$ makes some $t_e d_e \in \{+\infty,\text{NaN}\}$, hence $\text{energy},\text{error}\in\{+\infty,\text{NaN}\}$ and `middle + error` $\in\{+\infty,\text{NaN}\}$.
- `middle = fl(2*drop - energy)` can overflow to $-\infty$ *only* when $\text{drop} < 0$ and $\text{fl}(2|\text{drop}| + \text{energy}) = +\infty$ (identical bit threshold by IEEE symmetry), forcing $\text{error}=+\infty$ and $\text{middle}+\text{error}=\text{NaN}$. Thus $-\infty < 2^{400}$ is impossible.
- Finite $\text{energy} < 2^{1024}$ and $g_e < 2^{122}$ give $|t_e| < \sqrt{2^{122}\cdot 2^{1024}} = 2^{573}$, so $|r[v]|, \text{size}[v] < 2^{594}$ never overflow.

**Energy & `middle` bounds:** Since float addition/subtraction has no underflow error:
- $d_e = \text{fl}(x_u - x_v) = d_e^*(1+\delta_{1,e})$, $|\delta_{1,e}| \le u$.
- $t_e = \text{fl}(g_e d_e) = t_e^*(1+\delta_{1,e})(1+\delta_{2,e}) + \epsilon_{2,e}$ ($|\epsilon_{2,e}|\le 0.5\eta$), so $|t_e - t_e^*| < 2.001u|t_e| + 0.501\eta$.
- For $w_e = \text{fl}(t_e d_e)$, $\epsilon_{2,e}\neq 0$ occurs only if $|g_e d_e| < 2^{-1022}$; since $g_e \ge 2^{-101}$, $|d_e| < 2^{-921}$, so $|\epsilon_{2,e} d_e| < 2^{-1996}$. Thus $|w_e - w_e^*| < 4.001u w_e^* + 0.501\eta$.
- Faithful `fsum` yields $|\text{energy} - \text{energy}^*| < 6.01u\cdot\text{energy} + 2^{-1054}$, hence $|\text{middle} - \text{middle}^*| < 7.02u(2|\text{drop}| + \text{energy}) + 2^{-1054}$.
- With `_EPS` $= 16u$, `_TINY` $= 2^{-400}$: $\text{error} > 15.99u(2|\text{drop}|+\text{energy}) + 0.99\cdot 2^{-400}$. Accounting for outer rounding $u(|\text{middle}|+\text{error})$ (once in `low`, twice in `high`):
$$\text{low} \le \text{middle}^* - 7.96u(2|\text{drop}|+\text{energy}) - 0.98\cdot 2^{-400},$$
$$\text{high} \ge \text{middle}^* + 6.95u(2|\text{drop}|+\text{energy}) + 0.97\cdot 2^{-400} + (1-u)\text{gap}.$$

**Residual, `flow`, & `gap` bounds:** At active vertex $w$ of degree $k < N$, Higham's summation bound plus $t_e$ error gives $|r[w]-r^*[w]| < (k+2.01)u\cdot\text{size}[w] + k\eta$ (using $\text{size}[w] \ge (1-u)^k M_w^*$). Since $\text{slops}[w] = (2k+16)u$ and $|r[w]| \le 1.001\,\text{size}[w]$, $\text{flow}[w] \ge |r^*[w]|$ and $\text{flow}[w] \ge 2^{-400}$. Prim's `_tree` is root-first, so `reversed(tree)` is post-order; `flow[ground]` is never read. Every tree edge has $f \ge (1-u)^{N-1}|f^T_v|$ and $f \ge 2^{-400}$, ensuring $f^2 \ge 2^{-800}$ and $f^2/g \ge 2^{-922} \gg 2^{-1022}$ (**no underflow**). Accumulating $<N$ positive terms and multiplying by `_UP` $= 1+2^{-30}$ ($3Nu < 3\cdot 2^{-33}$) gives $\text{gap} > (1+2^{-31})\text{gap}^*$ and $\text{gap} \ge 2^{-922}$.

**Derived global bounds:** Since $2|\text{drop}^*| + \text{gap}^* \ge 2\text{drop}^* - \text{energy}^* + \text{gap}^* = R_{pq}$:
1. $\text{low} \le (1 - 7.95u)R_{pq}$ and $\text{high} \ge (1 + 6.94u)R_{pq}$.
2. $2^{400} > \text{high} > (1-u)\text{gap} - \text{gap}^* > 2^{-32}\text{gap} \implies \text{gap},\,\text{gap}^* < 2^{432}$.
3. By $L$-triangle inequality, $\|x\|_L \le \sqrt{R_{pq}} + \sqrt{\text{gap}^*} < 2^{217}$, so every active edge $(a,b)$ satisfies $|x_a - x_b| < \sqrt{2^{434}/2^{-101}} = 2^{267.5}$.
4. `fuzz` $= \text{fl}(\sqrt{\text{gap}}\cdot\text{\_UP}) \in [2^{-461}, 2^{217})$ satisfies $\text{fuzz} \ge (1+2^{-32})\sqrt{\text{gap}^*} + 2^{-496}$.

---

### 3. Exact Branches in `_decide`
Shorting active edge $(a,b)$ gives exact Sherman–Morrison drop $R'_{pq} = R_{pq} - D^*$ where $D^* = K_{ab}(x^*_a - x^*_b)^2$, $K_{ab} = 1/R_{ab}$. By $L$-Cauchy–Schwarz with $z^* = L^+(e_a-e_b)$,
$$\left|\sqrt{K_{ab}}(x^*_a - x^*_b) - \sqrt{K_{ab}}(x_a - x_b)\right| \le \sqrt{\text{gap}^*}.$$
Let $A = \sqrt{K_{ab}}|x_a - x_b|$ and $B = \sqrt{\text{gap}^*}$.

- **Conductance bounds:** $g_{ab} \le K_{ab} \le g_{ab} + S_a^* S_b^*/(S_a^* + S_b^*)$ (deleting all other edges; shorting $V\setminus\{a,b\}$). Nonzero $s_a, s_b \in [2^{-101}, 2^{122}]$ give $s_a s_b/(s_a+s_b) \ge 2^{-325}$ (no underflow/overflow) and $k_{\text{high}} \ge (1-u)^{N+4}K_{ab}$. Under `refine=True`, $\text{low} > 0$ implies $\text{high} \in (2^{-122}, 2^{400})$, so `_DOWN / high` $< K_{ab}$ (no underflow) and `_UP / low` $> K_{ab}$ (`+inf` is harmless in `min`; `OverflowError` falls back via `_FAILURES`). Thus $\text{root\_low} < (1-2^{-31})\sqrt{K_{ab}}$ and $\text{root\_high} > (1+2^{-31})\sqrt{K_{ab}}$, both in $[2^{-51}, 2^{62}]$, so $d\cdot\text{root\_high} < 2^{330}$ and $\text{least}^2, \text{most}^2 < 2^{662}$ (no overflow).
- **Reject branch (`return False`):** `least > 2**-500` ensures $d\cdot\text{root\_low} > 2^{-500}$ (no underflow), $\text{least}^2 > 2^{-1000}$, and $D = \text{fl}(\text{fl}(\text{least}^2)\cdot\text{\_DOWN}) > 2^{-1001}$ (no underflow). Subtraction has pure relative error even under cancellation, so $\text{least} \le (1+u)((1-2^{-32})A - (1+2^{-32})B) < (1-2^{-33})(A-B)$ and $D < (1-2^{-30})D^*$. Because $\text{high} \ge (1+6.94u)R_{pq}$ and $R_{pq} \ge R'_{pq}$,
  $$\text{fl}(\text{high} - D) \ge (1-u)(R'_{pq} + 6.94u R_{pq}) > R'_{pq}$$
  (holding even when $D^* \ll u R'_{pq}$). Hence $\text{fl}(\text{high} - D) < \text{reject} \implies R^{\text{exact}\prime}_{pq} < (1-\text{limit})\cdot\text{before}[p,q]$.
- **Accept branch (`return True`):** $\text{fl}(d\cdot\text{root\_high}) \ge (1+2^{-32})A - 0.5\eta$; the $+2^{-496}$ margin in `fuzz` absorbs $-0.5\eta$, yielding $\text{most} > (1+2^{-33})(A+B)$ and $\text{most} > 2^{-463}$ ($\text{most}^2 > 2^{-926}$, no underflow), so $M = \text{fl}(\text{fl}(\text{most}^2)\cdot\text{\_UP}) > D^*$. Since $\text{accept} > 0$, $\text{fl}(\text{low} - M) > \text{accept}$ requires $\text{low} - M > 0$; using $\text{low} \le (1-7.95u)R_{pq}$ gives
  $$\text{fl}(\text{low} - M) \le (1+u)(R'_{pq} - 7.95u R_{pq}) < R'_{pq},$$
  hence $R^{\text{exact}\prime}_{pq} > (1-\text{limit})\cdot\text{before}[p,q]$ for all port pairs.

---

### 4. Required reducer invariants
Not verifiable from this snippet alone (depend on `.reducer`):
1. `_edges` returns strictly loopless edges ($u \neq v$, indices in $0..n-1$) with exact positive `Fraction` resistances; `_node` validates port indices in $0..n-1$.
2. `_number` returns an exact `Fraction` (or `int`), not `float`, so `1 - limit` is exact.
3. `_require_connected` verifies connectivity; `_port_resistances` returns exact `Fraction` resistances for a non-empty set of distinct port pairs ($p \neq q$).
4. `reduce_dc` matches `reduce_certified` on input validation, stable resistor sort order on ties, `keep`/`drop` contraction, acceptance inequality `before[k] - now[k] <= limit * before[k]`, and output relabeling/schema.



5. The filter supplies len(res) to _thresholds and checks the exact budget
   is at least zero and strictly below one. It resets net to None after
   every accepted contraction, then rebuilds from the updated adjacency
   when needed. Parallel conductances are accumulated symmetrically.

## Caller and cross-check

Claude Opus 5.6 High separately reviewed the enclosure and decision branches
and supplied the adversarial tests in test_energy_bounds.py. Its caller
conditions were checked against filter_opus.py. The initial adjacency comes
from a connected positive resistor graph. Each active edge still joins the
current labels of at least one original edge. The outer loop skips equal
labels and never shorts two protected ports. On acceptance it drops one
vertex and rewires both directions, adding only positive conductances.
On rejection the graph is unchanged. The exception handler passes arithmetic
failures to the same exact comparison used for undecided candidates.
Section 1 accounts for the count bound, including additions after rewiring.
This analysis assumes the runtime and built-in arithmetic described above.
It is not a machine-checked proof.
