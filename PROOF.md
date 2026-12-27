# Rigorous Proof of the Upper Bound C_LO <= (9/10 - 3210/10^9) * (4*pi/3)^(1/3) < 1.450787584121

## 1. Theorem Statement and Scope

**Theorem 1 (Lieb-Oxford Constant Upper Bound).** Let $C_{\mathrm{LO}}$ denote the sharp Lieb-Oxford constant (Open Quantum Problem M19, cataloged as `C_116a` in `teorth/optimizationproblems`), defined as the smallest constant $C > 0$ such that for every $N$-electron antisymmetric wavefunction $\Psi$ in three dimensions with single-particle density $\rho_\Psi$,

$$E_{\mathrm{xc}}[\Psi] \ge -C \int_{\mathbb{R}^3} \rho_\Psi(x)^{4/3}\,dx.$$

Building on the classical Lieb-Oxford / Palsson / Lewin-Lieb-Seiringer reduction (`(P1)-(P4)` below) and the local-density decomposition framework of Li-Kolli-Detochenko-Green87945-Butcher, we establish the rigorously certified, zero-float upper bound

$$C_{\mathrm{LO}} \le \left(\frac{9}{10} - \delta\right)\left(\frac{4\pi}{3}\right)^{1/3} < \frac{1450787584121}{10^{12}} = 1.450787584121, \qquad \delta = \frac{3210}{10^9} = 3.210 \times 10^{-6}.$$

This improves the previous best published upper bound (`[But2026]`, $\delta = 3.147 \times 10^{-6}$, $C_{\mathrm{LO}} < 1.450787685677$) by $\Delta\delta = +6.3 \times 10^{-8}$ (a factor of $3.00\times$ the preceding improvement) and replaces floating-point verification with two independent, 100% zero-float, pure Python 3 standard-library outward-rounded integer verifiers (`verify_c116a_v1.py` and `verify_c116a_v2.py`).

### Reduction Scope (Palsson Conditions `(P1)-(P4)`)

Following Lieb (1979), Lieb-Oxford (1981), Lewin-Lieb-Seiringer (2022), and Palsson (2025), any bound of the form $C_{\mathrm{LO}} \le (9/10 - \delta)(4\pi/3)^{1/3}$ follows from proving that for every finite point configuration $\{x_1, \dots, x_N\} \subset \mathbb{R}^3$ and every nonnegative measurable background density $\rho \in L^1(\mathbb{R}^3) \cap L^{4/3}(\mathbb{R}^3)$ satisfying the standard unit-ball charge-neutrality and local-electrostatic conditions `(P1)-(P4)`, the averaged local energy excess around each particle satisfies $\Phi \ge \delta$. Specifically, rescaling around a particle $x_i$ so that $\rho(x_i) = 1$ (equivalently Wigner-Seitz radius $s = (3/(4\pi))^{1/3}$), the proof bounds four interacting contributions:
- `(P1)` The electrostatic screening deficit of a neutral smeared ball around $x_i$;
- `(P2)` Two-scale variance repulsion between overlapping screening balls (Lemma 1);
- `(P3)` Positive pair-weight allocation across radial distance shells $\rho_m$ and local density cutoffs $v_{c,k}$ (Lemmas 2-4);
- `(P4)` Rogers simplex sphere-packing energy with radial shell-cap weighting (Lemma 5) and azimuthal spherical-cap overlap control (Lemma 6), split into bounded densities $z \le Z_0 = 5$ (Section 5) and unbounded density spikes $z > Z_0$ (Section 6).

---

## 2. First-Principles Exact Enclosure of the Rogers Simplex Constant

Let $\varkappa = 6\sqrt{2}\left(\frac{\pi}{3} - \arctan\sqrt{2}\right) = 0.7796355700442505\dots$ be Rogers' 1958 regular-simplex packing density in $\mathbb{R}^3$. Because $\tan(\pi/4) = 1$, the tangent subtraction identity gives

$$\arctan(\sqrt{2}) - \frac{\pi}{4} = \arctan\left(\frac{\sqrt{2}-1}{\sqrt{2}+1}\right) = \arctan(3 - 2\sqrt{2}),$$

whence

$$\varkappa = 6\sqrt{2}\left(\frac{\pi}{12} - \arctan(3 - 2\sqrt{2})\right).$$

Here $t = 3 - 2\sqrt{2} \in (0.1715, 0.1716) \subset (0, 1/5)$. Both verifiers compute rigorous integer enclosures $[\pi_{\mathrm{lo}}, \pi_{\mathrm{hi}}]$ and $[\sqrt{2}_{\mathrm{lo}}, \sqrt{2}_{\mathrm{hi}}]$ (V1 via Machin's 2-term formula and Newton `isqrt` at $2^{128}$; V2 via Stormer-Gauss's 3-term formula and binary-search `isqrt` at $10^{38}$), form $t_{\mathrm{lo}} = 3 - 2\sqrt{2}_{\mathrm{hi}} > 0$, evaluate an even number of terms of the alternating Taylor series for $\arctan(t_{\mathrm{lo}})$ to obtain a strict lower bound $\mathrm{atan}_{\mathrm{lo}} \le \arctan(3 - 2\sqrt{2})$, and verify strictly in exact integer arithmetic that

$$\varkappa \le 6\sqrt{2}_{\mathrm{hi}}\left(\frac{\pi_{\mathrm{hi}}}{12} - \mathrm{atan}_{\mathrm{lo}}\right) < \kappa_{\mathrm{cert}} = \frac{7796356}{10000000} = 0.7796356.$$

This sharpens `[But2026]`'s $\kappa = 0.77964$ and eliminates any unverified floating-point constant.

---

## 3. Generalized Two-Scale Variance Lemma (N = 32, tau = 1507/2500)

**Lemma 1 (Generalized N-Bin Two-Scale Variance Inequality).** Let $B_*(t) = \frac{3}{10}\left(\frac{t^3}{3} - \frac{t^7}{7}\right)$ be the pair-budget primitive. In the two-scale variance comparison, partition $[0, 1]$ into $N = 32$ uniform bins $I_i = [i/32, (i+1)/32]$ ($0 \le i < 32$) and assign exact rational weights $(e_{i,j}, l_{i,j}) \in (0, 1/2] \times [0, \infty)$ for every pair $0 \le i \le j < 32$ (stored as integer numerators over scale $100000$ in `c116a_certificate.json`). If:
1. *(Pointwise kernel domination)* For every distinct pair $(e, l)$ in the upper-triangular table, the three polynomials
   $$p_0(x) = (1 - e + 2l + lx)(1 - x)^2 + e x^2, \qquad p_1(x) = p_0(x) - \tfrac{1}{2}x^2, \qquad p_2(x) = l x^3$$
   satisfy $p_0(x) \ge 0$, $p_2(x) \ge 0$, and either $p_1(x) \ge 0$ or $p_1(x)^2 \le p_0(x) p_2(x)$ for all $x \in [0, 1]$;
2. *(Integrated piece positivity)* For the threshold $\tau = \frac{1507}{2500} = 0.6028$, let $F(x^3) = \frac{3}{2}x - \frac{1}{2}x^3$, $g = 1 - F$, $M(x^3) = \frac{9}{8}x^4 - \frac{1}{4}x^6$, $N(x^3) = x^3 - M(x^3)$, and define the piecewise cumulative variance primitive $S_i(x) = U_i(x) + \frac{3}{4}x^5 L_i(x)$ on each bin $I_i$, together with the continuous target profile $V_\tau(x)$ (`low` for $x \le \tau$, `high` for $x \ge \tau$, verified continuous at $x = \tau$). On every piece $[a, b] \subset I_i$ (split at $\tau$), $P(x) = V_\tau(x) - S_i(x) > 0$ on $(a, b]$ (with exact degree-6 zero $P(x) = x^6 \tilde{P}(x)$, $\tilde{P} > 0$ on $[0, 1/32]$).

Then the two-scale variance inequality holds with threshold $\tau = 1507/2500$, increasing the available pair-weight budget from $B_*(3/5) = 0.02040027\dots$ to

$$B_*\left(\frac{1507}{2500}\right) = 0.02066434\dots \quad (+1.294\% \text{ additional pair budget}).$$

**Exact Verification.** V1 verifies all 101 unique $(e, l)$ pointwise inequalities and all 33 bin pieces via exact `fractions.Fraction` binomial Bernstein expansion with recursive midpoint subdivision. V2 independently clears denominators to pure integers and verifies all 101 pointwise triples and all 33 pieces via pure-integer de Casteljau midpoint subdivision (without importing `fractions`).

---

## 4. Exact Pair-Weight Budget and Rogers Radial-Cap Deficit

**Lemma 3 (Pair Budget).** With 17 radial distances $\rho_0 = 27/25 = 1.08 < \dots < \rho_{16} = 3$, 8 cutoff thresholds $v_c \in \{0, 1/5, 2/5, 3/5, 19/25, 23/25, 117/100, 9\}$, and 68 nonnegative integer shares summing to $10000$, define exact rational coefficients

$$\bar{c}_{m,k} = \frac{\mathrm{share}_{m,k}}{10000} \frac{B_*(\tau)}{\rho_m^2}, \qquad \mathrm{coef}_{m,k} = \frac{2}{3}\frac{\bar{c}_{m,k}}{\rho_m^2}.$$

Both verifiers check in exact rational arithmetic that the total weight equals $B_*(\tau)$ and the short-range sub-sum over $\rho_m < 6/5$ satisfies

$$\sum_{\rho_m < 6/5} \sum_k \frac{3}{2}\,\mathrm{coef}_{m,k}\,\rho_m^4 \le B_*\left(\frac{27}{50}\right).$$

**Lemma 5 (Rogers Radial-Cap Deficit).** For packing radius $r_p$ with $r_s r_p > r_{\mathrm{cut}} = 27/25$ (where $r_s = 1224744872/10^9 > \sqrt{3/2}$ is checked via $2 r_s^2 > 3$) and inner/outer shell weights $m_{\mathrm{in}} \ge m_{\mathrm{out}}$, the Voronoi-simplex shell deficit at normalized radius $T = r_{\mathrm{cut}} / r_p$ is monotonically decreasing in $T$, so $H(T) \le H(T_0)$ for $T_0 = \lfloor 1000\, r_{\mathrm{cut}} / r_p \rfloor / 1000$. Because the integrand $1 - \left(\frac{6 T_0^2}{6 + 2a^2 + b^2}\right)^{3/2}$ on the triangle $0 \le b \le a \le 1$ is non-decreasing in $(a, b)$, the right-endpoint Riemann sum on an $n \times n$ grid with floor integer square root yields a rigorous rational upper bound $H_{\mathrm{hi}} \ge H(T)$ (V1 uses $n = 256$; V2 uses $n = 320$). This yields a certified fixed lower bound on the Rogers packing term:

$$\mathrm{pack}_{\mathrm{lo}} = \mu\left(r_p^3 - 1 + r_p^3\left(\frac{m_{\mathrm{in}} - (m_{\mathrm{in}} - m_{\mathrm{out}}) H_{\mathrm{hi}}}{\kappa_{\mathrm{cert}}} - m_{\mathrm{in}}\right)\right), \qquad \mu = \frac{4}{100000}.$$

---

## 5. Exact Outward-Rounded Local Row Verification (Bounded Densities z <= 5)

The distance parameter $\beta \in [0, \infty)$ (half the nearest-neighbor distance in Wigner-Seitz units) is partitioned into $99$ contiguous exact rational intervals covering $[0, \infty)$ without gaps or overlaps: row $0$ covers $[948/1000, \infty)$ with $\lambda = 0$, rows $1 \dots 98$ satisfy $b_p^{(k)} = r_p^{(k-1)}$ and $r_p^{(k)} < b_p^{(k)} < r_{\max}^{(k)} < 1$, and row $98$ ends at $r_p^{(98)} = 0$.

On each row, $(v, c) \in [0, 2] \times [-1, 1]$ is partitioned using exact rational knots: a 3-zone non-uniform radial mesh on $[0, 3/4] \cup [3/4, 39/20] \cup [39/20, 2]$ union all critical thresholds $\{\rho_m, v_{c,k}, r_p, r_s r_p, 2 r_{\max}, r_{\mathrm{cut}}\}$, and the exact rational cubic-Chebyshev angular partition $c_j = \frac{1}{2} u_j (3 - u_j^2)$ for $u_j = 2j/n_\theta - 1$.

### Outward Rounding Direction Theorem

Every real quantity in the row integral $\Phi = E + \mathrm{pack} - \iint \max(G, \mathrm{low}(w))\,d\mathrm{vol}$ is bracketed in exact integer fixed-point arithmetic (V1: binary $2^{64}$; V2: decimal $10^{20}$):
- Ring screening energy $E_{\mathrm{lo}} \le E$ (using $z_{\mathrm{hi}} \ge q^{1/3}$ in decreasing functions $\phi(z), s(z)$).
- Spherical-cap azimuth fractions use outward-bracketed Taylor cosine tables (V1: 16384 points, deg 24; V2: 24576 points, deg 28) and exact analytic edge-minimum bounds on $[x_a, x_b] \times [c_a, c_b]$, yielding $K_{\mathrm{hi}} \ge K$ and $w_{\mathrm{hi}} \ge w$.
- Pair suppression $c_{-,\mathrm{lo}} \le c_-$, piecewise quadratic coefficients $A_{i,\mathrm{lo}} \le A_i$, $D_{i,\mathrm{lo}} \le D_i$, and tangent slopes $\mathrm{slope}_{\mathrm{lo}}$ (valid for any exact $u \in [1, 2]$ by convexity of $z^{4/3} - 1$) yield $G_{\mathrm{hi}} \ge G$ and $\mathrm{low}(w)_{\mathrm{hi}} \ge \mathrm{low}(w)$.
- Cell volumes $\mathrm{vol}_{\mathrm{hi}} \ge \mathrm{vol}$ yield $\Phi_{\mathrm{lo}} = E_{\mathrm{lo}} + \mathrm{pack}_{\mathrm{lo}} - \sum \mathrm{vol}_{\mathrm{hi}} \max(G_{\mathrm{hi}}, \mathrm{low}(w)_{\mathrm{hi}}) \le \Phi_{\mathrm{exact}}$.

Every one of the 99 rows satisfies $\Phi_{\mathrm{lo}} \ge \delta = 3210 / 10^9$ strictly in both V1 and V2.

---

## 6. Exact Single-Pass Spike Witness Certification (Unbounded Densities z > 5)

For every row with $n_{\mathrm{hi}} = \delta - \mathrm{pack}_{\mathrm{lo}} + \int \mathrm{low}(0)_{\mathrm{hi}}\,d\mathrm{vol} > 0$, densities exceeding $Z_0 = 5$ on any radial bin $b \in \{0, \dots, 199\}$ where $K^s_b > 0$ are ruled out by pre-computed exact rational dual witnesses $(s, q)$ stored in `c116a_certificate.json` (1,563 boxes across the 99 rows; compact constant-cap, rank-1, or full quantized multipliers on exact rational $(t, a, d, x, z)$ meshes with $t_0 = 584804/10^6$ satisfying $5 t_0^3 > 1$ and $z_k = 1 + 4 k (k + n_z)/(2 n_z^2)$).

Because $\mathrm{pack}_{\mathrm{lo}}$ is fixed across Sections 5 and 6, the rigorous budget lower bound is $P_{\mathrm{lo}} = (\max(n_{\mathrm{lo}}, 0) + \max(\Phi_{\mathrm{lo}} - \delta, 0)) / \max_{b \in [i, j)} K^s_b$. Both verifiers enforce $100\%$ coverage of all nonzero $K^s_b$ bins, verify admissibility $0 \le q_{t,a} \le \min(1, P_{\mathrm{lo}}/a_2^3)$ on active test balls $v_b/t_1 + a_2 \le 7/2$, and verify in a single zero-float pass with outward rounding ($A_{\mathrm{lo}}, T_{\mathrm{lo}}, T_{\mathrm{ex,lo}}, \mathrm{paid}_{\mathrm{lo}}$ down; $B_{\mathrm{hi}}, \mathrm{ov}_{\mathrm{hi}}, f_{\mathrm{hi}}, w_{1,\mathrm{hi}}, w_{2,\mathrm{hi}}, F_{\mathrm{hi}}, \mathrm{loss}_{\mathrm{hi}}$ up) that

$$\mathrm{paid}_{\mathrm{lo}} \ge \mathrm{loss}_{\mathrm{hi}} + (1 + s_{\mathrm{hi}})\, n_{\mathrm{hi}}.$$

---

## 7. Final Cube-Root Enclosure

Finally, both verifiers check strictly in exact integer arithmetic (using Machin's $\pi_{\mathrm{hi}}$ in V1 and Stormer-Gauss's $\pi_{\mathrm{hi}}$ in V2) that

$$\left(\frac{9}{10} - \frac{3210}{10^9}\right)^3 \cdot \frac{4\pi_{\mathrm{hi}}}{3} < \left(\frac{1450787584121}{10^{12}}\right)^3,$$

completing the zero-float proof that $C_{\mathrm{LO}} < 1.450787584121$.
