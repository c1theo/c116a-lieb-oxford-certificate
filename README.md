# Zero-Float Certified Upper Bound for the Lieb-Oxford Constant (`C_116a`)

**Author:** Theo Coleman (BespokeWorks AI Ltd)
**Date:** 27 December 2026
**Catalog entry:** `C_116a` (Lieb-Oxford constant $C_{\mathrm{LO}}$, Open Quantum Problem M19) in `teorth/optimizationproblems`

## Main Result

Under the Palsson-Lieb-Oxford radial-density reduction `(P1)-(P4)` (see [PROOF.md](PROOF.md)), we prove and certify with two independent, 100% zero-float, pure Python 3 standard-library verifiers:

$$C_{\mathrm{LO}} \le \left(\frac{9}{10} - \frac{3210}{10^9}\right)\left(\frac{4\pi}{3}\right)^{1/3} < \frac{1450787584121}{10^{12}} = 1.450787584121.$$

Key advances over the previous best bound (`[But2026]`, $\delta = 3.147 \times 10^{-6}$, $C_{\mathrm{LO}} < 1.450787685677$, double-precision NumPy):
1. **Generalized `N = 32` two-scale variance lemma (`tau = 1507/2500 = 0.6028`):** Raises the variance cutoff from `tau = 3/5` (`N = 8`) to `tau = 1507/2500` (`N = 32`, 101 unique exact rational pairs), unlocking `+1.294%` additional pair-weight budget ($B_*(1507/2500) = 0.02066434\dots$ vs $B_*(3/5) = 0.02040027\dots$).
2. **First-principles exact Rogers simplex constant bound:** Proves $\varkappa = 6\sqrt{2}(\pi/3 - \arctan\sqrt{2}) = 6\sqrt{2}(\pi/12 - \arctan(3 - 2\sqrt{2})) < 7796356/10000000 = 0.7796356$ directly in exact integer arithmetic (sharpening `0.77964`).
3. **3.00x larger decrement jump:** Improves $\delta$ from $3.147 \times 10^{-6}$ to $3.210 \times 10^{-6}$ ($\Delta\delta = +6.3 \times 10^{-8}$, dropping $C_{\mathrm{LO}}$ by $-1.0155 \times 10^{-7}$).
4. **100% zero-float, zero-NumPy dual-orthogonal verification:** Eliminates all IEEE-754 floating-point error allowances across all 7 proof stages (99 exact rational distance rows covering $[0, \infty)$ and 1,563 exact rational spike-box witnesses).

## Dual-Orthogonal Zero-Float Verifier Architecture

Both standalone verifiers run under `python3 -B -O -I -S -W error` with zero external packages, zero float literals, zero `ast.Div` (`/`), zero `assert` statements, zero `math`/`numpy`/`scipy` imports, strict JSON float/NaN rejection, and zero shared non-`main` top-level function or class names (`V1`: 44 defs, `V2`: 65 defs, 0 shared).

| Verification Axis | `verify_c116a_v1.py` (V1) | `verify_c116a_v2.py` (V2) |
| :--- | :--- | :--- |
| Allowed stdlib imports | `bisect`, `concurrent.futures`, `fractions`, `hashlib`, `json`, `os`, `pathlib`, `sys`, `time` | `hashlib`, `json`, `multiprocessing`, `os`, `pathlib`, `sys`, `time` (`fractions` and `bisect` banned) |
| Exact rational engine | `fractions.Fraction` | Custom `(num, den)` integer pairs with Euclidean `gcd` |
| Outward fixed-point radix | Binary $2^{64}$ (and $2^{128}$ for $\pi, \varkappa, \cos$) | Decimal $10^{20}$ (and $10^{38}$ for $\pi, \varkappa, \cos$) |
| $\pi$ enclosure formula | Machin 2-term: $16\arctan(1/5) - 4\arctan(1/239)$ | Stormer-Gauss 3-term: $48\arctan(1/18) + 32\arctan(1/57) - 20\arctan(1/239)$ |
| Integer roots (`isqrt`, `icbrt`) | Newton iteration | Binary search |
| Lemma 1 (`variance`) proof | Exact `Fraction` binomial Bernstein subdivision | Pure-integer de Casteljau midpoint subdivision |
| Rogers radial-cap mesh | $n = 256$ right-endpoint Riemann sum | $n = 320$ right-endpoint Riemann sum |
| Cosine lookup table | 16,384 entries, degree-24 Taylor, `bisect` | 24,576 entries, degree-28 Taylor, custom binary search |
| Row integration kernel | Column-major `c`-band binary search + prefix-sum diff array | Direct row-major $(v, c)$ scan |
| Parallel row pool | `concurrent.futures.ProcessPoolExecutor` | `multiprocessing.Pool` |
| WR #24 cold-start runtime | 234 s (`rows=99`, `boxes=1563`, PASS) | 385 s (`rows=99`, `boxes=1563`, PASS) |
| `[But2026]` positive control | 138 s (`rows=96`, `boxes=1466`, PASS) | 247 s (`rows=96`, `boxes=1466`, PASS) |

## Quick Reproduction Commands

```bash
# 1. Static AST, zero-float, orthogonality, and repository hygiene audit
python3 -B audit_verifiers_ast.py

# 2. Full zero-float verification of the new record (V1 and V2)
python3 -B -O -I -S -W error verify_c116a_v1.py c116a_certificate.json
python3 -B -O -I -S -W error verify_c116a_v2.py c116a_certificate.json

# 3. Positive-control replay of the prior [But2026] bound (delta = 3.147e-6)
python3 -B -O -I -S -W error verify_c116a_v1.py c116a_posctrl_but2026.json
python3 -B -O -I -S -W error verify_c116a_v2.py c116a_posctrl_but2026.json

# 4. Hostile 24-case planted-error negative control suite (both V1 and V2)
python3 -B test_negative_controls.py

# 5. Optional 80-digit mpmath numerical cross-check
python3 -B crosscheck_mpmath_80.py
```

Pass `--serial` to `verify_c116a_v1.py` or `verify_c116a_v2.py` to force single-process execution.

## Repository Contents

- `c116a_certificate.json`: Zero-float exact rational certificate for `delta = 3210/10^9`, `C_LO < 1450787584121/10^12` (`N = 32`, `tau = 1507/2500`, 99 rows, 1,563 spike witnesses).
- `c116a_posctrl_but2026.json`: Zero-float positive-control certificate encoding the prior `[But2026]` bound (`N = 8`, `tau = 3/5`, `delta = 3147/10^9`, `C_LO < 1450787685677/10^12`, 96 rows, 1,466 spike witnesses).
- `verify_c116a_v1.py`: Standalone zero-float pure-stdlib Verifier V1.
- `verify_c116a_v2.py`: Standalone zero-float pure-stdlib Verifier V2.
- `audit_verifiers_ast.py`: AST and repository hygiene auditor.
- `test_negative_controls.py`: 24-case hostile mutation test suite against both V1 and V2.
- `crosscheck_mpmath_80.py`: Independent 80-digit `mpmath` numerical cross-check.
- `PROOF.md`: Self-contained mathematical proof and outward-rounding specification.
- `SHA256SUMS.txt`: Exact SHA-256 manifest of all repository files.
- `LICENSE`, `CITATION.cff`, `.gitignore`.
