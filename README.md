# C_30a: Upper Bound on the Stanley-Wilf Limit of Av(1324)

## Result

$$C_{30} := \lim_{n \to \infty} |\mathrm{Av}_n(1324)|^{1/n} < \frac{321913}{25000} = 12.87652.$$

- Previous best upper bound (`Son2026-30a-ub`): `< 128971/10000 = 12.8971`
- Gain: `-0.02058` (`-2058/100000`)
- Verification: standalone zero-dependency, zero-float Python 3 stdlib script `verify_c30a.py` (`python3 -W error verify_c30a.py`), runtime ~1.3s, 8/8 planted adversarial negative controls rejected.

## Proof Overview

1. **8th-Moment 3-Factor Holder Reduction** (extending Gu 2026's 6th-moment and Kawane/Sonny 2026's 7th-moment reductions):
   Every 1324-avoiding permutation $\pi$ of length $n$ admits a greedy left-to-right blue/red colouring into a 213-avoiding blue subpermutation $\sigma$ and a 132-avoiding red subpermutation $\tau$ with no red point northeast of a blue point. Both the position-order and value-order colour words are admissible domino interleavings, giving
   $$S_n(1324) \le \sum_{|\sigma| + |\tau| = n} F(\sigma, \tau) F(\sigma^{-1}, \tau^{-1}).$$
   For any $x, y \in (0, 1)$, let $W(\sigma, \tau) = x^{i(\sigma)+i(\tau)} y^{r(\sigma)+r(\tau)}$, where $i$ counts ascents and $r$ counts runs of ascents, and let $D_n(x, y) = \sum_{|\sigma|+|\tau|=n} W(\sigma, \tau) F(\sigma, \tau)$ be the weighted domino count. Applying 3-factor Holder's inequality with exponents $(15/7, 15/7, 15)$, using $F(\sigma, \tau) \le s_0(u(\sigma), v(\tau))$ and the injectivity of $\sigma \mapsto (\mathrm{asc}_{\mathrm{top}}(\sigma), \mathrm{asc}_{\mathrm{top}}(\sigma^{-1}))$ on $\mathrm{Av}(213)$ and $\tau \mapsto (\mathrm{asc}_{\mathrm{bot}}(\tau), \mathrm{asc}_{\mathrm{bot}}(\tau^{-1}))$ on $\mathrm{Av}(132)$, gives
   $$S_n(1324) \le D_n(x, y)^{14/15} \, T_n(x, y, 8)^{2/15},$$
   where
   $$T_n(x, y, 8) = \sum_{|u| + |v| = n} x^{-7(i(u)+i(v))} y^{-7(r(u)+r(v))} s_0(u, v)^8,$$
   and $s_0(u, v)$ is the number of shuffles of binary words $u, v$ in which no red `1` directly follows a blue `1`.

2. **Exact Rational Domino Bound**:
   At $(x, y) = (391/500, 451/500)$, the weighted domino generating function satisfies $(1 + R/y) D = R(1 - R^2/(xy)) / (xyz)$ with $R = z P(R)$ and $P(R) = xy + (2+x)R + 3R^2 + R^3/y$. At $r_0 = 4232029/10^7$, exact rational arithmetic certifies $r_0^2 < xy$ and
   $$M_{\mathrm{exact}} = \frac{P(r_0)}{r_0} \le M_{\mathrm{hi}} = \frac{295844797}{50000000} = 5.91689594.$$
   Since $R(z)$ and $D(z)$ have nonnegative coefficients, $\limsup_{n \to \infty} D_n(x, y)^{1/n} \le M_{\mathrm{hi}}$.

3. **Symmetric Joint $L^8(u, v)$ 1-Step Minkowski Operator**:
   Instead of tracking a window of $u$ alone and unrolling $s$-step blocks of $v$, we track $L = 9$ prefix bits of both words simultaneously: $(a, b) \in \{0, 1\}^9 \times \{0, 1\}^9$, together with the state flag $c \in \{0, 1\}$ (where $c = 1$ forbids starting with red `1`, which coincides with $c = 0$ whenever $b_0 = 0$). This yields $2^{18} + 2^{17} = 393{,}216$ states.
   For each state, the exact 1-step shuffle recurrence
   - $s_0(u, v) = s_0(u[1:], v) + s_0(u, v[1:])$ if $b_0 = 0$,
   - $s_0(u, v) = s_{a_0}(u[1:], v) + s_0(u, v[1:])$ if $b_0 = 1$,
   - $s_1(u, v) = s_{a_0}(u[1:], v)$ if $b_0 = 1$,
   combined with Minkowski's inequality in $L^8$ over $(u, v)$ starting with $(a, b)$ gives a finite system of $393{,}216$ strict inequalities. Because $m = 8 = 2^3$, exact ceiling 8th roots are computed in integer arithmetic via three calls to `math.isqrt` and explicitly verified by three integer squarings $r^8 \ge U$.
   Every strict inequality holds for the positive integer certificate vector $(Z_0, Z_1)$ at
   $$K_{\mathrm{hi}} = \frac{463323}{200000} = 2.316615.$$
   Since the boundary contribution ($|u| \le L$ or $|v| \le L$) satisfies $1 + x^{-7} y^{-7} < K_{\mathrm{hi}}^8$ (verified exactly), induction on $n = |u| + |v|$ gives $T_n(x, y, 8) \le C \cdot K_{\mathrm{hi}}^{8n}$ for all $n \ge 0$, hence $\limsup_{n \to \infty} T_n(x, y, 8)^{1/(8n)} \le K_{\mathrm{hi}}$.

4. **Combined Exact Rational Bound**:
   Exact integer/rational verification confirms
   $$M_{\mathrm{hi}}^{14} K_{\mathrm{hi}}^{16} < \left(\frac{321913}{25000}\right)^{15},$$
   proving $C_{30} < 321913/25000 = 12.87652$.

## Files

- `verify_c30a.py`: standalone zero-dependency, zero-float Python 3 stdlib verifier (includes AST zero-float guard, exhaustive $n \le 6$ combinatorial sanity checks, SHA-256 integrity check, all 393,216 strict operator inequalities, domino and combined bounds, and 8/8 planted negative controls).
- `cert_c30a_ub_meta.json`: exact rational parameters and SHA-256 digest of the certificate binary.
- `cert_c30a_ub.bin.gz`: gzip-compressed little-endian `uint32` positive integer vector $(Z_0, Z_1)$ (393,216 entries).

## Reproduction

```bash
python3 -W error verify_c30a.py
```
