# PC-3115 — Strict Sublinear Dirichlet Riesz-Mean Bounds for Multi-Wedge Spherical Shells, Multi-Wedge Balls, and Their Products

## Result Summary

For every dimension $d \ge 2$, every decomposition $d = 2m + \delta$ ($m \ge 1, \delta \ge 0$), all radii $0 \le r < R$, all opening angles $\boldsymbol{\alpha} = (\alpha_1, \dots, \alpha_m) \in (0, 2\pi]^m$, and every sub-orthant cut $0 \le q \le \delta$, we prove that the multi-wedge spherical shell (or multi-wedge ball when $r = 0$) $W_{r,R;\boldsymbol{\alpha},q}^d \subset \mathbb{R}^d$ satisfies the **strict** sharp semiclassical upper bound
$$
R_\sigma(W_{r,R;\boldsymbol{\alpha},q}^d; E) < L_{\sigma,d}^{\mathrm{sc}}\,|W_{r,R;\boldsymbol{\alpha},q}^d|\,E^{\sigma + d/2}
$$
for every energy cutoff $E > 0$ and every exponent $\sigma \ge 0$ (including the inclusive counting function $R_0 := N_D$). By Laptev's product argument (proved inline), the same strict bound holds for all $\sigma \ge 0$ and all $E > 0$ on every product $W_{r,R;\boldsymbol{\alpha},q}^d \times \Omega' \subset \mathbb{R}^{d+k}$ with any nonempty bounded open set $\Omega' \subset \mathbb{R}^k$ ($k \ge 1$). This covers non-tiling, non-convex ($\alpha_j \in (\pi, 2\pi]$), and non-Lipschitz cracked ($\alpha_j = 2\pi$) domains in all dimensions $d \ge 2$, with a 5-line inverse-action Jensen proof for all ball multi-wedges ($r = 0$) and a case-by-case extension to all spherical-shell multi-wedges ($0 < r < R$, using 8 certified `flint.arb` rational box covers totaling 1,525 leaves for Subcases 2d, 3d, and 4c, plus scalar `flint.arb` checks in Lemma 2 and Subcases 2c, 3b, 3c, 3d).

- **Claim type:** `partial result`
- **Scope:** Establishes $\sigma \in [0, 1)$ strictly on the infinite multi-parameter family $W_{r,R;\boldsymbol{\alpha},q}^d$ and its products $W_{r,R;\boldsymbol{\alpha},q}^d \times \Omega'$. Does **not** solve the full problem PC-3115 (determining all $\sigma \in (0, 1)$ valid for every nonempty bounded open $\Omega \subset \mathbb{R}^d$, nor an explicit numerical upper bound on $\gamma_d^{\mathrm{D}}$ over all convex sets).
- **Files:** `proof.md` (complete proof, scope, citations), `verify.py` (standalone exact-rational and `flint.arb` verifier), `check_output.txt` (saved verifier stdout), `log.md` (chronological research log), `candidate.json` (metadata).

## Reproduction

```bash
python3 -B verify.py
```

Requires Python 3 and `python-flint`. Exits `0` in ~28 s and prints `SUMMARY_JSON: {"status": "PASS", ...}` verifying 180 exact-rational spherical-join ODE cases, generating functions up to $d = 9$, 960 exact-rational angular-lifting checks, 1,525 certified `flint.arb` leaves for Subcases 2d/3d/4c, rigorous $1/2 < y_{0,1} < 1 < j_{0,1}$ bounds, 48 Bessel-modulus and 40 Bessel-zero phase checks, 121 direct intermediate Lemma 4 subcase checks (covering Sublemmas A–C and Subcases 2a–2d, 3a–3d(i–iii), 4a–4c), 120 inverse-action checks, and 1,875 certified Dirichlet eigenvalues across 16 representative domains (plus a 4D product domain check).

## Duplicate-Check Summary

Read-only searches of repository issues for `3115`, `PC-003115`, `Riesz means`, `Berezin`, `Polya`, `2410.04769`, and `sublinear Dirichlet` found no prior submission for `PC-3115` (Issue `#3115` belongs to `PC-90306`). Literature checks confirmed prior proofs for Euclidean balls and 2D circular sectors (Filonov–Levitin–Polterovich–Sher 2023), planar annuli (FLPS 2025), planar annular sectors (Dai–Sun, arXiv:2610.19461, 2026), and periodic full spherical shells in $d \ge 2$ (Li, arXiv:2610.27707, 2026), but none for $d \ge 3$ dihedral/multi-wedge balls or spherical shells with radial Dirichlet faces (including non-convex and cracked cases) or their sub-orthant cuts and products.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
