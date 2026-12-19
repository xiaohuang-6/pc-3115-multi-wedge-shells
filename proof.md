# Strict Sublinear Dirichlet Riesz-Mean Bounds and Pólya Inequalities for Multi-Wedge Spherical Shells, Multi-Wedge Balls, and Their Products

## 1. Problem Connection and Main Result

Problem **PC-3115** (`PC-003115`) asks, for each dimension $d \ge 2$, which exponents $\sigma \in (0, 1)$ satisfy the sharp phase-space (Berezin) upper bound
$$
R_\sigma(\Omega; E) := \sum_{j=1}^\infty (E - \lambda_j(\Omega))_+^\sigma \;\le\; L_{\sigma,d}^{\mathrm{sc}}\, |\Omega|\, E^{\sigma + d/2}
$$
for every nonempty bounded open set $\Omega \subset \mathbb{R}^d$ and every cutoff $E > 0$, where $0 < \lambda_1(\Omega) \le \lambda_2(\Omega) \le \cdots$ are the Dirichlet eigenvalues of $-\Delta_\Omega^{\mathrm{D}}$ repeated with multiplicity, $(u)_+ := \max(u, 0)$, and
$$
L_{\sigma,d}^{\mathrm{sc}} := \frac{\Gamma(\sigma + 1)}{(4\pi)^{d/2}\,\Gamma(\sigma + 1 + d/2)}
= \frac{1}{(2\pi)^d}\int_{\mathbb{R}^d} (1 - |p|^2)_+^\sigma\,dp.
$$
The limiting case $\sigma = 0$ is Pólya's bound on the counting function, with the inclusive count $N_D(\Omega; E) := \#\{j \ge 1 : \lambda_j(\Omega) \le E\}$ (which dominates the strict count $\#\{j \ge 1 : \lambda_j(\Omega) < E\}$) and $L_{0,d}^{\mathrm{sc}} = (4\pi)^{-d/2} \Gamma(d/2 + 1)^{-1} = \omega_d / (2\pi)^d$, where $\omega_d = |B_1^d|$.

This note proves a **partial result** extending the full sublinear range $\sigma \in [0, 1)$ (with strict inequality at every $E > 0$) to a large new family of **non-tiling, generally non-convex, and (at opening angles $2\pi$) non-Lipschitz** bounded open domains in every dimension $d \ge 2$, together with all products of these domains with arbitrary nonempty bounded open sets in $\mathbb{R}^k$ ($k \ge 1$). The proof is completely self-contained and avoids heavy computer-assisted lattice quadrature: only eight finite elementary inequalities on compact one-, two-, and three-dimensional rational boxes (Subcases 2d, 3d, and 4c of Lemma 4, plus one scalar endpoint check in Subcase 3c) are discharged by certified interval arithmetic (`flint.arb`) in `verify.py`.

### Definition (Multi-wedge spherical shells and balls)

Fix an integer $d \ge 2$, decompose $d = 2m + \delta$ with integers $m \ge 1$ and $\delta \ge 0$, fix radii $0 \le r < R$, opening angles $\boldsymbol{\alpha} = (\alpha_1, \dots, \alpha_m) \in (0, 2\pi]^m$, and an integer $0 \le q \le \delta$. Writing $x \in \mathbb{R}^d$ in multi-polar coordinates
$$
x = \bigl(r_1\cos\phi_1,\, r_1\sin\phi_1,\, \dots,\, r_m\cos\phi_m,\, r_m\sin\phi_m,\, x'_1, \dots, x'_\delta\bigr),
$$
define the nonempty bounded open set
$$
W_{r,R;\boldsymbol{\alpha},q}^d := \Bigl\{x \in \mathbb{R}^d : r_j > 0,\; \phi_j \in (0, \alpha_j)\ (1 \le j \le m),\; x'_i > 0\ (1 \le i \le q),\; r^2 < \sum_{j=1}^m r_j^2 + |x'|^2 < R^2\Bigr\}.
$$
Set $\beta_j := \pi / \alpha_j \ge 1/2$ and $\rho := r/R \in [0, 1)$. The $d$-dimensional volume is
$$
\bigl|W_{r,R;\boldsymbol{\alpha},q}^d\bigr| = 2^{-q}\left(\prod_{j=1}^m \frac{\alpha_j}{2\pi}\right)\omega_d (R^d - r^d) = 2^{-q-m}\left(\prod_{j=1}^m \beta_j^{-1}\right)\frac{\pi^{d/2}}{\Gamma(d/2+1)}(R^d - r^d).
$$
Hence, writing $K := R\sqrt{E}$ and $\mu := r\sqrt{E} = \rho K$, the sharp Weyl counting term is
$$
L_{0,d}^{\mathrm{sc}}\,\bigl|W_{r,R;\boldsymbol{\alpha},q}^d\bigr|\,E^{d/2}
= 2^{-q-m}\left(\prod_{j=1}^m \beta_j^{-1}\right)\frac{K^d - \mu^d}{2^d\,\Gamma(d/2+1)^2}.
\tag{1}
$$

Special cases include:
- **$d = 2, m = 1, \delta = q = 0$**: planar circular sectors ($r = 0$, previously settled by Filonov–Levitin–Polterovich–Sher 2023) and planar annular sectors ($r > 0$, previously settled by Dai–Sun 2026);
- **$d \ge 3, m = 1, \delta = d - 2, r = 0, \alpha_1 \in (0, 2\pi]$**: $d$-dimensional dihedral ball wedges, non-convex for $\alpha_1 \in (\pi, 2\pi]$ and non-Lipschitz (cracked $d$-ball) at $\alpha_1 = 2\pi$;
- **$d \ge 3, m = 1, r > 0, \alpha_1 \in (0, 2\pi]$**: $d$-dimensional dihedral spherical shell wedges (including cracked spherical shells at $\alpha_1 = 2\pi$, where Dirichlet conditions hold on both sides of the half-hyperplane slit $\{x_1 \ge 0, x_2 = 0\}$, unlike periodic full shells in Li 2026);
- **$m \ge 2$ ($d \ge 4$)**: multi-wedge balls and spherical shells with $m$ independent dihedral angles $\alpha_1, \dots, \alpha_m \in (0, 2\pi]$ (e.g., doubly-cracked 4-balls);
- **$q \ge 1$**: intersections with coordinate half-spaces $\{x'_1 > 0, \dots, x'_q > 0\}$ (e.g., hemispherical, octant, and cracked hemispherical shells).

### Main Theorem

> **Theorem 1.** Let $d \ge 2$, $d = 2m + \delta$ ($m \ge 1, \delta \ge 0$), $0 \le r < R$, $\boldsymbol{\alpha} \in (0, 2\pi]^m$, and $0 \le q \le \delta$. Let $W := W_{r,R;\boldsymbol{\alpha},q}^d \subset \mathbb{R}^d$. Then for every $E > 0$,
> $$
> N_D(W; E) < L_{0,d}^{\mathrm{sc}}\,|W|\,E^{d/2},
> \tag{2}
> $$
> and consequently for every exponent $\sigma > 0$ and every $E > 0$,
> $$
> R_\sigma(W; E) < L_{\sigma,d}^{\mathrm{sc}}\,|W|\,E^{\sigma + d/2}.
> \tag{3}
> $$
> Moreover, for every integer $k \ge 1$, every nonempty bounded open set $\Omega' \subset \mathbb{R}^k$, every $E > 0$, and every $\sigma \ge 0$ (with $R_0 := N_D$), the product domain $W \times \Omega' \subset \mathbb{R}^{d+k}$ satisfies
> $$
> R_\sigma(W \times \Omega'; E) < L_{\sigma,d+k}^{\mathrm{sc}}\,|W \times \Omega'|\,E^{\sigma + (d+k)/2}.
> \tag{4}
> $$

*(Remark on relation to prior work: For $d = 2, r = 0$, the theorem recovers the circular-sector case of Filonov–Levitin–Polterovich–Sher (2023) with a 5-line inverse-action Jensen proof; for $d = 2, r > 0$, it recovers the non-quantitative strict Pólya bound for annular sectors (cf. Dai–Sun, arXiv:2610.19461, who prove sharper quantitative corrections). On the methodological side, Li (2026, arXiv:2610.27707, Theorem 2.1 and Lemma 4.1) also uses inverse-action unit-cell quadrature—sampling $x = A^{-1}$ at $j - 1/4$ in each unit cell $[j-1, j]$ with separate estimates for the first cell and the unique branch-crossing cell—to bound two-sided unit-spaced periodic and magnetic sums ($\beta = 1$, assuming $T > 1$ and $\mu \ge 1$ in Proposition 4.2); our Lemma 4 adapts the inverse-action strategy to one-sided sums for arbitrary $\beta > 0$, all $K > 0$, and all $a \in [0, K)$ via the midpoint shift $[m - 3/4, m + 1/4]$, which eliminates the $-n$ slack and reserves $[0, 1/4]$. For $d \ge 3$, multi-wedge balls ($r = 0, \alpha_j \in (0, 2\pi]$), multi-wedge spherical shells ($r > 0, \alpha_j \in (0, 2\pi]$), their sub-orthant cuts ($q \ge 1$), and their products with arbitrary bounded open $\Omega' \subset \mathbb{R}^k$ are, to our knowledge after literature and GitHub duplicate checks, new. Full problem PC-3115 — determining all $\sigma \in (0, 1)$ valid for every bounded open $\Omega \subset \mathbb{R}^d$ — remains open.)*

---

## 2. Preliminary Lemmas

By scaling $\Omega \mapsto R^{-1}\Omega$, we set $R = 1$, so $r = \rho \in [0, 1)$, $K = \sqrt{E} > 0$, and $\mu = \rho K$. Throughout, $H_0^1(\Omega)$ denotes the closure of $C_c^\infty(\Omega)$ in $H^1(\mathbb{R}^d)$, and $-\Delta_\Omega^{\mathrm{D}}$ is the self-adjoint operator associated with the quadratic form $u \mapsto \int_\Omega |\nabla u|^2\,dx$ on $H_0^1(\Omega)$.

### Lemma 1 (Exact spectrum for $q = 0$ via spherical joins)

Let $d = 2m + \delta$ ($m \ge 1, \delta \ge 0$), $\rho \in [0, 1)$, $\boldsymbol{\alpha} \in (0, 2\pi]^m$, and $\beta_j = \pi/\alpha_j \ge 1/2$. Set $b := (d - 2)/2$ and define nonnegative integers $c_k^{(m,\delta)}$ by the formal power series
$$
\sum_{k=0}^\infty c_k^{(m,\delta)} u^k = (1 - u^2)^{-(m-1)}(1 - u)^{-\delta}.
\tag{5}
$$
Then the Dirichlet spectrum of $-\Delta_{W_{\rho,1;\boldsymbol{\alpha},0}^d}^{\mathrm{D}}$, counted with multiplicity, is the multiset of radial Dirichlet eigenvalues $\lambda_{\nu, s}(\rho)$ ($s \in \mathbb{N}$) of the 1D Sturm–Liouville operator
$$
L_\nu := -\frac{d^2}{ds^2} + \frac{\nu^2 - 1/4}{s^2} \quad \text{on } (\rho, 1) \text{ with Dirichlet boundary conditions},
$$
as $\nu$ ranges over
$$
\nu = \sum_{j=1}^m n_j \beta_j + k + b, \qquad n_1, \dots, n_m \in \mathbb{N}, \quad k \in \mathbb{Z}_{\ge 0},
$$
each pair $(\mathbf{n}, k)$ contributing multiplicity $c_k^{(m,\delta)}$. Here $\lambda_{\nu, s}(0) = j_{\nu, s}^2$ (squares of positive zeros of $J_\nu$), and for $\rho \in (0, 1)$, $\lambda_{\nu, s}(\rho) = k_{\nu, s}^2$ (squares of positive zeros of $J_\nu(k)Y_\nu(\rho k) - Y_\nu(k)J_\nu(\rho k)$).

**Proof.** We first determine the Dirichlet spectrum of $-\Delta_{\Sigma}^{\mathrm{D}}$ on the open spherical cross-section $\Sigma := W_{0,1;\boldsymbol{\alpha},0}^d \cap S^{d-1}$ by induction on $(m, \delta)$.

*Claim (spherical spectrum).* $-\Delta_\Sigma^{\mathrm{D}}$ has a complete orthonormal eigenbasis in $L^2(\Sigma)$ contained in $H_0^1(\Sigma) \cap L^\infty(\Sigma)$ with eigenvalues $\eta(\eta + d - 2)$, where $\eta = \sum_{j=1}^m n_j\beta_j + k$ ($n_j \in \mathbb{N}, k \in \mathbb{Z}_{\ge 0}$) has multiplicity $c_k^{(m,\delta)}$.

*Base case $(m, \delta) = (1, 0)$ ($d = 2$).* Here $\Sigma = (0, \alpha_1) \subset S^1$, with complete orthonormal Dirichlet eigenbasis $\varphi_n(\phi) = \sqrt{2/\alpha_1}\sin(n\beta_1\phi) \in H_0^1(0, \alpha_1) \cap L^\infty(0, \alpha_1)$ ($|\varphi_n| \le \sqrt{2/\alpha_1}$) and eigenvalues $(n\beta_1)^2 = \eta(\eta + 0)$, multiplicity $c_k^{(1,0)} = \delta_{k,0}$.

*Spherical join step.* Suppose $U_1 \subset S^{d_1-1}$ ($d_1 \ge 2$) is a nonempty open set whose Dirichlet Laplacian has a complete orthonormal eigenbasis $\{\varphi_{1,a}\} \subset H_0^1(U_1) \cap L^\infty(U_1)$ with eigenvalues $\mu_{1,a}(\mu_{1,a} + d_1 - 2)$ and all $\mu_{1,a} \ge 1/2$.
- **Joining a wedge factor ($U_2 = (0, \alpha) \subset S^1$, $d_2 = 2$, $d' = d_1 + 2$).** Write $S^{d'-1}$ via $(\sin\theta\,\omega_1, \cos\theta\,\omega_2)$ with $\theta \in (0, \pi/2)$, $\omega_1 \in U_1$, $\omega_2 \in U_2$, and surface measure $(\sin\theta)^{d_1-1}\cos\theta\,d\theta\,d\omega_1\,d\omega_2$. Let $\varphi_{2,n}(\phi) = \sqrt{2/\alpha}\sin(n\beta\phi)$ ($\mu_{2,n} = n\beta \ge 1/2$). In the variable $t = \cos(2\theta) \in (-1, 1)$ (so $\sin^2\theta = (1-t)/2$, $\cos^2\theta = (1+t)/2$), the spherical Laplacian acting on $f(\theta) = (\sin\theta)^{\mu_1}(\cos\theta)^{\mu_2} P(t)$ satisfies
  $$
  \frac{1}{(\sin\theta)^{\mu_1}(\cos\theta)^{\mu_2}}\left[-f'' - \bigl((d_1-1)\cot\theta - (d_2-1)\tan\theta\bigr)f' + \left(\frac{\mu_1(\mu_1+d_1-2)}{\sin^2\theta} + \frac{\mu_2(\mu_2+d_2-2)}{\cos^2\theta}\right)f\right]
  $$
  $$
  = -4(1 - t^2)P'' + 4\bigl[(a_1 - a_2) + (a_1 + a_2 + 2)t\bigr]P' + (\mu_1 + \mu_2)(\mu_1 + \mu_2 + d_1 + d_2 - 2)P,
  $$
  where $a_1 := \mu_1 + (d_1 - 2)/2 \ge 1/2$ and $a_2 := \mu_2 + (d_2 - 2)/2 = \mu_2 \ge 1/2$. By the Jacobi differential equation (NIST DLMF §18.3, https://dlmf.nist.gov/18.3), $P = P_s^{(a_1, a_2)}(t)$ ($s \in \mathbb{Z}_{\ge 0}$) gives the eigenvalue
  $$
  (\mu_1 + \mu_2)(\mu_1 + \mu_2 + d' - 2) + 4s(s + a_1 + a_2 + 1) = \eta(\eta + d' - 2), \qquad \eta := \mu_1 + \mu_2 + 2s.
  $$
  *(This identity holds identically as a polynomial in $(d_1, d_2, \mu_1, \mu_2, s, t)$ and is verified symbolically in `verify.py`.)* The $L^2((0, \pi/2), (\sin\theta)^{d_1-1}\cos\theta\,d\theta)$ weight on $(\sin\theta)^{\mu_1}(\cos\theta)^{\mu_2} P(t)$ transforms to a positive constant times $(1 - t)^{a_1}(1 + t)^{a_2}\,dt$ on $(-1, 1)$. Since $a_1, a_2 > -1$, the Jacobi polynomials $\{P_s^{(a_1, a_2)}\}_{s \ge 0}$ form a complete orthogonal basis of $L^2((-1, 1), (1-t)^{a_1}(1+t)^{a_2}\,dt)$. The multiplicity generating function is multiplied by $(1 - u^2)^{-1}$ (from $2s$, $s \ge 0$), advancing $(m, \delta) \mapsto (m + 1, \delta)$ in (5).
- **Joining a free coordinate ($U_2 = S^0 = \{-1, +1\}$, $d_2 = 1$, $d' = d_1 + 1$).** Write $(\sin\theta\,\omega_1, \cos\theta)$ with $\theta \in (0, \pi)$, $\omega_1 \in U_1$, and surface measure $(\sin\theta)^{d_1-1}\,d\theta\,d\omega_1$. Split $L^2((0, \pi), (\sin\theta)^{d_1-1}\,d\theta)$ orthogonally into even ($\mu_2 = 0$, $a_2 = -1/2$) and odd ($\mu_2 = 1$, $a_2 = +1/2$) parts under $\theta \mapsto \pi - \theta$. The same Jacobi formula gives eigenfunctions $(\sin\theta)^{\mu_1}(\cos\theta)^{\mu_2} P_s^{(a_1, \mu_2 - 1/2)}(\cos 2\theta)$ ($s \in \mathbb{Z}_{\ge 0}$, $\mu_2 \in \{0, 1\}$), which are smooth across the equator $\theta = \pi/2$ (since $\sin\theta > 0$ and $\cos 2\theta = 2\cos^2\theta - 1$ is polynomial in $\cos\theta$), with $\eta = \mu_1 + \mu_2 + 2s$. Since $a_1 \ge 1/2 > -1$ and $a_2 = \pm 1/2 > -1$, the two families span the even and odd subspaces completely. The multiplicity generating function is multiplied by $(1 + u)/(1 - u^2) = (1 - u)^{-1}$, advancing $(m, \delta) \mapsto (m, \delta + 1)$ in (5).

*$H_0^1 \cap L^\infty$ membership of angular modes.* Every separated angular eigenfunction $\Phi$ is $C^\infty$ on the open manifold $U$ and solves $-\Delta_U \Phi = \lambda \Phi$ pointwise. Since $\mu_1 \ge 1/2$, $\mu_2 \ge 0$, $P_s^{(a_1, a_2)}$ is a polynomial on $[-1, 1]$, $\varphi_{1,a} \in L^\infty(U_1)$ by induction, and $|\varphi_{2,n}| \le \sqrt{2/\alpha}$ when $d_2 = 2$, we have $\Phi \in L^\infty(U)$ as well as $|\Phi| \le C(\sin\theta)^{\mu_1}$ (and $|\Phi| \le C(\cos\theta)^{\mu_2}$ when $d_2 = 2$). Near a singular locus $\{\sin\theta = 0\}$ (codimension $d_1 \ge 2$), introduce the logarithmic cutoff $\chi_\varepsilon(\rho) = 0$ for $\rho \le \varepsilon^2$, $\chi_\varepsilon(\rho) = \ln(\rho/\varepsilon^2)/\ln(1/\varepsilon)$ for $\varepsilon^2 < \rho < \varepsilon$, and $\chi_\varepsilon(\rho) = 1$ for $\rho \ge \varepsilon$ (and identically $\chi_\varepsilon(\cos\theta)$ near $\{\cos\theta = 0\}$ when $d_2 = 2$, where $\mu_2 \ge 1/2$). Let $\tilde{\chi}_\varepsilon$ be the product of these cutoffs. Since $\varphi_{1,a} \in H_0^1(U_1)$ (and $\varphi_{2,n} \in H_0^1(U_2)$ when $d_2 = 2$) can be approximated in $H^1$ by compactly supported smooth functions while $\sin\theta, \cos\theta \ge \varepsilon^2$ on $\operatorname{supp}(\tilde{\chi}_\varepsilon)$, we have $\tilde{\chi}_\varepsilon \Phi \in H_0^1(U)$ for every $\varepsilon \in (0, 1/2)$. Moreover, on each singular collar,
$$
\int_{\varepsilon^2}^{\varepsilon} \frac{1}{\rho^2 (\ln(1/\varepsilon))^2}\,\rho^{2\mu_i}\,\rho^{d_i - 1}\,d\rho
= \frac{1}{(\ln(1/\varepsilon))^2}\int_{\varepsilon^2}^{\varepsilon} \rho^{2\mu_i + d_i - 3}\,d\rho
\;\longrightarrow\; 0 \quad (\varepsilon \to 0^+),
$$
because $\mu_i \ge 1/2$ and $d_i \ge 2$ imply $2\mu_i + d_i - 2 \ge 1 > 0$. Testing $-\Delta_U \Phi = \lambda \Phi$ against $\tilde{\chi}_\varepsilon^2 \Phi \in H_0^1(U)$ (via smooth approximation of $\tilde{\chi}_\varepsilon \Phi$ in $H_0^1(U)$ and integration by parts) yields
$$
\int_U |\nabla_U(\tilde{\chi}_\varepsilon \Phi)|^2 = \lambda \int_U \tilde{\chi}_\varepsilon^2 |\Phi|^2 + \int_U |\nabla_U \tilde{\chi}_\varepsilon|^2 |\Phi|^2 \le \lambda \|\Phi\|_2^2 + o(1).
$$
Thus $\{\tilde{\chi}_\varepsilon \Phi\}$ is bounded in $H_0^1(U)$ and converges to $\Phi$ in $L^2(U)$; by weak closedness of $H_0^1(U)$, we conclude $\Phi \in H_0^1(U)$.

*Radial separation.* On $W_{\rho,1;\boldsymbol{\alpha},0}^d = \{s\omega : s \in (\rho, 1),\, \omega \in \Sigma\}$ with measure $s^{d-1}\,ds\,d\omega$, substituting $f(s) = s^{-(d-1)/2} v(s)$ yields the unitary equivalence between the radial operator and $L_\nu = -d^2/ds^2 + (\nu^2 - 1/4)s^{-2}$ on $L^2((\rho, 1), ds)$, where $\nu^2 = \eta(\eta + d - 2) + ((d-2)/2)^2 = (\eta + b)^2$, i.e., $\nu = \eta + b \ge 1/2$.
- For $\rho = 0$, the radial eigenfunctions $f_{\nu,s}(r) = c_{\nu,s}\, r^{1-d/2} J_\nu(j_{\nu,s} r)$ form a complete orthonormal basis of $L^2((0, 1), r^{d-1}\,dr)$ by the Fourier–Bessel theorem (since $\nu \ge 1/2 > -1$), with $f_{\nu,s}(r) = O(r^{\eta})$ as $r \to 0^+$ and $f_{\nu,s}(1) = 0$. A linear cutoff $\eta_\varepsilon(r)$ vanishing on $[0, \varepsilon]$ and equal to $1$ on $[2\varepsilon, 1]$ has $\int_\varepsilon^{2\varepsilon} \varepsilon^{-2} r^{2\eta} r^{d-1}\,dr = O(\varepsilon^{2\eta + d - 2}) \to 0$ (since $\eta \ge 1/2, d \ge 2$). Applying the same weak-closedness argument gives $\psi = f_{\nu,s}\Phi \in H_0^1(W)$.
- For $\rho \in (0, 1)$, $L_\nu$ is a regular Sturm–Liouville operator on $[\rho, 1]$ with smooth bounded potential and Dirichlet boundary conditions. Its eigenfunctions $v_{\nu,s} \in H_0^1(\rho, 1) \cap C^\infty([\rho, 1])$ form a complete orthonormal basis of $L^2(\rho, 1)$, so $f_{\nu,s}\Phi \in H_0^1(W)$ directly by approximating $v_{\nu,s}$ in $H_0^1(\rho, 1)$ and $\Phi$ in $H_0^1(\Sigma)$. The Dirichlet condition at $s = \rho, 1$ selects the positive roots $k_{\nu,s} > 0$ of $J_\nu(k)Y_\nu(\rho k) - Y_\nu(k)J_\nu(\rho k) = 0$.

Since each separated function $\psi$ lies in $H_0^1(W)$, is smooth on $W$, solves $-\Delta \psi = \lambda \psi$ pointwise (hence weakly against all $C_c^\infty(W)$, and therefore against all $H_0^1(W)$ by density), and the collection forms a complete orthonormal basis of $L^2(W)$, it exhausts the spectrum of $-\Delta_W^{\mathrm{D}}$ with exact multiplicities. $\square$

---

### Lemma 2 (Bessel phase bound for all real $\nu \ge 0$)

For $L > 0$ and $z \ge 0$, define
$$
G_L(z) := \frac{\sqrt{L^2 - z^2} - z\arccos(z/L)}{\pi} \quad (0 \le z \le L), \qquad G_L(z) := 0 \quad (z > L),
$$
with the convention $G_0 \equiv 0$. For $\rho \in [0, 1)$, $K > 0$, and $\mu := \rho K$, define the radial action and counting majorant
$$
A(z) := G_K(z) - G_\mu(z), \qquad [s]_< := \max(0, \lceil s \rceil - 1), \qquad q_A(z) := \bigl[A(z) + \tfrac{1}{4}\bigr]_<.
$$
Then for every real $\nu \ge 0$, every $\rho \in [0, 1)$, and every $K > 0$,
$$
\#\{s \ge 1 : \lambda_{\nu, s}(\rho) \le K^2\} \;\le\; q_A(\nu).
\tag{6}
$$

**Proof.** For $\nu \ge 0$ and $x > 0$, write $J_\nu(x) + iY_\nu(x) = M_\nu(x) e^{i\vartheta_\nu(x)}$ with $M_\nu(x) = \sqrt{J_\nu(x)^2 + Y_\nu(x)^2} > 0$ and continuous phase $\vartheta_\nu$ chosen so that $\vartheta_\nu(x) \in (-\pi/2, 0)$ for $x \in (0, 1/2]$. This branch is well-defined and continuous in $(\nu, x) \in [0, \infty) \times (0, \infty)$ because $1/2 < y_{0,1} < 1 < j_{0,1}$ and both $j_{\nu,1}$ and $y_{\nu,1}$ are strictly increasing in $\nu \ge 0$ (DLMF §10.21(iv), eq. 10.21.17, https://dlmf.nist.gov/10.21), so $J_\nu(x) > 0$ and $Y_\nu(x) < 0$ on $(0, 1/2]$ for all $\nu \ge 0$. To certify $1/2 < y_{0,1} < 1 < j_{0,1}$ rigorously:
- For $x \in (0, 1]$, the series $J_0(x) = \sum_{k=0}^\infty (-1)^k (x/2)^{2k}/(k!)^2$ (DLMF 10.2.2, https://dlmf.nist.gov/10.2) is strictly alternating with term-magnitude ratio $(x/2)^2/(k+1)^2 \le 1/4 < 1$, so $J_0(x) > 1 - x^2/4 \ge 3/4 > 0$ on $(0, 1]$ (and $J_0(x) > 15/16$ on $(0, 1/2]$), giving $j_{0,1} > 1$.
- Setting $n = 0$ in DLMF 10.8.1 (https://dlmf.nist.gov/10.8) and writing $\psi(k + 1) = -\gamma + H_k$ (with $H_0 = 0$ and $H_k = \sum_{j=1}^k 1/j$ for $k \ge 1$, $\gamma$ Euler's constant) yields
  $$
  Y_0(x) = \frac{2}{\pi}\left[\left(\ln\frac{x}{2} + \gamma\right)J_0(x) + \sum_{k=1}^\infty \frac{(-1)^{k-1} H_k\,(x/2)^{2k}}{(k!)^2}\right].
  $$
  For $x \in (0, 1/2]$, $\ln(x/2) + \gamma \le -\ln 4 + \gamma < -4/5$ (certified in `flint.arb`: $-0.809078\ldots < -0.8$), so $(\ln(x/2) + \gamma)J_0(x) < (-4/5)(15/16) = -3/4$. The harmonic series is strictly alternating with term-magnitude ratio $\frac{H_{k+1}}{H_k}\frac{(x/2)^2}{(k+1)^2} \le \frac{3/2}{64} < 1$ (since $H_{k+1}/H_k = 1 + 1/((k+1)H_k) \le 3/2$), hence is strictly less than its $k = 1$ term $(x/2)^2 \le 1/16$. Thus $Y_0(x) < \frac{2}{\pi}(-3/4 + 1/16) = -\frac{11}{8\pi} < 0$ on $(0, 1/2]$, giving $y_{0,1} > 1/2$; finally `flint.arb` verifies $Y_0(1) = 0.088256\ldots > 0$, so $y_{0,1} < 1 < j_{0,1}$.

Moreover, for each fixed $\nu \ge 0$, $\lim_{x \to 0^+} Y_\nu(x)/J_\nu(x) = -\infty$, so $\vartheta_\nu(0^+) = -\pi/2$.

By DLMF 10.5.2 (https://dlmf.nist.gov/10.5), $J_{\nu+1}(x)Y_\nu(x) - J_\nu(x)Y_{\nu+1}(x) = 2/(\pi x)$. Substituting the derivative recurrence $\mathcal{C}_\nu'(x) = -\mathcal{C}_{\nu+1}(x) + (\nu/x)\mathcal{C}_\nu(x)$ (DLMF 10.6.2, https://dlmf.nist.gov/10.6) gives the equivalent Wronskian $J_\nu(x)Y_\nu'(x) - J_\nu'(x)Y_\nu(x) = 2/(\pi x)$, and hence
$$
\vartheta_\nu'(x) = \frac{2}{\pi x M_\nu(x)^2} > 0.
$$
By Nicholson's integral (DLMF 10.9.30, https://dlmf.nist.gov/10.9) and the integral representation $K_0(u) = \int_0^\infty e^{-u\cosh s}\,ds$ (DLMF 10.32.9, https://dlmf.nist.gov/10.32), for every $\nu \ge 0$ and $x > \nu$, since $\sinh t > t$ for all $t > 0$ and $K_0$ is positive and strictly decreasing on $(0, \infty)$,
$$
M_\nu(x)^2
= \frac{8}{\pi^2}\int_0^\infty K_0(2x\sinh t)\cosh(2\nu t)\,dt
< \frac{8}{\pi^2}\int_0^\infty K_0(2xt)\cosh(2\nu t)\,dt.
$$
Evaluating the right-hand side by Tonelli's theorem and the substitution $u = 2x\sinh s$,
$$
\int_0^\infty K_0(2xt)\cosh(2\nu t)\,dt
= \int_0^\infty \frac{2x\cosh s}{4x^2\cosh^2 s - 4\nu^2}\,ds
= \int_0^\infty \frac{du}{u^2 + 4(x^2 - \nu^2)}
= \frac{\pi}{4\sqrt{x^2 - \nu^2}},
$$
which gives
$$
M_\nu(x)^2 < \frac{2}{\pi\sqrt{x^2 - \nu^2}} \qquad \text{and hence} \qquad \vartheta_\nu'(x) > \frac{\sqrt{x^2 - \nu^2}}{x} = \pi\,\partial_x G_x(\nu) \qquad (\nu \ge 0,\; x > \nu).
\tag{7}
$$
*(This gives a 3-line self-contained proof of the phase-derivative bound cited in Li 2026 from Horsley 2017.)*

Define $\delta_\nu(x) := G_x(\nu) - \vartheta_\nu(x)/\pi$ for $x > 0$. It is continuous on $(0, \infty)$, satisfies $\delta_\nu'(x) = -\vartheta_\nu'(x)/\pi < 0$ for $0 < x < \nu$ and $\delta_\nu'(x) < 0$ for $x > \nu$ by (7), hence is strictly decreasing on $(0, \infty)$, with $\lim_{x \to 0^+}\delta_\nu(x) = 1/2$. By Hankel's asymptotic expansion with remainder bound (DLMF 10.17.2–4, 10.17.13–14, https://dlmf.nist.gov/10.17),
$$
J_\nu(x) + iY_\nu(x) = \sqrt{\frac{2}{\pi x}}\,e^{i(x - \nu\pi/2 - \pi/4)}\bigl(1 + R_1^+(\nu, x)\bigr),
$$
with $\sup_{\nu \in [0, N]} |R_1^+(\nu, x)| \to 0$ as $x \to \infty$ for every fixed $N > 0$. Thus $k_\nu := \lim_{x\to\infty}\frac{\vartheta_\nu(x) - (x - \nu\pi/2 - \pi/4)}{2\pi} \in \mathbb{Z}$ is continuous on $[0, \infty)$ (take $x_N$ so that $\sup_{\nu \in [0, N]} |R_1^+(\nu, x_N)| < 1/2$), hence constant. At $\nu = 1/2$, $J_{1/2}(x) + iY_{1/2}(x) = \sqrt{2/(\pi x)}(\sin x - i\cos x) = \sqrt{2/(\pi x)}\,e^{i(x - \pi/2)}$, so $\vartheta_{1/2}(x) = x - \pi/2$ and $k_{1/2} = 0$. Therefore $\vartheta_\nu(x)/\pi = x/\pi - \nu/2 - 1/4 + o(1)$ as $x \to \infty$ for every $\nu \ge 0$. Since $G_x(\nu) = x/\pi - \nu/2 + O(x^{-1})$, we obtain $\lim_{x\to\infty}\delta_\nu(x) = 1/4$, and consequently
$$
\frac{1}{4} < \delta_\nu(x) < \frac{1}{2} \qquad \text{for all } \nu \ge 0,\; x > 0.
\tag{8}
$$
- **If $\rho = 0$**: the zeros $j_{\nu, s}$ ($s \ge 1$) of $J_\nu(x) = M_\nu(x)\cos\vartheta_\nu(x)$ satisfy $\vartheta_\nu(j_{\nu, s}) = (s - 1/2)\pi$. If $j_{\nu, s} \le K$, then by monotonicity of $x \mapsto G_x(\nu)$ and (8), $s - 1/4 = (s - 1/2) + 1/4 < G_{j_{\nu, s}}(\nu) \le G_K(\nu) = A(\nu)$, so $s < A(\nu) + 1/4$, i.e., $s \le q_A(\nu)$.
- **If $\rho \in (0, 1)$**: $J_\nu(k)Y_\nu(\rho k) - Y_\nu(k)J_\nu(\rho k) = -M_\nu(k)M_\nu(\rho k)\sin(\vartheta_\nu(k) - \vartheta_\nu(\rho k))$. By Nicholson's integral, $M_\nu(s)^2$ is strictly decreasing in $s > 0$, so $\frac{d}{dk}[\vartheta_\nu(k) - \vartheta_\nu(\rho k)] = \frac{2}{\pi k}(M_\nu(k)^{-2} - M_\nu(\rho k)^{-2}) > 0$. Since $\vartheta_\nu(k) - \vartheta_\nu(\rho k)$ increases continuously from $0$ (as $k \to 0^+$) to $+\infty$ (as $k \to \infty$), its positive zeros $k_{\nu, s}$ solve $\vartheta_\nu(k_{\nu, s}) - \vartheta_\nu(\rho k_{\nu, s}) = s\pi$. Thus the inclusive count at $K^2$ is $\lfloor (\vartheta_\nu(K) - \vartheta_\nu(\mu))/\pi \rfloor$. By (8),
  $$
  \frac{\vartheta_\nu(K) - \vartheta_\nu(\mu)}{\pi} = A(\nu) + \delta_\nu(\mu) - \delta_\nu(K) < A(\nu) + \frac{1}{4},
  $$
  which implies $\lfloor (\vartheta_\nu(K) - \vartheta_\nu(\mu))/\pi \rfloor \le \lceil A(\nu) + 1/4 \rceil - 1 = q_A(\nu)$. $\square$

---

### Lemma 3 (Elementary properties of the radial action and its inverse)

Fix $K > 0$, $\rho \in [0, 1)$, and $\mu = \rho K$. Let $T := A(0) = (K - \mu)/\pi$ and $y_* := A(\mu) = G_K(\mu) \in (0, T]$ (with $y_* = T$ when $\rho = 0$). Then:
1. $A$ is continuous on $[0, \infty)$, vanishes on $[K, \infty)$, and is strictly decreasing on $[0, K]$ with derivative $A'(z) = -\frac{1}{\pi}\arccos(z/K)$ on $[\mu, K]$ and $A'(z) = -\frac{1}{\pi}(\arccos(z/K) - \arccos(z/\mu)) = -\frac{1}{\pi}(\arcsin(z/\mu) - \arcsin(z/K))$ on $[0, \mu]$.
2. $A$ is strictly concave on $[0, \mu]$ (when $\rho > 0$) and strictly convex on $[\mu, K]$.
3. Let $H_A : [0, \infty) \to [0, K]$ be the inverse of $A|_{[0, K]}$ on $[0, T]$, extended by $H_A(y) = 0$ for $y > T$. For any $a \in [0, K)$, set $y_0 := A(a) \in (0, T]$ and $h(y) := (H_A(y) - a)_+$. Then $h$ is continuous, nonnegative, nonincreasing on $[0, \infty)$, strictly decreasing on $[0, y_0]$ with $h(0) = K - a$ and $h(y) = 0$ for $y \ge y_0$, **convex** on $[0, \min(y_*, y_0)]$ (and on all of $[0, \infty)$ whenever $\rho = 0$ or $y_0 \le y_*$), and **concave** on $[\min(y_*, y_0), y_0]$.
4. *(Stochastic dominance on the concave branch.)* When $\rho \in (0, 1)$, for all $0 \le a < z \le \mu$,
   $$
   \frac{A(z) - y_*}{A(a) - y_*} \le \sqrt{\frac{\mu^2 - z^2}{\mu^2 - a^2}}, \qquad\text{and hence}\qquad
   z - a \le (\mu - a)\sqrt{1 - \left(\frac{A(z) - y_*}{A(a) - y_*}\right)^2}.
   \tag{9}
   $$
5. *(Integral lower bound on the convex branch.)* For all $\mu \le z \le K$,
   $$
   \int_z^K G_K(t)\,dt \ge \frac{\pi}{8}\,G_K(z)\,(K - z).
   \tag{10}
   $$
6. *(Action difference lower bounds.)* When $\rho \in (0, 1)$ and $0 \le a < z \le \mu$,
   $$
   A(a) - A(z) > \frac{A(a)}{2}\cdot\frac{K}{\mu}\cdot\frac{(z - a)(z + a)}{(K - a)(K + a)},
   \tag{11}
   $$
   and
   $$
   \frac{\mu^2 - a^2}{K^2 - \mu^2} \le \frac{A(a)^2}{y_*^2} - 1.
   \tag{12}
   $$

**Proof.**
(1)–(2): Direct differentiation gives $G_L'(z) = -\frac{1}{\pi}\arccos(z/L)$ and $G_L''(z) = \frac{1}{\pi\sqrt{L^2 - z^2}} > 0$ on $(0, L)$. For $z \in (0, \mu)$, $A''(z) = \frac{1}{\pi}\bigl((K^2 - z^2)^{-1/2} - (\mu^2 - z^2)^{-1/2}\bigr) < 0$; for $z \in (\mu, K)$, $A''(z) = G_K''(z) > 0$.

(3): Since $A$ is strictly decreasing, $H_A$ is strictly decreasing on $[0, T]$, with $H_A'(y) = 1/A'(H_A(y)) < 0$ on $(0, T)$ and $H_A''(y) = -A''(H_A(y))/(A'(H_A(y)))^3$, which has the same sign as $A''(H_A(y))$. Thus $H_A$ is strictly convex on $[0, y_*]$ and strictly concave on $[y_*, T]$. When $\rho = 0$ or $y_0 \le y_*$, the right derivative $h'_+$ equals $H_A' < 0$ (strictly increasing) on $(0, y_0)$ and $0$ on $[y_0, \infty)$, so $h'_+$ is nondecreasing on $(0, \infty)$ and $h$ is convex on $[0, \infty)$. When $0 < \rho < 1$ and $y_0 > y_*$, $h$ is convex on $[0, y_*]$ and concave on $[y_*, y_0]$.

(4): For $t \in (0, \mu)$, write
$$
g(t) := \frac{-A'(t)}{t} = \frac{\arcsin(t/\mu) - \arcsin(t/K)}{\pi t} = \frac{1}{\pi}\int_{1/K}^{1/\mu} \frac{dw}{\sqrt{1 - t^2 w^2}},
\qquad g_{\mathrm{qc}}(t) := \frac{1}{\sqrt{\mu^2 - t^2}}.
$$
Substituting $w = r/\mu$ ($r \in [\rho, 1]$) gives
$$
\frac{g(t)}{g_{\mathrm{qc}}(t)} = \frac{1}{\pi}\int_\rho^1 \sqrt{\frac{1 - (t/\mu)^2}{1 - (t/\mu)^2 r^2}}\,dr.
$$
For every $r \in [\rho, 1)$ and $v = t/\mu \in (0, 1)$, $\frac{1 - v^2}{1 - v^2 r^2} = 1 - \frac{v^2(1 - r^2)}{1 - v^2 r^2}$ is strictly decreasing in $v$, so $t \mapsto g(t)/g_{\mathrm{qc}}(t)$ is strictly decreasing on $(0, \mu)$. Therefore, for $0 \le a < z < \mu$ (and trivially at $z = \mu$), the ratio of weighted averages satisfies
$$
\frac{A(z) - y_*}{A(a) - A(z)} = \frac{\int_z^\mu t\,g(t)\,dt}{\int_a^z t\,g(t)\,dt}
\le \frac{\int_z^\mu t\,g_{\mathrm{qc}}(t)\,dt}{\int_a^z t\,g_{\mathrm{qc}}(t)\,dt}
= \frac{\sqrt{\mu^2 - z^2}}{\sqrt{\mu^2 - a^2} - \sqrt{\mu^2 - z^2}},
$$
which rearranges to $\frac{A(z) - y_*}{A(a) - y_*} \le \sqrt{\frac{\mu^2 - z^2}{\mu^2 - a^2}}$. Setting $p := \frac{A(z) - y_*}{A(a) - y_*} \in [0, 1]$ and $t_0 := a/\mu \in [0, 1)$, this yields $z/\mu \le \sqrt{1 - p^2 + p^2 t_0^2}$. Squaring confirms $\sqrt{1 - p^2 + p^2 t_0^2} \le t_0 + \sqrt{1 - p^2}(1 - t_0)$, since the difference of squares is $2t_0(1 - t_0)\bigl(\sqrt{1 - p^2} - (1 - p^2)\bigr) \ge 0$. Multiplying by $\mu$ gives $z - a \le (\mu - a)\sqrt{1 - p^2}$.

(5): Scaling by $K$, define $F(r) := \int_r^1 G_1(u)\,du - \frac{\pi}{8}\,G_1(r)(1 - r)$ on $[0, 1]$. Then $F(0) = \frac{1}{8} - \frac{\pi}{8}\cdot\frac{1}{\pi}\cdot 1 = 0$ and $F(1) = 0$. For $r \in [0, 1)$,
$$
F'(r) = -G_1(r) + \frac{\pi}{8}G_1(r) - \frac{\pi}{8}(1 - r)G_1'(r) = \frac{1}{8}\bigl[(1 - r)\arccos r - (8 - \pi)G_1(r)\bigr].
$$
Writing $r = \cos\alpha$ with $\alpha \in (0, \pi/2]$ (so $\pi G_1(\cos\alpha) = \sin\alpha - \alpha\cos\alpha > 0$), we obtain
$$
F'(r) = \frac{\sin\alpha - \alpha\cos\alpha}{8\pi}\bigl[\pi\,\ell(\alpha) - (8 - \pi)\bigr], \qquad \ell(\alpha) := \frac{\alpha(1 - \cos\alpha)}{\sin\alpha - \alpha\cos\alpha} = 1 + \frac{\alpha - \sin\alpha}{\sin\alpha - \alpha\cos\alpha}.
$$
Put $f(\alpha) := \alpha - \sin\alpha$ and $g(\alpha) := \sin\alpha - \alpha\cos\alpha$. Then $f(0) = g(0) = 0$, $g'(\alpha) = \alpha\sin\alpha > 0$ on $(0, \pi/2]$, and
$$
\frac{f'(\alpha)}{g'(\alpha)} = \frac{1 - \cos\alpha}{\alpha\sin\alpha} = \frac{\tan(\alpha/2)}{\alpha},
$$
which is strictly increasing on $(0, \pi/2]$ because $\frac{d}{du}\bigl(\frac{\tan u}{u}\bigr) = \frac{2u - \sin 2u}{2u^2\cos^2 u} > 0$ on $(0, \pi/4]$. By Cauchy's mean value theorem on $[0, \alpha]$, there exists $\xi \in (0, \alpha)$ with $f(\alpha)/g(\alpha) = f'(\xi)/g'(\xi) < f'(\alpha)/g'(\alpha)$, so $(f/g)'(\alpha) = \frac{g'(\alpha)}{g(\alpha)}\bigl(\frac{f'(\alpha)}{g'(\alpha)} - \frac{f(\alpha)}{g(\alpha)}\bigr) > 0$. Hence $\ell(\alpha)$ is strictly increasing on $(0, \pi/2]$ from $\lim_{\alpha\to 0^+} \ell(\alpha) = 3/2$ to $\ell(\pi/2) = \pi/2$. Since $\frac{3\pi}{2} < 8 - \pi$ (as $\pi < 16/5$) and $\frac{\pi^2}{2} > 8 - \pi$ (as $\pi > 3.14 \implies \pi^2 + 2\pi > 16.13 > 16$), $F'(r)$ changes sign exactly once on $(0, 1)$, from positive near $r = 0$ to negative near $r = 1$. With $F(0) = F(1) = 0$, it follows that $F(r) > 0$ on $(0, 1)$ and $F(r) \ge 0$ on $[0, 1]$, establishing (10) upon setting $r = z/K$.

(6): Write $A(z) = \frac{1}{\pi}\int_\mu^K \sqrt{1 - z^2/s^2}\,ds$. For $0 \le a < z \le \mu$ and $s \in [\mu, K]$, $\sqrt{1 - a^2/s^2} + \sqrt{1 - z^2/s^2} < 2\sqrt{1 - a^2/s^2} \le 2\sqrt{1 - a^2/K^2}$, so
$$
A(a) - A(z) = \frac{1}{\pi}\int_\mu^K \frac{z^2 - a^2}{s^2\bigl(\sqrt{1 - a^2/s^2} + \sqrt{1 - z^2/s^2}\bigr)}\,ds
> \frac{z^2 - a^2}{2\pi\sqrt{1 - a^2/K^2}}\int_\mu^K \frac{ds}{s^2}
= \frac{T}{2\sqrt{1 - a^2/K^2}}\cdot\frac{(z - a)(z + a)}{\mu K}.
$$
Since $A(a) = \frac{1}{\pi}\int_\mu^K \sqrt{1 - a^2/s^2}\,ds \le T\sqrt{1 - a^2/K^2}$, substituting $\frac{T}{\sqrt{1 - a^2/K^2}} \ge \frac{A(a)}{1 - a^2/K^2} = \frac{A(a)K^2}{(K - a)(K + a)}$ gives (11). For (12), every $s \in (\mu, K]$ satisfies
$$
\frac{1 - a^2/s^2}{1 - \mu^2/s^2} = \frac{s^2 - a^2}{s^2 - \mu^2} = 1 + \frac{\mu^2 - a^2}{s^2 - \mu^2} \ge 1 + \frac{\mu^2 - a^2}{K^2 - \mu^2};
$$
taking square roots and integrating over $s \in [\mu, K]$ gives $A(a) \ge y_*\sqrt{1 + \frac{\mu^2 - a^2}{K^2 - \mu^2}}$, which squares to (12). $\square$

---

### Lemma 4 (Uniform inverse-action midpoint inequality)

For every $\rho \in [0, 1)$, every $K > 0$, every $a \in [0, K)$, and every $\beta > 0$,
$$
\beta \sum_{n=1}^\infty q_A(a + n\beta) \;\le\; \sum_{m=1}^\infty \bigl(H_A(m - \tfrac{1}{4}) - a\bigr)_+ \;<\; \int_a^K A(z)\,dz.
\tag{13}
$$

*(Note: The first inequality holds for every $\beta > 0$, without any assumption on $\beta$, and the second holds strictly for all $K > 0, \rho \in [0, 1), a \in [0, K)$, with no lower bound on $T$ or $\mu$. As noted in §1, Li 2026, arXiv:2610.27707, Theorem 2.1 and Lemma 4.1, similarly applies inverse-action unit-cell quadrature at $j - 1/4$ to two-sided unit-spaced sums with $\beta = 1$, $T > 1$, $\mu \ge 1$, treating the first cell and branch-crossing cell separately.)*

**Proof.** *First inequality.* For any $z \ge 0$ and integer $m \ge 1$, since $A$ is strictly decreasing on $[0, K]$ and vanishes on $[K, \infty)$,
$$
q_A(z) \ge m \iff \lceil A(z) + \tfrac{1}{4}\rceil - 1 \ge m \iff A(z) > m - \tfrac{1}{4} \iff z < H_A(m - \tfrac{1}{4}).
$$
(If $m - 1/4 \ge T$, then $H_A(m - 1/4) = 0$ and neither condition holds for $z \ge 0$.) Summing over $n \ge 1$ and $m \ge 1$ by Tonelli's theorem, and using $[s]_< \le s$ for all $s \ge 0$,
$$
\beta \sum_{n=1}^\infty q_A(a + n\beta)
= \beta \sum_{m=1}^\infty \#\bigl\{n \ge 1 : a + n\beta < H_A(m - \tfrac{1}{4})\bigr\}
= \beta \sum_{m=1}^\infty \left[\frac{\bigl(H_A(m - \tfrac{1}{4}) - a\bigr)_+}{\beta}\right]_<
\le \sum_{m=1}^\infty \bigl(H_A(m - \tfrac{1}{4}) - a\bigr)_+.
$$

*Second inequality.* Set $y_0 := A(a) > 0$, $y_* := A(\mu)$, $h(y) := (H_A(y) - a)_+$, and $M := [y_0 + 1/4]_< = \max(0, \lceil y_0 + 1/4\rceil - 1)$. By Tonelli's theorem, $\int_a^K A(z)\,dz = \int_0^{y_0} h(y)\,dy$. Whenever $M \ge 1$, set $\tau := y_0 - (M - 1/4) \in (0, 1]$. Also define $m_1 := \max(1, \lceil y_* + 1/4\rceil)$, the least positive integer with $m_1 - 1/4 \ge y_*$. We check all mutually exclusive and exhaustive cases.

- **Case 0 ($M = 0$, i.e., $y_0 \le 3/4$).** The sum is $0$, while $\int_0^{y_0} h(y)\,dy > 0$ since $y_0 > 0$ and $h(0) = K - a > 0$.

- **Case 1 ($M \ge 1$, and either $\rho = 0$, or $y_0 \le y_*$, or $y_* \ge M + 1/4$).** *(This single 3-line case completely settles all ball multi-wedges $\rho = 0$.)* By Lemma 3(3), $h$ is convex on $[0, M + 1/4]$. Applying Jensen's inequality on each disjoint unit interval $[m - 3/4, m + 1/4]$ ($m = 1, \dots, M$, midpoint $m - 1/4$) gives
  $$
  \sum_{m=1}^M h(m - \tfrac{1}{4}) \le \int_{1/4}^{M + 1/4} h(y)\,dy \le \int_{1/4}^\infty h(y)\,dy < \int_0^\infty h(y)\,dy,
  $$
  strict because $h$ is continuous and $h(0) = K - a > 0$.

In all remaining cases, $0 < \rho < 1$, $M \ge 1$, $y_0 > y_*$ (i.e., $a < \mu$), and $y_* < M + 1/4$. We use two elementary building blocks:

> **Sublemma A (Inflection bridge / chord–Jensen–trapezoid).** Let $u \ge 1/2$, $y_* = u + \alpha$ with $\alpha \in (0, 1)$, and suppose $h$ is nonincreasing, convex on $[u - 1/2, y_*]$, and concave on $[y_*, v]$ with $v > y_*$.
> 1. *(Bridge, $v \ge u + 1$.)* $\displaystyle\int_{u - 1/2}^{u + 1} h(y)\,dy \ge h(u) + \tfrac{1}{2}h(u + 1)$.
> 2. *(Terminal crossing, $\alpha \in (0, 1/2)$, $v = u + \alpha + \gamma$ with $\gamma > 0$, $h(v) = 0$.)* $\displaystyle\int_{u - 1/2}^{v} h(y)\,dy - h(u) \ge \frac{(1 - 2\alpha)^2}{8\alpha}\bigl(h(u) - h(y_*)\bigr) - \frac{1 - 2\alpha - \gamma}{2}h(y_*)$.

*Proof of Sublemma A.*
For (1) with $\alpha \in [1/2, 1)$: Jensen on $[u - 1/2, u + 1/2] \subset [u - 1/2, y_*]$ gives $\int_{u-1/2}^{u+1/2} h \ge h(u)$, and monotonicity gives $\int_{u+1/2}^{u+1} h \ge \frac{1}{2}h(u + 1)$.
For (1) with $\alpha \in (0, 1/2)$: split $[u - 1/2, u + 1]$ into $[u - 1/2, u - \alpha]$, $[u - \alpha, u + \alpha]$, and $[u + \alpha, u + 1]$. Jensen on $[u - \alpha, u + \alpha] \subset [u - 1/2, y_*]$ gives $\int_{u-\alpha}^{u+\alpha} h \ge 2\alpha h(u)$. On $[u - 1/2, u - \alpha]$, convexity through $(u, h(u))$ and $(u + \alpha, h(y_*))$ yields $h(y) \ge h(u) + \alpha^{-1}(h(u) - h(y_*))(u - y)$; integrating gives
$$
\int_{u - 1/2}^{u - \alpha} h(y)\,dy \ge \left(\tfrac{1}{2} - \alpha\right)h(u) + \frac{1 - 4\alpha^2}{8\alpha}\bigl(h(u) - h(y_*)\bigr).
$$
On $[y_*, u + 1]$, concavity gives $\int_{y_*}^{u+1} h \ge \frac{1 - \alpha}{2}(h(y_*) + h(u + 1))$. Adding the three bounds and subtracting $h(u) + \frac{1}{2}h(u + 1)$ yields
$$
\frac{(1 - 2\alpha)^2}{8\alpha}\bigl(h(u) - h(y_*)\bigr) + \frac{\alpha}{2}\bigl(h(y_*) - h(u + 1)\bigr) \ge 0.
$$
For (2), keep the first two bounds identically and replace the third by $\int_{y_*}^v h \ge \frac{\gamma}{2}h(y_*)$ (concavity with $h(v) = 0$); summing and subtracting $h(u)$ yields the stated inequality. $\square$

> **Sublemma B (Lower-bounded terminal action inequality).** Suppose $0 < \rho < 1$, $a \in [0, \mu)$, $w \in (0, \mu - a]$, $\tau \in (0, 1/2)$ with $A(a) - A(a + w) \le \tau$, $c \in (0, 1]$, and $y_0 = A(a)$. If $\frac{c^2}{8} \ge \frac{\tau(1 - \tau)^2}{y_0}$, then $2(1 - \tau)w < c(K - a)$.

*Proof of Sublemma B.* Suppose for contradiction that $w \ge \frac{c(K - a)}{2(1 - \tau)}$. Since $\tau \in (0, 1/2)$, $c \in (0, 1]$, and $a \ge 0$, we have $4 - 4\tau - c > 2 - c \ge 1 \ge c$, so
$$
2a + w \ge 2a + \frac{c(K - a)}{2(1 - \tau)} = \frac{cK + (4 - 4\tau - c)a}{2(1 - \tau)} \ge \frac{c(K + a)}{2(1 - \tau)}.
$$
Plugging both lower bounds and $K/\mu > 1$ into (11) (with $z = a + w \in (a, \mu]$) gives
$$
\tau \ge A(a) - A(a + w) > \frac{y_0}{2}\cdot\frac{w(2a + w)}{(K - a)(K + a)} \ge \frac{y_0 c^2}{8(1 - \tau)^2} \ge \tau,
$$
a contradiction. $\square$

> **Sublemma C (Quarter-cell reserve lower bound for $y_* > 3/4$).** If $0 < \rho < 1$, $a \in [0, \mu)$, and $y_* = A(\mu) > 3/4$, then setting
> $$
> c(y_*) := 1 - \left(1 - \frac{\pi}{8}\right)\left(\frac{3}{8\sqrt{2}\,y_*}\right)^{2/3} \in (0, 1)
> $$
> (which is strictly increasing in $y_* > 3/4$), we have
> $$
> 4\int_0^{1/4} h(y)\,dy \;\ge\; (\mu - a) + c(y_*)(K - \mu) \;\ge\; c(y_*)(K - a).
> \tag{13a}
> $$

*Proof of Sublemma C.* We first show $\frac{2\sqrt{2}}{3\pi}(1 - r)^{3/2} \le G_1(r) \le \frac{1}{\pi}(1 - r)^{3/2}$ for all $r \in [0, 1]$. For the lower bound, $h_L(r) := \pi G_1(r) - \frac{2\sqrt{2}}{3}(1 - r)^{3/2}$ satisfies $h_L(1) = 0$ and, writing $r = \cos\alpha$ with $\alpha \in (0, \pi/2]$, $h_L'(r) = \sqrt{2(1 - r)} - \arccos r = 2\sin(\alpha/2) - \alpha < 0$, so $h_L(r) \ge 0$. For the upper bound, $h_U(r) := (1 - r)^{3/2} - \pi G_1(r)$ satisfies $h_U(0) = h_U(1) = 0$ and
$$
h_U'(r) = \arccos r - \frac{3}{2}\sqrt{1 - r} = \alpha\left(1 - \frac{3}{2\sqrt{2}}\cdot\frac{\sin(\alpha/2)}{\alpha/2}\right).
$$
Since $u \mapsto (\sin u)/u$ is strictly decreasing on $(0, \pi/4]$, the parenthetical factor is strictly decreasing in $r = \cos\alpha$; it equals $1 - 3/\pi > 0$ at $r = 0$ ($\alpha = \pi/2$) and approaches $1 - 3/(2\sqrt{2}) < 0$ as $r \to 1^-$ ($\alpha \to 0^+$). Hence $h_U'$ changes sign once from $+$ to $-$ on $(0, 1)$, so $h_U(r) \ge 0$ on $[0, 1]$.

Now let $a_0 := H_A(1/4)$. Because $A(K) = 0 < 1/4 < 3/4 < y_* = A(\mu)$ and $A$ is strictly decreasing on $[0, K]$, we have $a_0 \in (\mu, K)$ and $G_K(a_0) = 1/4$. The two-sided $G_1$ bound gives
$$
\frac{1}{4y_*} = \frac{G_1(a_0/K)}{G_1(\mu/K)} \ge \frac{2\sqrt{2}}{3}\left(\frac{K - a_0}{K - \mu}\right)^{3/2}
\implies \frac{K - a_0}{K - \mu} \le \left(\frac{3}{8\sqrt{2}\,y_*}\right)^{2/3} < 1
$$
(since $3/(8\sqrt{2}\cdot 3/4) = 1/(2\sqrt{2}) < 1$). By Tonelli's theorem and (10) at $z = a_0$ (where $G_K(a_0) = 1/4$),
$$
4\int_0^{1/4} h(y)\,dy
= (a_0 - a) + 4\int_{a_0}^K G_K(z)\,dz
\ge (a_0 - a) + \frac{\pi}{8}(K - a_0)
= (\mu - a) + (K - \mu) - \left(1 - \frac{\pi}{8}\right)(K - a_0),
$$
which yields the first inequality of (13a); the second follows from $\mu - a > 0$ and $c(y_*) \in (0, 1)$. $\square$

- **Case 2 ($M < m_1$).** Here $M - 1/4 < y_* < M + 1/4$ (and $m_1 \ge 2$, so $y_* > 3/4$). Put $u := M - 1/4 \ge 3/4$, $\alpha := y_* - u \in (0, 1/2)$, and $\gamma := y_0 - y_* > 0$, so $\tau = y_0 - u = \alpha + \gamma \in (\alpha, 1]$. For $1 \le m \le M - 1$ (empty if $M = 1$), $m + 1/4 \le u - 1/2 < y_*$, so Jensen on $[m - 3/4, m + 1/4]$ gives $\sum_{m=1}^{M-1} h(m - 1/4) \le \int_{1/4}^{u - 1/2} h$. By Sublemma A(2) (since $1 - 2\alpha - \gamma = 1 - \tau - \alpha$),
  $$
  \int_0^{y_0} h - \sum_{m=1}^M h(m - \tfrac{1}{4})
  \ge \int_0^{1/4} h + \frac{(1 - 2\alpha)^2}{8\alpha}\bigl(h(u) - h(y_*)\bigr) - \frac{1 - \tau - \alpha}{2} h(y_*).
  $$
  - *Subcase 2a ($1 - \tau - \alpha \le 0$):* strictly positive since $\int_0^{1/4} h > 0$.
  - *Subcase 2b ($1 - \tau - \alpha > 0$ and $\tau \ge 1/2$):* here $0 < 1 - \tau - \alpha < 1/2$, and $0 < 1/4 < 3/4 < y_* < y_0$. Since $h$ is strictly decreasing on $[0, y_0]$,
    $$
    \frac{1 - \tau - \alpha}{2}h(y_*) < \frac{1}{4}h(y_*) < \frac{1}{4}h\!\left(\tfrac{1}{4}\right) < \int_0^{1/4} h(y)\,dy.
    $$
  - *Subcase 2c ($1 - \tau - \alpha > 0$, $M \ge 2$, and $\tau \in (0, 1/2)$):* here $y_* > M - 1/4 \ge 7/4$, $y_0 = M - 1/4 + \tau \ge 7/4 + \tau > 7/4$, and $w := h(y_*) = \mu - a$ satisfies $A(a) - A(a + w) = \gamma < \tau$. By AM–GM on $\{2\tau, 1 - \tau, 1 - \tau\}$, $\tau(1 - \tau)^2 \le \frac{1}{2}(2/3)^3 = 4/27$. Certified `flint.arb` verifies $c(7/4) = 0.827393\ldots$ and $\frac{7}{32}c(7/4)^2 = 0.149752\ldots > 4/27 = 0.148148\ldots$, so $\frac{c(7/4)^2}{8} > \frac{4/27}{7/4} > \frac{\tau(1 - \tau)^2}{y_0}$. Applying Sublemma B (with $c = c(7/4)$) and Sublemma C yields
    $$
    \frac{1 - \tau - \alpha}{2}h(y_*) < \frac{1 - \tau}{2}(\mu - a) < \frac{c(7/4)}{4}(K - a) < \frac{c(y_*)}{4}(K - a) \le \int_0^{1/4} h(y)\,dy.
    $$
  - *Subcase 2d ($M = 1$, $\tau \in (0, 1/2)$, $1 - \tau - \alpha > 0$):* here $y_* = 3/4 + \alpha$, $y_0 = 3/4 + \tau$, $a_1 := H_A(3/4) \in (\mu, K)$. By Tonelli's theorem, $\int_0^{3/4} h = \frac{3}{4}(a_1 - a) + \int_{a_1}^K G_K(z)\,dz$, and $\int_{3/4}^{y_*} h \ge \alpha(\mu - a)$, $\int_{y_*}^{y_0} h \ge \frac{\gamma}{2}(\mu - a)$. Applying (10) at $z = a_1$ (where $G_K(a_1) = 3/4$) yields
    $$
    \int_0^{y_0} h - h(\tfrac{3}{4})
    \ge \frac{3\pi}{32}(K - a_1) - \frac{1}{4}(a_1 - \mu) - \frac{1 - 2\tau - 2\alpha}{4}(\mu - a).
    $$
    By convexity of $G_K$ on $[\mu, K]$ with $G_K(K) = 0$, $\frac{3}{4} = G_K(a_1) \le \frac{K - a_1}{K - \mu} G_K(\mu) = \frac{K - a_1}{K - \mu}(\frac{3}{4} + \alpha)$, giving both $a_1 - \mu \le \frac{4\alpha}{3}(K - a_1)$ and $K - a_1 \ge \frac{3}{3 + 4\alpha}(K - \mu)$. Hence
    $$
    \frac{3\pi}{32}(K - a_1) - \frac{1}{4}(a_1 - \mu) \ge \left(\frac{3\pi}{32} - \frac{\alpha}{3}\right)\frac{3}{3 + 4\alpha}(K - \mu).
    $$
    If $1 - 2\tau - 2\alpha \le 0$, we are done (since $3\pi/32 - \alpha/3 > 3\pi/32 - 1/6 > 0$). Otherwise $\alpha \in (0, 1/4)$ and $\tau \in (\alpha, 1/2 - \alpha)$. Let $D := (\mu - a)/(K - \mu) \le \rho/(1 - \rho)$, and note by (12) that $D \le \frac{K + \mu}{\mu + a}\bigl((y_0/y_*)^2 - 1\bigr)$. Parameterizing $\tau = \alpha + s(1/2 - 2\alpha)$ with $s \in [0, 1]$, we have $(1 - 2\tau - 2\alpha)/4 = (1/4 - \alpha)(1 - s)$ and $y_0/y_* = 1 + s(1/2 - 2\alpha)/(3/4 + \alpha)$. Certified `flint.arb` box subdivision in `verify.py` verifies $\frac{1 - 2\tau - 2\alpha}{4} D < (\frac{3\pi}{32} - \frac{\alpha}{3})\frac{3}{3 + 4\alpha}$ across the three exhaustive pieces:
    (i) $\rho \le 1/2$ ($D \le 1$);
    (ii) $\rho > 1/2$ and $a \ge \mu/2$ ($\frac{K+\mu}{\mu+a} < 2$);
    (iii) $\rho \in (1/2, 1)$ and $a < \mu/2$ (additionally imposing $y_0/y_* > A(\rho/2)/A(\rho)$).

    For piece (iii) (and similarly Subcase 4c(iii) below), we use the monotonicity lemma: setting $k := (1 - \rho)/\rho$ and $f_c(k) := \int_0^1 \sqrt{1 - c^2/(1 + kt)^2}\,dt = \frac{\pi}{k}(G_{1+k}(c) - G_1(c))$ (with $f_c(0) = \sqrt{1 - c^2}$), the integrand is strictly increasing in $k$ for each $t \in (0, 1]$, so for all $\rho \in [\rho_-, \rho_+] \subset (0, 1]$ and $c \in (0, 1)$,
    $$
    \frac{A(c\rho K)}{A(\rho K)} = \frac{f_c(k)}{f_1(k)} \ge \frac{f_c(k_-)}{f_1(k_+)}, \qquad k_- = \frac{1 - \rho_+}{\rho_+},\quad k_+ = \frac{1 - \rho_-}{\rho_-}.
    \tag{14}
    $$

- **Case 3 ($M \ge m_1 \ge 2$).** Put $u := m_1 - 5/4 \ge 3/4$; then $u < y_* \le u + 1 = m_1 - 1/4 \le M - 1/4 < y_0$.
  - For $1 \le m \le m_1 - 2$ (empty if $m_1 = 2$): $m + 1/4 \le u - 1/2 < y_*$, so Jensen on $[m - 3/4, m + 1/4]$ gives $\sum_{m=1}^{m_1-2} h(m - 1/4) \le \int_{1/4}^{u - 1/2} h$.
  - By Sublemma A(1) (note $y_* = u + 1$ also satisfies Case 1 of its proof), $h(u) + \frac{1}{2}h(u + 1) \le \int_{u - 1/2}^{u + 1} h$.
  - Since $h$ is concave on $[m_1 - 1/4, M - 1/4] \subset [y_*, y_0]$, the composite trapezoid rule gives $\sum_{m=m_1}^M h(m - 1/4) - \frac{1}{2}h(m_1 - 1/4) - \frac{1}{2}h(M - 1/4) \le \int_{m_1-1/4}^{M-1/4} h$.
  - By concavity on $[M - 1/4, y_0]$ with $h(y_0) = 0$, $\int_{M-1/4}^{y_0} h \ge \frac{\tau}{2}h(M - 1/4)$.

  Summing these four bounds and setting $w := h(M - 1/4) \in (0, \mu - a]$ (with $A(a) - A(a + w) = \tau$) yields
  $$
  \int_0^{y_0} h - \sum_{m=1}^M h(m - \tfrac{1}{4})
  \ge \int_0^{1/4} h - \frac{1 - \tau}{2}w.
  $$
  Note that $m_1 \ge 2$ implies $y_* > m_1 - 5/4 \ge 3/4$, so Sublemma C applies. We verify $\frac{1 - \tau}{2}w < \int_0^{1/4} h$ in four exhaustive subcases:
  - *Subcase 3a ($\tau \in [1/2, 1]$):* since $1/4 < 7/4 \le M - 1/4 < y_0$ and $h$ is strictly decreasing on $[0, y_0]$,
    $$
    \frac{1 - \tau}{2}w \le \frac{1}{4}h(M - \tfrac{1}{4}) < \frac{1}{4}h\!\left(\tfrac{1}{4}\right) < \int_0^{1/4} h(y)\,dy.
    $$
  - *Subcase 3b ($\tau \in (0, 1/2)$ and $M \ge 3$):* here $y_0 = M - 1/4 + \tau \ge 11/4 + \tau > 11/4$. Certified `flint.arb` verifies $c(3/4) = 0.696349\ldots$ and $\frac{11}{32}c(3/4)^2 = 0.166685\ldots > 4/27 = 0.148148\ldots$, so $\frac{c(3/4)^2}{8} > \frac{4/27}{11/4} > \frac{\tau(1 - \tau)^2}{y_0}$ (using AM–GM $\tau(1 - \tau)^2 \le 4/27$). Sublemma B (with $c = c(3/4)$) and Sublemma C give $\frac{1 - \tau}{2}w < \frac{c(3/4)}{4}(K - a) < \frac{c(y_*)}{4}(K - a) \le \int_0^{1/4} h$.
  - *Subcase 3c ($\tau \in (0, 1/2)$, $M = 2$, and $y_* \ge 11/10$):* here $y_0 = 7/4 + \tau$. Put $\phi(\tau) := \frac{\tau(1 - \tau)^2}{7/4 + \tau}$; differentiating gives
    $$
    \phi'(\tau) = \frac{(1 - \tau)(7 - 21\tau - 8\tau^2)}{4(7/4 + \tau)^2}.
    $$
    On $[0, 1/2]$, $7 - 21\tau - 8\tau^2$ decreases strictly from $+7$ to $-11/2$, so $\phi$ attains its unique maximum on $[0, 1/2]$ at $\tau_* := \frac{-21 + \sqrt{665}}{16} \in (0, 1/2)$. Certified `flint.arb` verifies $c(11/10) = 0.764773\ldots$ and $\phi(\tau_*) = 0.071707\ldots < c(11/10)^2 / 8 = 0.073109\ldots$. Hence Sublemma B (with $c = c(11/10)$) and Sublemma C give $\frac{1 - \tau}{2}w < \frac{c(11/10)}{4}(K - a) \le \frac{c(y_*)}{4}(K - a) \le \int_0^{1/4} h$.
  - *Subcase 3d ($\tau \in (0, 1/2)$, $M = 2$, and $y_* \in (3/4, 11/10]$):* here $m_1 = 2$, $y_0 = 7/4 + \tau \in (7/4, 9/4)$, and $a < a + w < \mu$ (as $y_* \le 11/10 < 7/4 < y_0$). By (9) at $z = a + w$, setting $p := \frac{7/4 - y_*}{7/4 + \tau - y_*}$ and $s := \sqrt{1 - p^2}$, we have $w \le s(\mu - a)$. By Sublemma C, $4\int_0^{1/4} h \ge (\mu - a) + c(y_*)(K - \mu)$, so with $D := (\mu - a)/(K - \mu) \le \rho/(1 - \rho)$ it suffices to prove
    $$
    \bigl(2(1 - \tau)s - 1\bigr)D < c(y_*).
    $$
    If $2(1 - \tau)s - 1 \le 0$, this holds trivially since $c(y_*) > 0$. Assume $2(1 - \tau)s - 1 > 0$. Writing $\Delta := 7/4 - y_* \ge 13/20$, $p = \Delta/(\Delta + \tau)$ is increasing in $\Delta$, so $s \le \sqrt{\tau(13/10 + \tau)}/(13/20 + \tau)$. Certified `flint.arb` box subdivision on $[0, 1/2]$ verifies $2(1 - \tau)\frac{\sqrt{\tau(13/10 + \tau)}}{13/20 + \tau} - 1 < 1/20$, while $c(y_*) > c(3/4) > 3/5$. Three exhaustive subcases conclude:
    - *(i) $\rho \le 9/10$:* $D \le 9$, so $(2(1 - \tau)s - 1)D < 9/20 < 3/5 < c(y_*)$.
    - *(ii) $\rho > 9/10$ and $a \ge \mu/2$:* by (12), $D = \frac{K + \mu}{\mu + a}\frac{\mu^2 - a^2}{K^2 - \mu^2} \le \frac{1 + \rho}{\frac{3}{2}\rho}((y_0/y_*)^2 - 1) < \frac{38}{27}((9/4)/(3/4))^2 - \frac{38}{27} = \frac{304}{27} < 12$, so $(2(1 - \tau)s - 1)D < 12/20 = 3/5 < c(y_*)$.
    - *(iii) $\rho \in (9/10, 1)$ and $a < \mu/2$:* by (14) (with $c = 1/2, \rho_- = 9/10, \rho_+ = 1$, so $k_- = 0, k_+ = 1/9$) and `flint.arb`, $y_0/y_* > A(\mu/2)/A(\mu) \ge f_{1/2}(0)/f_1(1/9) > 57/20$ (`2.890049... > 2.85`). Since $y_0 < 9/4$, this forces $y_* < \frac{9/4}{57/20} = \frac{15}{19} < \frac{4}{5}$, hence $\Delta = 7/4 - y_* > 19/20$ and $s < \frac{\sqrt{\tau(19/10 + \tau)}}{19/20 + \tau}$. Then $2(1 - \tau)s < 1$ because
      $$
      \left(\tfrac{19}{20} + \tau\right)^2 - 4\tau\left(\tfrac{19}{10} + \tau\right)(1 - \tau)^2
      = \left(\tfrac{19}{20} - 3\tau\right)^2 + \tau^2\left(\tfrac{16}{5} + \tfrac{2}{5}\tau - 4\tau^2\right) > 0
      $$
      on $(0, 1/2)$ (as $4\tau^2 < 1 < 16/5$), contradicting $2(1 - \tau)s - 1 > 0$.

- **Case 4 ($M \ge m_1 = 1$).** Here $y_* \le 3/4 < y_0$. The composite trapezoid rule on $[3/4, M - 1/4] \subset [y_*, y_0]$ and the concave triangle bound $\int_{M-1/4}^{y_0} h \ge \frac{\tau}{2}h(M - 1/4)$ give
  $$
  \int_0^{y_0} h - \sum_{m=1}^M h(m - \tfrac{1}{4})
  \ge \int_0^{3/4} h - \frac{1}{2}h(\tfrac{3}{4}) - \frac{1 - \tau}{2}h(M - \tfrac{1}{4}).
  $$
  - *Subcase 4a ($\tau \in [1/2, 1]$):* since $h(3/4) \ge h(M - 1/4)$, $\frac{1}{2}h(3/4) + \frac{1-\tau}{2}h(M - 1/4) \le \frac{2-\tau}{2}h(3/4) \le \frac{3}{4}h(3/4) < \int_0^{3/4} h$, strict because $h$ is strictly decreasing on $[0, 3/4]$.
  - *Subcase 4b ($M \ge 2$ and $\tau \in (0, 1/2)$):* let $a_1 := H_A(3/4) \in (a, \mu]$ and $w := h(M - 1/4) \in (0, \mu - a]$. By Tonelli's theorem and concavity of $A$ on $[a_1, \mu]$ (where $A(a_1) = 3/4, A(\mu) = y_* \ge 0$),
    $$
    \int_0^{3/4} h - \frac{1}{2}h(\tfrac{3}{4})
    = \frac{1}{4}(a_1 - a) + \int_{a_1}^\mu A(z)\,dz + \int_\mu^K G_K(z)\,dz
    > \frac{1}{4}(a_1 - a) + \frac{3}{8}(\mu - a_1)
    \ge \frac{1}{4}(\mu - a).
    $$
    Meanwhile, by (9) with $z = a + w$ and $p := \frac{y_0 - \tau - y_*}{y_0 - y_*} = 1 - \frac{\tau}{y_0 - y_*}$, since $y_0 - y_* = M - 1/4 + \tau - y_* \ge 1 + \tau$ (as $M \ge 2, y_* \le 3/4$), we have $p \ge \frac{1}{1 + \tau}$ and thus
    $$
    \frac{1 - \tau}{2}w \le \frac{1 - \tau}{2}\sqrt{1 - p^2}\,(\mu - a) \le \frac{1 - \tau}{2(1 + \tau)}\sqrt{2\tau + \tau^2}\,(\mu - a) < \frac{1}{4}(\mu - a),
    $$
    where the last inequality is equivalent to $(1 + \tau)^2 - 4\tau(2 + \tau)(1 - \tau)^2 = (1 - 3\tau)^2 + 4\tau^2(1 - \tau^2) > 0$, true for all $\tau \in (0, 1/2)$.
  - *Subcase 4c ($M = 1$ and $\tau \in (0, 1/2)$):* here $y_0 = 3/4 + \tau \in (3/4, 5/4)$, $y_* \in (0, 3/4]$, and $a_1 = H_A(3/4) \in (a, \mu]$. Using Tonelli's theorem, concavity of $A$ on $[a_1, \mu]$, and (10) at $z = \mu$,
    $$
    \int_0^{3/4} h - \left(1 - \frac{\tau}{2}\right)h(\tfrac{3}{4})
    = \int_{a_1}^\mu A(z)\,dz + \int_\mu^K G_K(z)\,dz - \left(\frac{1}{4} - \frac{\tau}{2}\right)(a_1 - a)
    $$
    $$
    \ge \left(\frac{3}{8} + \frac{y_*}{2}\right)(\mu - a_1) + \frac{\pi}{8}y_*(K - \mu) - \left(\frac{1}{4} - \frac{\tau}{2}\right)(a_1 - a).
    $$
    By (9) with $p := \frac{3/4 - y_*}{3/4 + \tau - y_*}$ and $s := \sqrt{1 - p^2}$, we have $a_1 - a \le s(\mu - a)$ and $\mu - a_1 \ge (1 - s)(\mu - a)$, so it suffices that
    $$
    C(y_*, \tau)\,D < \frac{\pi}{8}y_*, \qquad C(y_*, \tau) := \left(\tfrac{1}{4} - \tfrac{\tau}{2}\right)s - \left(\tfrac{3}{8} + \tfrac{y_*}{2}\right)(1 - s), \quad D := \frac{\mu - a}{K - \mu}.
    $$
    Certified `flint.arb` box subdivision in `verify.py` verifies:
    - *(3a)* $C(y_*, \tau) < 0$ for all $(y_*, \tau) \in [0, 2/5] \times [0, 1/2]$;
    - *(3b1)* $C(y_*, \tau) < \frac{\pi}{8}y_*$ for all $(y_*, \tau) \in [2/5, 3/4] \times [0, 1/2]$, covering $\rho \le 1/2$ (where $D \le 1$);
    - *(3b2)* $\frac{15}{8}C_+(y_*, \tau)\bigl((y_0/y_*)^2 - 1\bigr) < \frac{\pi}{8}y_*$ for all $(y_*, \tau) \in [2/5, 3/4] \times [0, 1/2]$, covering $\rho > 1/2, a \ge \frac{3}{5}\mu$ (where by (12), $D \le \frac{1+\rho}{1.6\rho}((y_0/y_*)^2 - 1) < \frac{15}{8}((y_0/y_*)^2 - 1)$);
    - *(3b3)* $C_+(y_*, \tau)\min\!\bigl(\frac{\rho}{1-\rho},\, \frac{1+\rho}{\rho}((y_0/y_*)^2 - 1)\bigr) < \frac{\pi}{8}y_*$ on $\rho \in [1/2, 1), (y_*, \tau) \in [2/5, 3/4] \times [0, 1/2]$ subject to $y_0/y_* \ge f_{3/5}(k_-)/f_1(k_+)$ by (14), covering $\rho > 1/2, a < \frac{3}{5}\mu$.

This exhausts all cases and completes the proof of (13). $\square$

---

### Lemma 5 (Multi-wedge angular lifting)

For all integers $m \ge 1$ and $\delta \ge 0$, set $d := 2m + \delta \ge 2$ and $b := (d - 2)/2$, and let $c_k^{(m,\delta)}$ be defined by (5). Then for every $z \in \mathbb{R}$,
$$
\Psi_{m,\delta}(z) := \sum_{k=0}^\infty c_k^{(m,\delta)}\,\frac{(z - b - k)_+^m}{m!} \;\le\; \frac{z_+^{d-1}}{2^{m-1}(d - 1)!}.
\tag{15}
$$

**Proof.** We induct on $(m, \delta)$ from the base case $(m, \delta) = (1, 0)$ ($d = 2, b = 0, c_k^{(1,0)} = \delta_{k,0}$), where $\Psi_{1,0}(z) = z_+ = \frac{z_+^1}{2^0 \cdot 1!}$.

- *Step $(m, \delta) \mapsto (m, \delta + 1)$ ($d \mapsto d + 1$, $b \mapsto b + 1/2$).* Since $(1 - u)^{-1} = \sum_{j=0}^\infty u^j$, we have $c_k^{(m,\delta+1)} = \sum_{j=0}^k c_{k-j}^{(m,\delta)}$, so
  $$
  \Psi_{m,\delta+1}(z) = \sum_{j=0}^\infty \Psi_{m,\delta}\!\left(z - \tfrac{1}{2} - j\right)
  \le \frac{1}{2^{m-1}(d-1)!}\sum_{j=0}^\infty \left(z - \tfrac{1}{2} - j\right)_+^{d-1}.
  $$
  Because $d - 1 \ge 1$, $t \mapsto t_+^{d-1}$ is convex on $\mathbb{R}$. Jensen's inequality on each disjoint unit interval $[z - 1 - j, z - j]$ (midpoint $z - 1/2 - j$) yields
  $$
  \sum_{j=0}^\infty \left(z - \tfrac{1}{2} - j\right)_+^{d-1} \le \int_{-\infty}^z t_+^{d-1}\,dt = \frac{z_+^d}{d},
  $$
  giving $\Psi_{m,\delta+1}(z) \le \frac{z_+^d}{2^{m-1} d!}$.

- *Step $(m, \delta) \mapsto (m + 1, \delta)$ ($d \mapsto d + 2$, $b \mapsto b + 1$).* Since $(1 - u^2)^{-1} = \sum_{j=0}^\infty u^{2j}$ and $\frac{x_+^{m+1}}{(m+1)!} = \int_{-\infty}^x \frac{t_+^m}{m!}\,dt$, Tonelli's theorem and the inductive hypothesis yield
  $$
  \Psi_{m+1,\delta}(z) = \sum_{j=0}^\infty \int_{-\infty}^{z - 1 - 2j} \Psi_{m,\delta}(t)\,dt
  \le \frac{1}{2^{m-1} d!}\sum_{j=0}^\infty (z - 1 - 2j)_+^d.
  $$
  Because $d \ge 2$, $t \mapsto t_+^d$ is convex on $\mathbb{R}$. Jensen's inequality on each disjoint length-2 interval $[z - 2 - 2j, z - 2j]$ (midpoint $z - 1 - 2j$) yields
  $$
  \sum_{j=0}^\infty (z - 1 - 2j)_+^d \le \frac{1}{2}\int_{-\infty}^z t_+^d\,dt = \frac{z_+^{d+1}}{2(d + 1)},
  $$
  giving $\Psi_{m+1,\delta}(z) \le \frac{z_+^{d+1}}{2^m (d + 1)!}$. $\square$

---

## 3. Proof of Theorem 1

### Step 1: Strict Pólya bound (2) for $q = 0$

Scale to $R = 1$, $r = \rho \in [0, 1)$, $K = \sqrt{E} > 0$, $\mu = \rho K$. By Lemmas 1 and 2,
$$
N_D(W_{\rho,1;\boldsymbol{\alpha},0}^d; K^2) \le \sum_{k=0}^\infty c_k^{(m,\delta)} \sum_{n_1, \dots, n_m \ge 1} q_A\!\left(b + k + \sum_{j=1}^m n_j\beta_j\right).
$$
If $K \le b$, every angular order satisfies $\nu > b \ge K$, so $A(\nu) = q_A(\nu) = 0$ and $N_D = 0 < L_{0,d}^{\mathrm{sc}}|W|K^d$. Assume now $K > b$.

Apply Lemma 4 to the innermost sum over $n_m$ (with $a = b + k + \sum_{j=1}^{m-1} n_j\beta_j$), obtaining
$$
\sum_{n_m=1}^\infty q_A\!\left(a + n_m\beta_m\right) \le \frac{1}{\beta_m}\int_a^K A(z)\,dz,
$$
with **strict** inequality whenever $a < K$. Now integrate repeatedly over $n_{m-1}, \dots, n_1$: for any continuous, nonnegative, nonincreasing function $B$ on $[0, K]$ vanishing on $[K, \infty)$, any $a' \ge 0$, and any $\beta > 0$, $\beta B(a' + n\beta) \le \int_{a' + (n-1)\beta}^{a' + n\beta} B(x)\,dx$, so $\sum_{n=1}^\infty B(a' + n\beta) \le \beta^{-1}\int_{a'}^K B(x)\,dx$ (strict whenever $B(a') > 0$). By induction using $\int_w^K \frac{(z - w)^{p-1}}{(p-1)!}A(z)\,dz$ integrated from $a'$ to $K$ equals $\int_{a'}^K \frac{(z - a')^p}{p!}A(z)\,dz$, we obtain
$$
\sum_{n_1,\dots,n_m \ge 1} q_A\!\left(b + k + \sum_{j=1}^m n_j\beta_j\right)
\le \left(\prod_{j=1}^m \beta_j^{-1}\right)\int_{b+k}^K \frac{(z - b - k)^{m-1}}{(m - 1)!}\,A(z)\,dz.
$$
Is this inequality strict for $k = 0$? If $b + \sum_{j=1}^{m-1}\beta_j < K$, then the innermost Lemma 4 step at $(n_1, \dots, n_{m-1}) = (1, \dots, 1)$ is strict; if $b + \sum_{j=1}^{m-1}\beta_j \ge K$, then the left-hand side at $k = 0$ is $0$, while the right-hand side is strictly positive because $b < K$ and $A > 0$ on $[b, K)$. Since $c_0^{(m,\delta)} = 1$, summing over $k \ge 0$ yields the **strict** bound
$$
N_D(W_{\rho,1;\boldsymbol{\alpha},0}^d; K^2) < \left(\prod_{j=1}^m \beta_j^{-1}\right)\int_0^K A(z)\,\Psi_{m,\delta}'(z)\,dz.
$$
*(Note: for $m = 1$, $\Psi_{1,\delta}'(z) = \sum_{b+k \le z} c_k^{(1,\delta)}$ a.e., and $\Psi_{m,\delta}$ is absolutely continuous with $\Psi_{m,\delta}(0) = 0$ for all $m \ge 1$.)* Let $\nu_A := -A' \ge 0$ on $(0, K)$ (note $A$ is absolutely continuous on $[0, K]$ with $A(K) = 0$). Integrating by parts twice and invoking Lemma 5 gives
$$
\int_0^K A(z)\,\Psi_{m,\delta}'(z)\,dz
= \int_0^K \nu_A(z)\,\Psi_{m,\delta}(z)\,dz
\le \frac{1}{2^{m-1}(d - 1)!}\int_0^K \nu_A(z)\,z^{d-1}\,dz
= \frac{1}{2^{m-1}(d - 2)!}\int_0^K z^{d-2} A(z)\,dz.
$$
Finally, writing $A(z) = \frac{1}{\pi}\int_\mu^K \sqrt{(1 - z^2/s^2)_+}\,ds$ and applying Tonelli's theorem, the beta integral, and Legendre's duplication formula $\Gamma(\frac{d-1}{2})\Gamma(\frac{d}{2}) = 2^{2-d}\sqrt{\pi}(d - 2)!$:
$$
\frac{1}{(d - 2)!}\int_0^K z^{d-2} A(z)\,dz
= \frac{1}{\pi(d - 2)!}\int_\mu^K s^{d-1}\left(\int_0^1 u^{d-2}\sqrt{1 - u^2}\,du\right)ds
= \frac{K^d - \mu^d}{\pi d(d - 2)!}\cdot\frac{\Gamma(\frac{d-1}{2})\Gamma(\frac{3}{2})}{2\,\Gamma(\frac{d}{2} + 1)}
= \frac{K^d - \mu^d}{2^{d+1}\,\Gamma(\frac{d}{2} + 1)^2}.
$$
Multiplying by $2^{-(m-1)}\prod_{j=1}^m \beta_j^{-1}$ gives $2^{-m}(\prod_{j=1}^m \beta_j^{-1})\frac{K^d - \mu^d}{2^d\Gamma(d/2+1)^2}$, which matches (1) for $q = 0$. Scaling back to $(r, R)$ proves (2) for $q = 0$.

### Step 2: Sub-orthant cuts ($1 \le q \le \delta$) by reflection

If a bounded open set $\Omega \subset \mathbb{R}^d$ is invariant under the reflection $x_i \mapsto -x_i$ and $\Omega_+ := \Omega \cap \{x_i > 0\}$, then $H_0^1(\Omega)$ splits orthogonally into even and odd subspaces $H_{0,e}^1(\Omega) \oplus H_{0,o}^1(\Omega)$, so $N_D(\Omega; E) = N_e(\Omega; E) + N_o(\Omega; E)$. Extending any $u \in C_c^\infty(\Omega_+)$ evenly (resp. oddly) across $\{x_i = 0\}$ yields functions in $C_c^\infty(\Omega)$ preserving the normalized Rayleigh quotient; taking closures gives isometric embeddings $H_0^1(\Omega_+) \hookrightarrow H_{0,e}^1(\Omega)$ and $H_0^1(\Omega_+) \hookrightarrow H_{0,o}^1(\Omega)$. By min–max, $N_D(\Omega_+; E) \le N_e(\Omega; E)$ and $N_D(\Omega_+; E) \le N_o(\Omega; E)$, hence $2 N_D(\Omega_+; E) \le N_D(\Omega; E)$. Since $|\Omega_+| = \frac{1}{2}|\Omega|$, applying this $q$ times to $x'_1, \dots, x'_q$ preserves the strict inequality (2).

### Step 3: All positive Riesz means (3)

For any $\sigma > 0$ and $E > 0$, Tonelli's theorem and the beta integral give
$$
R_\sigma(W; E) = \sum_{\lambda_j \le E} (E - \lambda_j)^\sigma
= \sigma\int_0^E (E - t)^{\sigma - 1} N_D(W; t)\,dt
< \sigma L_{0,d}^{\mathrm{sc}}|W|\int_0^E (E - t)^{\sigma - 1} t^{d/2}\,dt
= L_{\sigma,d}^{\mathrm{sc}}|W|\,E^{\sigma + d/2},
$$
using $\sigma B(\sigma, d/2 + 1) = \Gamma(\sigma + 1)\Gamma(d/2 + 1)/\Gamma(\sigma + 1 + d/2)$ and strictness of (2) on $(0, E)$.

### Step 4: Products (4)

Let $\Omega' \subset \mathbb{R}^k$ ($k \ge 1$) be any nonempty bounded open set with Dirichlet eigenvalues $0 < \mu_1 \le \mu_2 \le \cdots$. The Dirichlet eigenvalues of $W \times \Omega'$ are $\lambda_i(W) + \mu_j$. For any $\sigma \ge 0$ and $E > 0$, if $E \le \mu_1$ then $R_\sigma(W \times \Omega'; E) = 0 < L_{\sigma,d+k}^{\mathrm{sc}}|W \times \Omega'|E^{\sigma+(d+k)/2}$. If $E > \mu_1$, then since $\lambda_1(W) > 0$, every term with $\mu_j = E$ contributes $0$ (including at $\sigma = 0$), and every term with $\mu_j < E$ satisfies (2) or (3) strictly at cutoff $E - \mu_j > 0$, giving
$$
R_\sigma(W \times \Omega'; E) = \sum_{\mu_j < E} R_\sigma(W; E - \mu_j)
< L_{\sigma,d}^{\mathrm{sc}}|W|\sum_{j=1}^\infty (E - \mu_j)_+^{\sigma + d/2}
= L_{\sigma,d}^{\mathrm{sc}}|W|\,R_{\sigma + d/2}(\Omega'; E).
$$
Since $\sigma + d/2 \ge d/2 \ge 1$, Berezin's inequality on $\Omega'$ yields $R_{\sigma + d/2}(\Omega'; E) \le L_{\sigma + d/2, k}^{\mathrm{sc}}|\Omega'|E^{\sigma + (d+k)/2}$. Finally, $L_{\sigma,d}^{\mathrm{sc}}\,L_{\sigma + d/2, k}^{\mathrm{sc}} = L_{\sigma, d+k}^{\mathrm{sc}}$ gives (4). $\square$

---

## 4. Exact Scope, Verification, and Honest Limitations

- **What is proved:** Strict sharp semiclassical upper bounds $R_\sigma(\Omega; E) < L_{\sigma,d}^{\mathrm{sc}}|\Omega|E^{\sigma+d/2}$ for all $\sigma \ge 0$ and all $E > 0$ on every multi-wedge spherical shell or ball $W_{r,R;\boldsymbol{\alpha},q}^d$ ($d \ge 2$, $m \ge 1$, $0 \le r < R$, $\alpha_j \in (0, 2\pi]$, $0 \le q \le d - 2m$) and on every product $W_{r,R;\boldsymbol{\alpha},q}^d \times \Omega'$ with an arbitrary nonempty bounded open $\Omega' \subset \mathbb{R}^k$ ($k \ge 1$).
- **What is NOT proved:** The general problem **PC-3115** asks which exponents $0 < \sigma < 1$ satisfy the sharp bound for *every* nonempty bounded open $\Omega \subset \mathbb{R}^d$. Even for bounded *convex* sets $\Omega \subset \mathbb{R}^d$, Theorem 1.1 of Frank–Larson (arXiv:2410.04769) gives a non-numerical $\gamma_d^{\mathrm{D}} < 1$; this note does not establish an explicit numerical upper bound on $\gamma_d^{\mathrm{D}}$ over all convex sets, nor does it cover arbitrary non-separable bounded open domains.
- **Computer-assisted component:** All steps except Subcases 2d, 3d, and 4c of Lemma 4 (plus the scalar comparisons involving $c(y_*)$, $\phi(\tau_*)$, and $f_{1/2}(0)/f_1(1/9)$ in Subcases 2c, 3b, 3c, 3d, and $-\ln 4 + \gamma < -4/5$, $Y_0(1) > 0$ in Lemma 2) are purely analytic. Subcases 2d, 3d, and 4c reduce to eight explicit inequalities on compact one-, two-, and three-dimensional rational rectangles, which `verify.py` certifies rigorously via adaptive exact-`Fraction` box subdivision in `flint.arb` (zero gaps, strict margin at every leaf).
- **Independent verification:** `verify.py` also independently checks the Spherical Join Jacobi ODE over exact `Fraction`s, the generating-function identities and inductive bound $\Psi_{m,\delta}(z)$ over exact `Fraction`s up to $d = 9$, the algebraic identities in Lemmas 2–4 (including Sublemma C's $G_1$ bounds, the Case 3d polynomial identity, and the scalar comparisons in Subcases 2c, 3b, 3c, 3d), the Bessel phase bound $M_\nu(x)^2 < 2/(\pi\sqrt{x^2-\nu^2})$ and $G_{j_{\nu,s}}(\nu) > s - 1/4$, direct adversarial `flint.arb` checks of the intermediate Lemma 4 inequalities in Sublemmas A–C and Subcases 2a–2d, 3a–3d, 4a–4c (including the counterexamples showing `(K-a)/4 > int_0^{1/4} h`), the overall inverse-action inequality (13), and actual certified Dirichlet spectra and Riesz means across 16 representative domains ($d = 2$–$5$, convex/non-convex/cracked, $m = 1, 2$, $q = 0, 1$, $\rho \in [0, 0.9]$, $\sigma \in \{0, 0.01, 0.1, 0.25, 0.5, 0.75, 0.95, 1\}$).

---

## 5. Prior Issues Checked and Sources Cited

- **Prior repository issues checked (read-only):** Searches for `3115`, `PC-003115`, `Riesz means`, `Berezin`, `Polya`, `2410.04769`, and `sublinear Dirichlet` returned no prior submission for `PC-3115` (Issue `#3115` concerns `PC-90306`). Related issues (`#622`, `#670` for `PC-2808`; `#2203`, `#2461`) do not cover multi-wedge spherical shells or balls.
- **Sources opened/checked:**
  1. Oberwolfach Reports (2009), *Low Eigenvalues of Laplace and Schrödinger Operators*, https://publications.mfo.de/bitstream/handle/mfo/3107/OWR_2009_06.pdf (from problem statement; posed).
  2. R. L. Frank and S. Larson, *Semiclassical inequalities for Dirichlet and Neumann Laplacians on convex domains*, Commun. Pure Appl. Math. (2025), https://arxiv.org/abs/2410.04769 (v2 HTML consulted).
  3. R. L. Frank and S. Larson, *Riesz means asymptotics for Dirichlet and Neumann Laplacians on Lipschitz domains*, Invent. Math. 241 (2025), 999–1079, https://doi.org/10.1007/s00222-025-01352-x (preprint https://arxiv.org/abs/2407.11808 HTML consulted).
  4. R. L. Frank, S. Larson, and P. Pfeiffer, *Improved semiclassical eigenvalue estimates for the Laplacian and the Landau Hamiltonian*, https://arxiv.org/abs/2502.02388 (v1 HTML consulted).
  5. S. Larson, *On the remainder term of the Berezin inequality on a convex domain*, Proc. Amer. Math. Soc. 145 (2017), 2167–2181, https://arxiv.org/abs/1509.06705 (v3 HTML consulted for Laptev product formulation in Corollary 1.2).
  6. M. Baur and T. Weidl, *Eigenvalues of the magnetic Dirichlet Laplacian with constant magnetic field on disks in the strong field limit*, Anal. Math. Phys. 15 (2025), Article 9, https://link.springer.com/article/10.1007/s13324-024-01008-8 (from problem statement; metadata checked).
  7. N. Filonov, M. Levitin, I. Polterovich, and D. A. Sher, *Pólya's conjecture for Euclidean balls*, Invent. Math. 234 (2023), 129–169, https://link.springer.com/article/10.1007/s00222-023-01198-1 (from problem statement).
  8. N. Filonov, M. Levitin, I. Polterovich, and D. A. Sher, *Pólya's conjecture for Dirichlet eigenvalues of annuli*, https://borowiecki.dev/pdf/2505.21737 (from problem statement; abstract at https://arxiv.org/abs/2505.21737 fetched).
  9. Y. Li, *Pólya's conjecture for Dirichlet eigenvalues of spherical shells and Aharonov–Bohm annuli*, preprint (2026), https://arxiv.org/abs/2610.27707 (v1 HTML consulted).
  10. G. Dai and Y. Sun, *Quantitative Pólya inequalities for annular sectors*, preprint (2026), https://arxiv.org/abs/2610.19461 (abstract metadata checked).
  11. NIST Digital Library of Mathematical Functions (live fetched): eq. 10.2.2 (https://dlmf.nist.gov/10.2), eq. 10.5.2 (https://dlmf.nist.gov/10.5), eq. 10.6.2 (https://dlmf.nist.gov/10.6), eq. 10.8.1 (https://dlmf.nist.gov/10.8), eq. 10.9.30 (https://dlmf.nist.gov/10.9), eqs. 10.17.2–4, 10.17.13–14 (https://dlmf.nist.gov/10.17), §10.21(iv) eq. 10.21.17 (https://dlmf.nist.gov/10.21), eq. 10.32.9 (https://dlmf.nist.gov/10.32), and §18.3 (https://dlmf.nist.gov/18.3).
