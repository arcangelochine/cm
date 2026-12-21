# Notation and terminology

The book must use **one** notation throughout. Before introducing a symbol,
check it here; after introducing a new convention, record it here. When the
lecturer's notation differs from what is recorded, prefer the lecturer's only
if it is used consistently across lectures, and then update this file *and*
the chapters already written (note the change in `meta/ledger.md`).

## Initial conventions

| Object | Convention | Typst |
|--------|------------|-------|
| Scalars | lowercase Greek or Latin italic: $\alpha, x_i$ | `alpha`, `x_i` |
| Vectors | lowercase Latin, not bold, column by default: $x \in \mathbb{R}^n$ | `x in RR^n` |
| Matrices | uppercase Latin: $A \in \mathbb{R}^{m \times n}$ | `A in RR^(m times n)` |
| Entries | $a_{ij}$ or $A_{ij}$ | `a_(i j)` |
| Transpose / conj. transpose | $A^T$, $A^*$ | `A^T`, `A^*` |
| Identity | $I$ (or $I_n$) | `I_n` |
| Inner product | $x^T y$ (or $\langle x, y \rangle$ when abstract) | `x^T y`, `chevron.l x, y chevron.r` |
| Norms | $\lVert x \rVert$, $\lVert x \rVert_2$, $\lVert A \rVert_F$ | `norm(x)_2`, `norm(A)_F` |
| Iterates of an algorithm | $x_k$ (subscript); components then written $[x_k]_i$ | `x_k`, `[x_k]_i` |
| Objective function | $f : \mathbb{R}^n \to \mathbb{R}$ | `f: RR^n -> RR` |
| Gradient / Hessian | $\nabla f(x)$, $\nabla^2 f(x)$ | `nabla f(x)`, `nabla^2 f(x)` |
| Optimal point / value | $x^*$, $f^*$ | `x^*`, `f^*` |
| Machine precision | $u$ (unit roundoff); $2u$ is "machine epsilon" — confirmed by the owner, keep it even if the lecturer calls $2u$ "machine precision" | `u` |
| Floating-point rounding | $\mathrm{fl}(x)$ | `fl(x)` (from `lib.typ`) |
| Condition number | $\kappa(A)$ | `kappa(A)` |
| Canonical basis | $e_1, \dots, e_n$ ($e_i$: 1 in position $i$) | `e_1`, `e_i` |
| Matrix size | $A \in \mathbb{R}^{m \times n}$: $m$ rows, $n$ columns (lecture 1 wrote $n \times m$; book follows the textbook's $m \times n$) | `RR^(m times n)` |
| Columns / rows of $A$ | columns $a_1, \dots, a_n \in \mathbb{R}^m$, $A = [a_1, \dots, a_n]$; rows $r_1^T, \dots, r_m^T$ | `a_j`, `r_i^T` |
| Vector norms | $\lVert v \rVert_1$, $\lVert v \rVert_2$, $\lVert v \rVert_\infty$ | `norm(v)_1`, `norm(v)_oo` |
| Span / dimension | $\operatorname{span}(v_1, \dots, v_k)$, $\dim V$ | `span(...)`, `dim V` |
| Default norm | $\lVert x \rVert$ without subscript = Euclidean 2-norm | `norm(x)` |
| Eigenpairs | $(\lambda_i, v_i)$; $A = V D V^{-1}$, $D = \operatorname{diag}(\lambda_1,\dots,\lambda_n)$, rows of $V^{-1}$ = $w_i^T$; symmetric: $A = U D U^T$; extreme eigenvalues $\lambda_{\min}, \lambda_{\max}$ | `lambda_min`, `lambda_max` |
| Orthonormal columns | $U = [u_1,\dots,u_k] \in \mathbb{R}^{n \times k}$ | `U`, `u_i` |
| Outer product | $x y^T$ | `x y^T` |
| SVD | $A = U \Sigma V^T$, $\sigma_1 \ge \dots \ge \sigma_p \ge 0$, $p = \min(m,n)$; $u_i$, $v_i$ left/right singular vectors; thin: $U_0 \Sigma_0 V^T$ ($m \ge n$); rank-$r$ thin: $U_r \Sigma_r V_r^T$; $r$ = number of nonzero $\sigma_i$ | `Sigma`, `sigma_i`, `U_0`, `U_r` |
| Image / kernel | $\operatorname{Im}(A)$, $\ker(A)$ | `Im(A)`, `ker(A)` |
| Pseudo-inverse | $A^\dagger = V \Sigma^\dagger U^T$ | `A^dagger` |
| Matrix norms | $\lVert A \rVert$ (generic / induced), spectral $\lVert A \rVert_2 = \sigma_1$, Frobenius $\lVert A \rVert_F$ | `norm(A)_2`, `norm(A)_F` |
| Trace | $\operatorname{tr}(M)$ | `tr(M)` |
| Truncated SVD | $A_k = U_k \Sigma_k V_k^T = \sum_{i \le k} \sigma_i u_i v_i^T$ (target rank $k$) | `A_k`, `U_k` |
| PCA | data points as columns $x_1..x_n \in \mathbb{R}^m$, mean $\mu$, centered $\hat x_i$, $\hat A$; covariance $C = \hat A \hat A^T/(n-1)$ | `hat(A)`, `mu` |
| QR factorization | full $A = Q R$ ($Q$ $m \times m$ orthogonal, $R$ $m \times n$ upper triangular); thin $A = Q_0 R_0$ ($m \ge n$, $Q_0$ $m \times n$, $R_0$ $n \times n$); columns of $Q_0$: $q_j$ | `Q_0`, `R_0`, `q_j` |
| Householder reflector | $H_v = I - 2 v v^T / (v^T v)$; in QR: vectors $v_k$, $H_k = \operatorname{diag}(I_{k-1}, \hat H_k)$, $p = \min(m-1, n)$ steps; $\operatorname{sign}(0) = 1$ | `H_v`, `hat(H)_k`, `sign(x_1)` |
| Linear systems / LU | $A x = b$; $P A = L U$ ($L$ unit lower triangular, entries = multipliers $\ell_{ik}$; $U$ upper triangular); Gauss matrices $E_k = I - \ell_k e_k^T$; permutation matrix $P$; complete pivoting $P A Q = L U$ | `ell_(i k)`, `E_k`, `P` |
| Symmetric / SPD factorizations | $A = L D L^T$ ($L$ unit lower triangular, $D$ = pivots $d_k$); Cholesky $A = L L^T$ ($L$ lower triangular, positive diagonal); next to $L D L^T$ the Cholesky factor is $\tilde L = L D^{1/2}$; Octave `chol` gives $R = L^T$ | `L D L^T`, `tilde(L)`, `D^(1/2)` |
| Sparse matrices | $\operatorname{nnz}(A)$ number of nonzeros; $J_i(A)$ leftmost nonzero column of row $i$; envelope $\operatorname{Env}(A)$; bandwidth $p$; reordered matrix $\tilde A = P A P^T$ | `op("nnz")(A)`, `J_i (A)`, `op("Env")(A)`, `tilde(A)` |
| Least squares | $\min_x \lVert Ax-b\rVert_2$, $A \in \mathbb{R}^{m\times n}$ ($m \ge n$ when full column rank); residual $r = Ax - b$ (this sign); solution $x^*$; normal equations $A^T A x = A^T b$; QR blocks $Q = [Q_0, Q_1]$, $R = [R_0; 0]$; Vandermonde $V$, coefficients $c$ | `x^*`, `r`, `Q_1`, `V c - y` |
| Least squares via SVD | blocks $U = [U_0, U_1]$, $\Sigma = [\Sigma_0; 0]$ ($m \ge n$); in proofs $y = V^T x$, $c = U^T b$; minimum-norm solution $x^\dagger = A^\dagger b$; numerical rank with tolerance $\tau$ | `U_1`, `Sigma_0`, `x^dagger`, `tau` |
| Tikhonov regularization | parameter $\alpha > 0$, penalty $\alpha^2 \lVert x \rVert_2^2$, solution $x_\alpha$; augmented matrix $[A; \alpha I_n]$ | `alpha`, `x_alpha`, `mat(A; alpha I_n)` |
| Krylov subspaces | $\mathcal{K}_j(A, b) = \operatorname{span}(b, Ab, \dots, A^{j-1} b)$; approximations $x_j \in \mathcal{K}_j$; residual polynomial $q$ with $q(0) = 1$, $b - A x_j = q(A) b$ | `cal(K)_j (A, b)`, `x_j`, `q(A) b` |
| Arnoldi / Lanczos | basis $Q_k = [q_1, \dots, q_k]$ (nested, orthonormal); coefficients $h_{ij}$; $(k+1) \times k$ upper Hessenberg $\underline{H}_k$, top block $H_k$; $A Q_k = Q_{k+1} \underline{H}_k$; dimension index $k$ (loop index $j$) | `Q_k`, `h_(i j)`, `underline(H)_k`, `H_k` |
| GMRES | $x_k = \arg\min_{x \in \mathcal{K}_k} \lVert Ax - b\rVert_2$, $x_k = Q_k y_k$; polynomials of degree $\le k$: $\mathcal{P}_k$; $L$ = number of iterations in costs | `x_k`, `y_k`, `cal(P)_k` |
| Condition number | $\kappa(B) = \lVert B\rVert_2 \lVert B^{-1}\rVert_2 = \sigma_1(B)/\sigma_n(B)$ (def:condition-number) | `kappa(B)`, `sigma_1 (B)` |
| Conjugate gradient | $A$ SPD, $x^* = A^{-1}b$; energy norm $\lVert x\rVert_A = \sqrt{x^T A x}$; $f(x) = \tfrac12 x^T A x - b^T x$; residual $r_j = A x_j - b = \nabla f(x_j)$; search directions $d_j$ (descent directions, $d_0 = -r_0$); steps $\alpha_j > 0$, $\beta_j$; iteration index $j$; $\kappa(A) = \lambda_{\max}/\lambda_{\min}$ for SPD | `norm(x)_A`, `d_j`, `alpha_j`, `beta_j` |
| Preconditioning | preconditioner $P$ (invertible, multiplies the system): left $PAx = Pb$, right $APy = b$, $x = Py$, symmetric $PAP^T y = Pb$, $x = P^T y$; incomplete factors $\tilde L$, $\tilde U$ ($P = \tilde U^{-1}\tilde L^{-1}$; IC: $P = \tilde L^{-1}$). Replaces the $M^{-1}$ once used in ch. 9 | `P`, `tilde(L)`, `tilde(U)` |
| Eigenvalue algorithms | Schur $A = Q T Q^T$ (complex $Q T Q^*$); QR algorithm iterates $A_k = Q_k R_k$, $A_{k+1} = R_k Q_k$, accumulated $\hat Q_k = Q_0 \cdots Q_{k-1}$ (ch. 11 only; $Q_k$ there is not the Krylov basis of ch. 9) | `A_k`, `hat(Q)_k`, `T` |
| Practical QR / Ritz | Hessenberg reduction $H = Q^T A Q$ with $P_k = \operatorname{diag}(I_k, H_{v_k})$; shifts $\mu_k$, $A_k - \mu_k I = Q_k R_k$, $A_{k+1} = R_k Q_k + \mu_k I$; Givens $G_i$ on rows $i, i+1$; Ritz pairs $(\theta_i, z_i = Q_k w_i)$, eigenpairs $(\theta_i, w_i)$ of $H_k$ (Arnoldi $Q_k$, $H_k$ in sec:eig-ritz), residual $\rho_i$, tolerance $\tau$ | `mu_k`, `theta_i`, `z_i`, `w_i`, `rho_i` |
| Conditioning / stability | exact output $y = F(x)$; rounded input $\tilde x = \mathrm{fl}(x)$, $\tilde y = F(\tilde x)$; computed output $\hat y$; backward input $\hat x$; $\kappa_{\rm abs}(F, x)$, $\kappa_{\rm rel}(F, x)$; Jacobian $J_F(x)$; unit roundoff $u = 2^{-53}$, machine epsilon $\epsilon_{\rm mach} = 2u$; perturbed systems $A\tilde x^* = \tilde b$, $(A+E)\tilde x^* = b$; operation symbol $\star$ in fl$(x \star y)$ | `kappa_"abs" (F, x)`, `J_F (x)`, `hat(y)`, `epsilon_"mach"` |
| LS conditioning / error analysis | $\kappa(A) = \sigma_1/\sigma_n$ also for rectangular $A$ with full column rank; angle $\theta$ with $\cos\theta = \lVert Ax^*\rVert/\lVert b\rVert$; $\kappa_{b \to x}$, $\kappa_{A \to x}$; componentwise absolute value $\lvert a\rvert$ (vector of $\lvert a_i\rvert$); rounding factors $1+\delta_i$, backward factors $1+\eta_k$; perturbed data $\hat b$, $\hat B$; matmul error $F = \hat C - AB$ | `kappa_(b -> x)`, `abs(a)^T abs(b)`, `eta_k` |
| Optimization problems | $\min_{x \in X} f(x)$, variables $x \in \mathbb{R}^n$, objective $f$, feasible set $X$; optimal solution $x^*$, optimal value $f^*$; local minimum $\bar x$ | `min_(x in X) f(x)`, `overline(x)` |
| Models / data (ch. 13) | observations $(t_i, y_i)$, $i = 1..m$, line $c_1 t + c_2$; data points $x_1..x_m \in \mathbb{R}^n$ with labels $y_i \in \{+1,-1\}$; hyperplane $\{x : w^T x = \gamma\}$; centroids $c_1..c_k$, assignment variables $z_{ij} \in \{0,1\}$; low-rank $M \approx A B$, $A$ $m\times k$, $B$ $k\times n$ | `z_(i j)`, `gamma`, `M approx A B` |
| Level sets / optimal set (ch. 13) | level set $L(f,v) = \{x : f(x) = v\}$, sublevel set $S(f,v) = \{x : f(x) \le v\}$; optimal set $X^* = L(f, f^*) \cap X$, $x^* \in \operatorname{argmin}$; constraints $g_i(x) \le 0$, $i = 1..m$ (equality $g(x) = 0$); infimum $\inf_{x \in X} f(x)$ | `L(f, v)`, `S(f, v)`, `X^*`, `g_i (x)`, `inf_(x in X)` |
| Boxes / approximate solutions | box $[x_-, x_+]$ (endpoints may be $\pm\infty$; always closed); absolute gap $f(x) - f^*$, relative gap $(f(x) - f^*)/\lvert f^*\rvert$; $\epsilon$-optimal | `x_(-)`, `x_(+)` (parenthesized subscripts), `epsilon` |
| 1-D linear / quadratic (ch. 14) | $f(x) = b x$ ($b$ slope = linear coefficient); $f(x) = a x^2 + b x$ (+ constant $d$), $a$ curvature = quadratic coefficient; translation $z = x + s$, $s = b/(2a)$ (not $\bar x$: reserved for local minima) | `b x`, `a x^2 + b x + d`, `z = x + s` |
| Multi-objective (ch. 13) | objectives $f_1, \dots, f_k$; scalarization weight $\alpha > 0$ ($f_1 + \alpha f_2$); budgets $\beta_1, \beta_2$; ML regularization parameter $\lambda$ | `alpha`, `beta_2`, `lambda` |
| Angle / tomography (ch. 14) | $x^T y = \lVert x\rVert_2 \lVert y\rVert_2 \cos\theta$, $\theta \in [0, \pi]$; tomography $\varphi_{x,d}(\alpha) = f(x + \alpha d)$, step $\alpha$, direction $d$ (usually unit) | `cos theta`, `phi_(x, d) (alpha)` |
| Quadratic forms (Part II) | $f(x) = x^T Q x$, $Q$ always symmetric (symmetrize $(Q+Q^T)/2$); $Q = U D U^T$, eigenvectors $u_i$, $\lambda_1 \ge \dots \ge \lambda_n$ ($\lambda_{\max} = \lambda_1$, $\lambda_{\min} = \lambda_n$); rotated coordinates $z = U^T x$. Lecturer writes $Q = H \Lambda H^T$, $h_i$: book keeps $U$, $D$, $u_i$ of thm:spectral | `Q`, `u_i`, `z = U^T x` |
| Quadratic functions of n variables (opt-4 on) | $f(x) = \tfrac12 x^T Q x + q^T x$, $Q$ symmetric; translation $z = x + s$ with $Q s = q$ (lecturer: $\bar x$); split $q = q_0 + q_+$, $q_0 \in \ker(Q)$, $q_+ \in \operatorname{Im}(Q)$ (same for any $v = v_0 + v_+$); optimality condition $Q x = -q$ | `1/2 x^T Q x + q^T x`, `q_0`, `q_+` |
| Gradient method (ch. 15) | gradient $g(x) = Q x + q$, $g_k = g(x_k)$; iterates $x_k$ (index $k$, $x_0 = 0$ default); step $\alpha_k$ (exact: $\lVert g_k\rVert^2/(g_k^T Q g_k)$); $w_k = Q g_k$; tolerance $\epsilon$ ($\lVert g_k\rVert_2 \le \epsilon$); tomography shifted $\varphi(\alpha) = f(x_k - \alpha g_k) - f(x_k)$. Same method as alg:gradient-descent with $A = Q$, $b = -q$, $r = g$ | `g_k`, `alpha_k`, `w_k`, `epsilon` |
| Convergence analysis (ch. 15, opt-5) | error = absolute gap $f(x_k) - f^*$ (generic errors $e_k$: gap or distance); rate $r$, order $p$ in $\lim e_{k+1}/e_k^p = r$; $\kappa = \kappa(Q) = \lambda_{\max}/\lambda_{\min}$; smallest positive eigenvalue $\lambda_+$; a minimum $\hat x$ and distance bound $R$ in the singular case | `e_k`, `r`, `p`, `kappa`, `lambda_+`, `hat(x)` |
| One-variable minimization (ch. 16) | interval $[x_-, x_+]$, length $D = x_+ - x_-$; Lipschitz constant $L$ ($L$-Lipschitz); grid points $x_i = x_- + i h$, spacing $h$, $k$ subintervals; derivatives $f'$, $f''$; classes $C^0, C^1, C^2$; $L$-smooth = $f'$ is $L$-Lipschitz; local minimum / stationary point $\bar x$; bisection midpoints $x_k$ (iteration $k = 0,1,\dots$), tolerances $\epsilon$ on $\lvert f'\rvert$ and $\delta$ on interval length; IVT function $\phi$ | `x_(-)`, `L`, `h`, `f'(x)`, `f''(x)`, `C^1`, `overline(x)`, `delta` |
| Faster 1-D methods (ch. 16, opt-7) | quadratic model $m(x) = a x^2 + b x + c$; secant formula for new point $x$; safeguard parameter $\sigma \in (0, 1/2)$ (lecturer also said delta; $\delta$ stays the interval tolerance); second-order model $m_k(z)$ at $x_k$; Newton step $x_{k+1} = x_k - f'(x_k)/f''(x_k)$; Newton limit point $x^*$ (min or max), constants $K_1 \ge \lvert f'''\rvert$, $K_2 \le \lvert f''\rvert$, $C = K_1/(2K_2)$; convex lower model $\ell$ with minimizer $\bar x$ | `m(x)`, `sigma`, `m_k (z)`, `K_1`, `ell` |
| Several variables (ch. 17, opt-8) | gradient $\nabla f(x)$, Hessian $\nabla^2 f(x)$ (Jacobian of the gradient; mixed $\partial^2 f/(\partial x_i \partial x_j)$: first $x_j$ then $x_i$); directional derivative $\partial f/\partial d\,(x) = \nabla f(x)^T d$; partial $\partial f/\partial x_i$; first-order model $m^1_x(z) = f(x) + \nabla f(x)^T(z-x)$, second-order model $m^2_x(z)$ (superscript = order); errors $R(h)$, $R_2(h)$; displacement $h$, direction $d$; Jacobian $J_F(x)$ ($m \times n$, rows = gradients of components); classes $C^0, C^1, C^2$ as in 1-D; ball = $\{z : \lVert z - x\rVert \le r\}$ | `nabla f(x)`, `nabla^2 f(x)`, `(partial f)/(partial d) (x)`, `m^1_x (z)`, `m^2_x (z)`, `R_2 (h)`, `J_F (x)` |
| Line search (ch. 18, opt-9) | $g_k = \nabla f(x_k)$, $d_k = -g_k$, step size $\alpha_k$; tomography $\phi_k(\alpha) = f(x_k + \alpha d_k)$, $\phi_k'(0) = -\lVert g_k\rVert^2$; Armijo constant $m_1$, Wolfe constant $m_2$, $0 < m_1 < m_2 < 1$ (lecturer's names); interval $[\alpha_-, \alpha_+]$; outer tolerance $\epsilon$, inner $\epsilon'_k$; Armijo line $\ell$ | `phi'_k (alpha)` (space before the argument), `m_1`, `m_2`, `alpha_(-)`, `alpha_(+)` |
| Smoothness / strong convexity (ch. 18, opt-10) | $L$-smooth: $\lVert\nabla f(x)-\nabla f(z)\rVert \le L\lVert x-z\rVert$; strong convexity modulus $\tau$ ("$\tau$-convex": $f - \tfrac{\tau}{2}\lVert x\rVert^2$ convex); worst-case condition number $\kappa = L/\tau$; line-search expansion/reduction factor $\beta$ (lecturer: tau; renamed to free $\tau$); quadratic upper bound $u(\alpha)$ (figure only); fixed step $1/L$ | `tau`, `L`, `kappa = L \/ tau`, `beta` |
| Directions / Newton (ch. 18-19, opt-11) | fixed-step contraction factor $r(\alpha) = \max(\lvert 1-\alpha\tau\rvert, \lvert 1-\alpha L\rvert)$, best step $2/(L+\tau)$; error $e_k = x_k - x^*$; averaged Hessian $H_k = \int_0^1 \nabla^2 f(x^* + t e_k)\,dt$ (ch. 18 proof only); angle $\theta_k$ between $d_k$ and $-g_k$ (cosine positive for descent; lecturer measured from either); in ch. 19 $H_k = \nabla^2 f(x_k)$, model $m_k(z)$, Newton direction $d_k = -H_k^{-1} g_k$; Hessian Lipschitz constant $M$, $\lambda = \lambda_{\min}(\nabla^2 f(x^*))$ | `r(alpha)`, `e_k`, `cos theta_k`, `H_k`, `m_k (z)`, `M` |
| Non-differentiable / stochastic (ch. 22, opt-14) | $f$ convex; subgradient $g \in \partial f(x)$ (subdifferential $\partial f(x)$); one-sided directional derivative $f'(x; d)$; minimum-norm subgradient $g^*$; Minkowski sum $A + B$; ML: weights $w$, data count $m$, $f = \frac1m \sum_i f_i$, mini-batch $B$ of size $b$ (lecturer: $k$), mini-batch gradient $\tilde g(w)$, Cesàro average $\bar w_k$, $\mathbb{E}$; zero norm $\lVert w\rVert_0$; regularization weight $\lambda$ ($\mu$ in the Lasso example); in ch. 22 $\operatorname{sign}(0) = 0$ (stated locally; Householder keeps $\operatorname{sign}(0)=1$); opt-15: step size $\alpha_k$, record value $f_k^{\text{best}}$ at $x_k^{\text{best}}$, Polyak target margin $\delta_k$, subgradient bound $L$, $R = \lVert x_0 - x^*\rVert$; deflection $d_k$, $\gamma_k$; max form $f(x) = \max_{z \in Z} z^T A x$, maximizer $z(x)$, smoothed $f_\mu$ with $-\frac{\mu}{2}\lVert z\rVert^2$, $z_\mu(x)$, $L_\mu$, $D = \max \lVert z\rVert^2/2$; bundle $\mathcal{B}$ (not $B$: mini-batch), cutting-plane model $f_{\mathcal{B}}$, lower bound $l_k$, stability center $\bar x$, proximal weight $\mu$ (reused locally, as lecturer), sufficient-decrease $m$, predicted decrease $v_k$, aggregated subgradient $\hat g$ | `partial f(x)`, `f'(x; d)`, `g^*`, `tilde(g)(w)`, `overline(w)_k`, `EE[...]`, `norm(w)_0`, `f_k^"best"`, `f_mu (x)`, `cal(B)`, `f_cal(B) (x)`, `overline(x)`, `hat(g)` |
| Constrained optimization (ch. 23, opt-16) | $\min_{x \in X} f(x)$, candidate point $\bar x$; indicator $\iota_X$; interior $\operatorname{int}(X)$, boundary $\partial X$; tangent cone $T_X(\bar x)$ (sequences $z_i \in X$, $t_i \downarrow 0$); cone of feasible directions $F_X(\bar x)$ (step bound $\bar\epsilon$); convex hull $\operatorname{conv}(S)$, weights $\alpha$ in unit simplex; epigraph $\operatorname{epi}(f)$; constraints $g_i(x) \le 0$ ($i = 1..m$), $h_j(x) = 0$ ($j = 1..p$), vector form $g(x) \le 0$, $h(x) = 0$ ($g$ here is NOT a gradient); polyhedron $Ax \le b$, rows $a_i^T$; multipliers $\mu \in \mathbb{R}^m$ with $\nabla f(\bar x) = A^T \mu$ (lecturer's sign; $\mu$ also used locally for smoothing/proximal weight in ch. 22); elimination $A = [B\ N]$, $x = (x_B, x_N)$, reduced function $r(x_N)$ | `iota_X`, `op("int")(X)`, `partial X`, `T_X (overline(x))`, `F_X (overline(x))`, `op("conv")(S)`, `op("epi")(f)`, `A^T mu` |
| Active-set methods (ch. 25, opt-18) | QP $\min \tfrac12 x^T Q x + q^T x$ s.t. $A x \le b$ (rows $a_i^T$, $m$ constraints); KKT system $[Q\ A^T; A\ 0][x; \mu] = [-q; b]$ (sign $Q x + q + A^T \mu = 0$, so $\mu$ has opposite sign to eq:co-multipliers); range-space system $A Q^{-1} A^T \mu = -(b + A Q^{-1} q)$; null-space $x = \hat x + Z x_N$, $Z = [-B^{-1}N; I]$, reduced Hessian $Z^T Q Z$ (lecturer's matrix "D" not used); working set $W_k \subseteq \mathcal{A}(x_k)$, subproblem solution $\bar x_k$, direction $d_k = \bar x_k - x_k$, ratio-test step $\bar\alpha_k$, blocking index $i_k$; BCQP $0 \le x \le u$, index sets $L$ (lower), $U$ (upper), $F$ (free), multipliers $\lambda^l_i$, $\lambda^u_i$; gradient written $\nabla f$ (not $g$, which is a constraint) | `W_k`, `overline(x)_k`, `overline(alpha)_k`, `Q_(F F)`, `Q_(F U)`, `lambda_i^u`, `lambda_i^l` |
| Definiteness | $Q \succ 0$, $Q \succeq 0$, $Q \prec 0$, $Q \preceq 0$; indefinite has no symbol (lecturer's invented symbol not used) | `Q succ 0`, `Q succ.eq 0`, `Q prec 0`, `Q prec.eq 0` |
| Submatrix indexing | $A(k{:}m, j)$ (Octave-style, rows $k..m$ of column $j$), used in algorithms | `A(k:m, j)` |
| Cost | flops (one +, −, ×, ÷ of scalars); big-O; give the leading term with its constant | `O(n^2)` |

Operators defined in `book/lib.typ`: `argmin`, `argmax`, `rank`, `tr`, `diag`,
`span`, `cond`, `dom`, `fl`, `sign`, `Im` (image of a matrix; the kernel uses Typst's
built-in `ker`). Matrices and vectors render with square brackets.

## Terminology

Use standard English terms even if a transcript is in Italian (e.g. *fattorizzazione*
→ factorization, *condizionamento* → conditioning, *discesa del gradiente* →
gradient descent). Record any term whose choice is non-obvious below.

| Term used in the book | Avoid / synonyms | Notes |
|-----------------------|------------------|-------|
| American spelling (color, factorization, analyze) | British spelling | applies to the whole book |
| unit vector | "normal vector" (for norm 1) | vector with norm 1 |
| unit ball / unit sphere | "unit circle" for non-Euclidean norms | norm $\le 1$ / $= 1$ |
| inner product | scalar product, dot product ($v \cdot w$) | write $v^T w$ |
| canonical basis | standard basis | |
| flop | elementary / arithmetic operation | defined in sec:la-complexity |
| linear transformation, linear map | | both used, defined in sec:la-linear-maps |
| orthogonal matrix | "orthonormal matrix" | square, orthonormal columns |
| matrix with orthonormal columns | | rectangular (tall) case |
| SPD / SPSD | positive definite (alone) | symmetric positive (semi)definite |
| eigendecomposition, diagonalizable | | A = V D V^-1 |
| quadratic form | | x^T A x |
| eigenspace; algebraic / geometric multiplicity | | def:multiplicity |
| indefinite (symmetric matrix) | | eigenvalues of both signs |
| conjugate transpose $A^*$; unitary; Hermitian | $A^H$ (mentioned once) | complex case |
| singular value decomposition (SVD); singular values; left / right singular vectors | | def:svd |
| full SVD / thin SVD | economy SVD (mentioned as synonym) | def:thin-svd |
| image (range), kernel (null space); four fundamental subspaces | | sec:svd-subspaces |
| pseudo-inverse | Moore–Penrose (not used yet) | def:pseudo-inverse |
| matrix norm, induced norm, spectral norm, Frobenius norm | operator norm (not used) | sec:mn-matrix-norms |
| unitarily invariant (norm) | | also for real orthogonal factors |
| submultiplicativity | | 4th matrix-norm axiom |
| truncated SVD; low-rank approximation; Eckart–Young theorem | | sec:mn-low-rank |
| principal components; centered data; sample covariance matrix | | sec:mn-pca |
| QR factorization (full / thin); upper triangular (rectangular too) | QR decomposition (synonym, not used) | sec:qr-definition |
| Householder reflector | Householder reflection / transformation | def:householder |
| cancellation | catastrophic cancellation | sec:qr-reflect-vector; floating point not yet formalized |
| forward / backward substitution | | sec:ls-easy |
| LU factorization; Gaussian elimination; pivot; multiplier; elementary Gauss matrix | LU decomposition | sec:ls-gaussian-elimination |
| partial pivoting / complete pivoting; permutation matrix | | sec:ls-pivoting |
| machine precision $u$ (unit roundoff) | machine epsilon (= 2u, defined separately) | sec:ls-pivoting informally; def:cs-unit-roundoff |
| direct / iterative methods | | sec:ls-direct-iterative |
| backward stable | | def:cs-backward-stable |
| LDL^T factorization; Cholesky factorization, Cholesky factor | LDL decomposition, Cholesky decomposition | sec:ls-symmetric |
| sparse / dense matrix; sparsity pattern; coordinate format; fill-in | | sec:sp-sparse, def:fill-in |
| tridiagonal, bidiagonal, banded matrix; bandwidth | | def:banded |
| adjacency matrix; graph of a symmetric matrix; neighbors; degree; clique | | def:adjacency-matrix, def:matrix-graph |
| envelope | profile (not used) | def:envelope |
| elimination game; minimum degree ordering (AMD for approximate); reverse Cuthill–McKee (RCM) | | sec:sp-elimination-game, sec:sp-orderings |
| linear least squares problem; residual; full column rank; normal equations; Vandermonde matrix; orthogonal projection | least-squares (hyphen only as adjective, not used) | sec:lsq-problem, def:full-column-rank, thm:normal-equations, sec:lsq-geometry |
| minimum-norm solution; numerical rank | | thm:lsq-min-norm, def:numerical-rank |
| Tikhonov regularization; regularization parameter | ridge regression (mentioned once as synonym) | def:tikhonov |
| Krylov subspace; monomial basis | | def:krylov, sec:kr-krylov |
| iterative method; GMRES, MINRES, conjugate gradient (CG) | | sec:kr-iterative, tab:kr-methods |
| Arnoldi algorithm / decomposition; Lanczos algorithm; upper Hessenberg; breakdown, lucky breakdown; modified Gram--Schmidt; re-orthogonalization | | sec:kr-arnoldi, sec:kr-lanczos |
| Givens rotation | plane rotation | sec:kr-gmres |
| condition number | | def:condition-number |
| energy norm (A-norm); A-orthogonal (conjugate) | | def:energy-norm |
| gradient descent (steepest descent); exact line search; search direction | | sec:cg-gradient-descent |
| conjugate gradient method (CG) | | alg:cg |
| clustered eigenvalues; preconditioning, preconditioner | | sec:kr-gmres-convergence, sec:cg-preconditioning |
| left / right / symmetric preconditioning; Jacobi preconditioner; incomplete LU (ILU, ILU(0)); incomplete Cholesky | | sec:cg-preconditioning |
| Hessenberg reduction (reduction to Hessenberg form); shift, Wilkinson shift, double shift (Francis step); deflation; Ritz value / Ritz vector / Ritz pair; stable matrix (no eigenvalue with positive real part; unrelated to algorithmic stability) | | sec:eig-practical-qr, sec:eig-ritz |
| floating-point number; double / single / half precision; unit roundoff $u$ (= "machine precision" in this book); machine epsilon $\epsilon_{\rm mach} = 2u$ | lecturer: "machine precision" for 2u | sec:cs-floating-point |
| angle $\theta$ of a least squares problem; forward error / backward error (analysis); pairwise summation | | sec:cs-least-squares, sec:cs-products |
| absolute / relative error; absolute / relative condition number; well / ill conditioned; intrinsic error; (forward) stable; backward stable | | ch. 12 |
| optimization problem; objective (function); feasible set / feasible point; optimal solution = global minimum; optimal value; local minimum; constrained / unconstrained | optimum (informal only) | def:optimization-problem, def:local-minimum |
| convex set / convex function; non-convex | | def:convex |
| analytic / data-driven model; parameters fitted; loss function | | sec:mo-models |
| hyperplane; band (margin); support vectors; support vector machine (SVM); dual problem; kernel trick | margin used as synonym of band only in passing | sec:mo-svm |
| clustering; cluster; centroid; assignment variables; k-means algorithm; heuristic; reformulation | Lloyd's algorithm (not used) | sec:mo-kmeans |
| level set, sublevel set; feasible set (feasible region as synonym); feasible / infeasible point; reformulation; equality / inequality constraint; bound, box constraint; unbounded below; infimum; extended real numbers | "unfeasible" (lecturer) | sec:mo-optimization-problems |
| epsilon-optimal solution; absolute gap / relative gap; oracle (black box); adversarial function | epsilon-optimum (informal) | sec:mo-approximate |
| linear coefficient (slope); quadratic coefficient (curvature); homogeneous / non-homogeneous quadratic function; degenerate box; change of variables | | ch. 14 |
| several objectives; total order; dominance (dominates); Pareto optimal; Pareto frontier; scalarization; budgeting; portfolio, expected return, risk | multi-criteria; Pareto front (not used) | sec:mo-multi-objective |
| angle (between vectors); contour plot; tomography (lecturer's term; "restriction to a line" as synonym, once); linear function of several variables; separable (quadratic) function; homogeneous quadratic function = quadratic form; cross term; symmetrization; Rayleigh quotient; positive/negative (semi)definite, indefinite; saddle (shape), saddle point (announced) | ridge/valley (not used) | ch. 14 sec:lq-many-variables ... sec:lq-quadratic-shape |
| minimizing sequence; iterate; monotone (descent) method; gradient (of a quadratic function); stopping test / tolerance; exact step (exact line search); gradient method (Part II name; "gradient descent" in ch. 10); saddle point | steepest descent (synonym, ch. 10 only) | ch. 15, sec:lq-nonhomogeneous |
| convergence (correctness) / efficiency; error (absolute gap); convergence plot (log error vs iteration); rate of convergence, order of convergence; linear / sublinear / superlinear / quadratic convergence; tail of the run; output space / input space; dimension-independent convergence; direction of negative curvature; unboundedness test | "convergence graph", "error graph" (lecturer), "eccentricity" (lecturer's generator parameter, not used) | ch. 15 sec:gm-convergence, sec:gm-rates, sec:gm-not-pd |
| Lipschitz continuous ($L$-Lipschitz), Lipschitz constant, locally Lipschitz; grid search; lower bound; no-free-lunch theorems; global / local minimum; global optimization; unimodal; attraction basin; zeroth-order method; golden ratio search; first-order model (tangent line); derivative, incremental ratio, left/right derivative, differentiable, continuously differentiable ($C^1$), $C^2$; kink; chain rule; automatic differentiation; backpropagation; stationary point; first-order necessary condition; second-order test; intermediate value theorem; bisection (dichotomic search); invariant; $L$-smooth | basin of attraction (not used) | ch. 16 |
| model (of a function); quadratic interpolation; secant formula, secant line, secant method; method of false position; safeguard; coercive; cubic interpolation; second-order model; Newton's method; second-order methods; globally convergent, globalization; Taylor's formula with remainder; convex (1-D: $f'' \ge 0$); lower bound / upper bound; convex (lower) model; branch and bound | regula falsi (not used); interpolation with safeguard = "stabilization" (lecturer, not used) | ch. 16 sec:ov-models, sec:ov-newton, sec:ov-convexity |
| hyperparameter; dimension-independent; convergence of vectors, ball; directional derivative; partial derivative; gradient (general $f$); differentiable, first-order model, twice differentiable, second-order model; continuously differentiable ($C^1$), $C^2$; tangent hyperplane; anti-gradient; smooth (= differentiable); vector-valued function, Jacobian; Hessian, mixed derivative; automatic differentiation; stationary point (n-D); direction of negative curvature; concave; monotone gradient; convexity-preserving operations, pointwise maximum | steepest descent direction (informal only) | ch. 17 |
| line search, line search method; step size; exact line search; approximate line search; diminishing step sizes; Armijo condition; Wolfe condition, strong Wolfe condition; Armijo--Wolfe step; Armijo--Wolfe line search; backtracking line search; function evaluations vs iterations | "sufficient decrease" only in prose | ch. 18 |
| $L$-smooth (several variables); strongly convex with modulus $\tau$, $\tau$-convex; worst-case condition number; fixed step size; non-monotone method; Rosenbrock function | "strongly convex" and "$\tau$-convex" both used; "smooth" alone still = differentiable (ch. 17) | ch. 18 sec:ls-smooth, sec:ls-strong-convexity, sec:ls-fixed-step |
| descent direction; angle with the anti-gradient; Zoutendijk's theorem; Newton direction; pure Newton method; Newton's method with line search; damped phase / pure phase; unit step; mean value theorem | "Dantzig's theorem" (lecturer slip); "globalized Newton" in prose only | ch. 19, sec:ls-fixed-step |
| square root $Q^{1/2}$ (of SPD matrix); modified Newton direction, shift $\epsilon_k$, threshold $\delta$; eigenvalue clipping; modified Cholesky factorization; trust region, radius $r_k$, trust region subproblem; line search methods vs trust region methods | "hammering" the Hessian (lecturer); "cheating" | ch. 19 sec:nm-metric, sec:nm-modified, sec:nm-trust-region |
| quasi-Newton method; approximate Hessian $H_k$ (lecturer: "pseudo-Hessian"); inverse approximation $B_k = H_k^{-1}$; quasi-second-order model; quasi-Newton direction; $s_k = x_{k+1} - x_k$, $y_k = g_{k+1} - g_k$, $\rho_k = 1/(y_k^T s_k)$; secant equation, inverse secant equation; curvature condition; DFP / BFGS update; Sherman–Morrison–Woodbury formula; Dennis–Moré condition; L-BFGS, memory $k$, two-loop recursion | "second equation" (transcription of secant); Broyden class (combinations, not named); $\delta$ = scale of $B_0 = \delta I$ in ch. 20 but shift threshold in ch. 19 (lecturer uses delta for both; local meaning stated each time) | ch. 20 |
| finite differences (forward, central); deflected gradient direction; nonlinear conjugate gradient (NCG); Fletcher–Reeves (FR), Polak–Ribière (PR, PR+), Hestenes–Stiefel (HS), Dai–Yuan (DY) formulas $beta_k^"FR"$ etc.; $y_(k-1) = g_k - g_(k-1)$ in NCG formulas; restart (dynamic / periodic, period $R$); $n$-step quadratic convergence; heavy ball method, momentum (term), $alpha$, $beta$ fixed; spectral radius $rho(T)$; Gelfand's formula; accelerated gradient method (Nesterov's method), $y_k$ extrapolated point, $beta_k = (k-1)/(k+2)$; optimal (complexity); non-monotone, non-descent method | "deflection" (lecturer, used once as verb), "heavy ball gradient", "HBG" | ch. 21 (label prefix `dg-`) |
| subgradient, subdifferential; one-sided directional derivative; minimum-norm subgradient; subdifferential calculus, Minkowski sum; mini-batch, batch size, mini-batch gradient, batch method, stochastic gradient method, epoch, online learning; convergence in expectation, Cesàro average; regularization term, sparse, over-parameterized, zero norm, Lasso; oracle (value + one subgradient); lower bound (complexity); subgradient method, record value, diminishing (square-summable) step sizes, Polyak step size; deflected (conjugate) subgradient method; smoothing, smoothed function, smoothing parameter, Danskin, Huber function; cut, bundle, cutting-plane model, cutting-plane method, linear program, quadratic program; stabilization, stability center, proximal bundle method, null step, serious step, aggregated subgradient; mixed-integer optimization, structured pruning | "pseudo-gradient" (lecturer, not used); "non-differentiable" always hyphenated | ch. 22 (label prefix `nd-`) |
| constrained problem; indicator function, essential objective; epigraphical variable; empty (infeasible) feasible set; interior, boundary (closed sets only); tangent direction, tangent cone, tangent cone condition; feasible direction, cone of feasible directions; convex combination, unit simplex, convex hull; epigraph; quasiconvex; half-space, hyperplane; positive semidefinite cone; inequality / equality constraints; convex polyhedron, polytope; linear programming; multipliers; elimination of variables, reduced problem | local optimum (lecturer) = local minimum; spectrahedron (not used); pseudoconvex (not used) | ch. 23 |
| active constraint, inactive, active set $cal(A)(overline(x))$; first-order feasible direction cone $D(overline(x))$ (rows matrix $M$); constraint qualification; Slater condition; feasible descent direction; generated cone $K$, dual (polar) cone; Farkas' lemma; gradient condition; complementary slackness; KKT conditions (multipliers $lambda >= 0$ for $g$, $mu$ free for $h$, sign $nabla f + lambda^T nabla g + mu^T nabla h = 0$); Lagrangian function $L(x; lambda, mu)$; critical cone | "linearized cone" (not used); lecturer's "first-order feasible direction cone" kept | ch. 23 sec:co-active..sec:co-lagrangian |
| relaxation; Lagrangian relaxation; dual function $psi(lambda, mu)$, optimal value $psi^*$; Lagrangian dual (dual problem), primal problem, dual variables; weak / strong duality; duality gap; supergradient; primal / dual methods; shadow price; linear program (LP), simplex method, dual simplex; conic program, cone $cal(K)$, second-order (Lorentz) cone, second-order cone program, semidefinite program | "ice-cream cone" in passing | ch. 24 (label prefix `du-`) |
| KKT system; indefinite (KKT matrix); range-space / null-space approach (book names; lecturer: "Q nonsingular" / "A full rank" ways); reduced Hessian; working set; equality-constrained subproblem; ratio test; blocking constraint; primal active-set method; box-constrained quadratic program (BCQP); free / fixed variable; Cholesky update | "active set" for the guess (lecturer) -> working set; "active variables" (lecturer's code, = free variables) not used; "unfeasible" (lecturer) | ch. 25 |
| similar matrices, similarity transformation, orthogonal similarity; Schur decomposition; real Schur form; QR algorithm (not "QR iteration"); companion matrix | Schur form (also used) | ch. 11 |

## Template note

Chapter abstracts are bound as `#let chapter-abstract = [...]`, not
`#let abs`, because `abs` would shadow the absolute-value function in math.
