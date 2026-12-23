# An upper bound by the entire subadditive hull

We address the upper half of the conjecture in [Cornean, Dereziński and Ziń, §1.3](https://arxiv.org/pdf/math-ph/0511007v4) in the formulation of [PC-90696](https://github.com/OpenRSI-Foundation/physics-commons/issues/5356). The thermodynamic limit comes first. The proof does not assume subadditivity of the interacting spectrum.

## 1. Statement

Fix $\rho>0$. Use a real even $v\ge0$ on $\mathbb R^3$ with $v,\widehat v\in L^1$, $\widehat v>0$ everywhere, and a finite sum of $\widehat v$ on each momentum lattice $(2\pi/L)\mathbb Z^3$. Write $V=L^3$, $n/V=\rho/\lambda$ and
$$
 H=-\tfrac12\sum_{j=1}^n\Delta_j+\lambda\sum_{i<j}v_L(x_i-x_j),
 \qquad v_L(x)=V^{-1}\sum_q\widehat v(q)e^{iq\cdot x},
 \qquad \widehat v(q)=\int e^{-iq\cdot x}v(x)\,dx .
$$
All finite-volume states are periodic and bosonic. The bounded interaction and positivity improvement give a unique normalized positive ground state $\psi$ of energy $E$ and zero total momentum. Put $\mu=\psi^2 dx$, $D=H-E$. Let $\epsilon_{L,n}(k)$ denote the bottom of $D$ at total momentum $k$. As in the problem, $\epsilon_{\rho/\lambda,\lambda}(p)$ takes the lower limit in $n$ of the infimum of $\epsilon_{L,n}$ over momenta in an open ball around $p$, followed by the supremum over ball radii.

Write $t_k=|k|^2/2$, $\Omega(k)=\sqrt{t_k^2+\rho |k|^2\widehat v(k)}$. We propose
$$
 \limsup_{\lambda\downarrow0}\epsilon_{\rho/\lambda,\lambda}(p)
 \le \inf_{\substack{r\ge1\\p_1+\cdots+p_r=p}}
                   \sum_{\ell=1}^r\Omega(p_\ell)                 \tag{1}
$$
for every $p\in\mathbb R^3$. The momenta in the infimum are real vectors. This covers the multi-phonon part even where the right side is strictly below $\Omega(p)$. A lower bound remains open.

The key is to normalize a whole group of density modes **for each particle configuration**. The reciprocal of its squared norm is controlled by one integration by parts. The largest eigenvalue of the gradient Gram matrix tends to zero, so differentiating such a normalization or combining groups has negligible cost. No independence of the groups is needed. Several groups can even coincide.

## 2. Inputs about a single mode

Let $N_k=\sum_j e^{ik\cdot x_j}$ and $S(k)=\int |N_k|^2\,d\mu$. We need
$$
 \begin{split}
 \sum_{0<|q|\le K}S(q)&\le C_K nV ,\\
 \|D(N_k\psi)\|_2^2/n&\le t_k\,(\Omega(k)+e_{\lambda,B})
                  \qquad(k\in B).
 \end{split}                                                     \tag{2}
$$
Here $K<\infty$ is fixed, $B$ is any compact set avoiding zero, $e_{\lambda,B}\ge0$ tends to zero with $\lambda$, and the inequalities hold on all sufficiently large boxes at the given density. For Schwartz potentials see [moments.md](moments.md), especially (M1) and (M3). For the full class see [general.md](general.md). The first estimate follows from the energy of the constant trial function, strict positivity of $\widehat v$ on compact sets and boundedness of $v_L(0)$ for large $L$. The second uses the canonical directional moment sum rule.

## 3. A normalized packet

Fix a closed ball $B$ of positive radius avoiding zero. In finite volume use all $M$ lattice points $k$ of this ball. The counting asymptotic $M/V\to |B|/(2\pi)^3>0$ follows by Riemann sums. In the rest of the proof limits in $n$ keep $\lambda$ and the balls fixed. Define the vector of multiplication functions $F$, and real functions $R$ and $Z$, by
$$
 F_k=\frac{N_k}{\sqrt{nM}},\qquad R=F^*F,\qquad
 Z=(R+\eta)^{-1}
$$
for an arbitrary fixed $\eta>0$. Let $J$ have rows $\nabla F_k$ with all $3n$ derivatives, $G=JJ^*$ and $g=\|G\|_{\rm op}$. Pointwise
$$
 G_{kl}=\frac{k\cdot l}{nM}N_{k-l},\qquad
 \operatorname{Tr}G=b:=M^{-1}\sum_{k\in B}|k|^2 .
$$
In particular $b$ is bounded above and away from zero. By (2) and $S(0)=n^2$,
$$
 \int g^2\,d\mu\le\int\operatorname{Tr}(G^2)\,d\mu
 \le \frac{C_B}{n^2 M}\sum_{q\in B-B} S(q)
 \le C'_B\left(\frac1M+\frac V{nM}\right)\longrightarrow0.       \tag{3}
$$
Indeed at most $M$ ordered pairs have any prescribed difference. We have
$|\nabla R|^2\le4\|F^*J\|^2\le4Rg$.

The ground-state identity for smooth multipliers $u,v$ is
$$
 2\langle u\psi,D(v\psi)\rangle
       =\int \overline{\nabla u}\cdot\nabla v\,d\mu ,
$$
by the weak eigenvalue equation. Apply this to $u=ZF_k$, $v=F_k$, sum and take the real part. Writing $X=\int Z\,d\mu$ and $A=\sum_k\|D(F_k\psi)\|_2^2$ gives
$$
 bX-\tfrac12\int Z^2|\nabla R|^2\,d\mu
     =2\operatorname{Re}\sum_k\langle ZF_k\psi,D(F_k\psi)\rangle
     \le 2\sqrt{AX}.
$$
Here $R Z^2\le Z$. The subtracted term is at most $2\eta^{-1}\int g\,d\mu=o(1)$ by (3). Since $A$ is bounded, the quadratic inequality for $\sqrt X$ implies
$$
 \frac b2 X\le \frac{2A}b+o(1)
      \le\max_{k\in B}\Omega(k)+e_{\lambda,B}+o(1).               \tag{4}
$$
The last inequality uses (2) and $b=2M^{-1}\sum t_k$. In particular $\limsup_n X$ has a bound independent of $\eta$.

Now put $U=Z^{1/2}F$. Its squared norm is $1-\eta Z\le1$. Differentiating gives
$$
 \sum_k|\nabla U_k|^2=bZ-
 \tfrac14 Z^2(2-RZ)|\nabla R|^2\le bZ,\qquad
 \left\|\sum_k\bar U_k\nabla U_k\right\|
             \le 2\sqrt{g/\eta}.                                \tag{5}
$$
For the second bound use $Z F^*J-\tfrac12 RZ^2\nabla R$ and $RZ\le1$. All these estimates are in configuration space. The regularization avoids any assumption about zeros of the packet.

## 4. Several excitations at once

Fix a finite decomposition $p=\sum_{\ell=1}^r p_\ell$ into nonzero momenta. For any prescribed window radius $\delta>0$ take balls $B_\ell$ about these momenta, avoiding zero and with radii adding to less than $\delta$. Form the packets above separately and use all components of the tensor product of their **values at the same configuration** as multipliers,
$$
 W_{k_1,\ldots,k_r}=\prod_{\ell=1}^r U_{\ell,k_\ell}.
$$
The function $R_\ell$ is invariant under simultaneous translation. Hence each $W\psi$ is symmetric with exact total momentum $\sum k_\ell$ in the desired window. Their total squared norm satisfies
$$
 \sum_{k_1,\ldots,k_r}\|W\psi\|^2
   =\int\prod_\ell(1-\eta Z_\ell)\,d\mu
   \ge 1-\eta\sum_\ell X_\ell .                                  \tag{6}
$$
By the ground-state identity, the sum of their energies relative to $E$ is half the integral of the sum of squared gradients. Terms differentiating the same packet in both factors are bounded in total by $\sum_\ell b_\ell X_\ell/2$, by (5) and the norm bound on every other packet. Each mixed term is bounded in absolute value after summation and integration by
$$
 C\eta^{-1}\int\sqrt{g_\ell g_j}\,d\mu=o(1)
$$
by (3) and (5). This applies also to repeated or opposite momenta. It involves no factor growing with the number of modes.

The infimum in the momentum window is bounded by the summed energy divided by (6) whenever the right side of (6) is positive. Take the upper limit in $n$ and then let $\eta$ decrease to zero, using (4) for the numerator and for the uniform limiting bounds on $X_\ell$. This proves
$$
 \limsup_{n\to\infty}
 \inf_{\substack{k\in (2\pi/L)\mathbb Z^3\\|k-p|<\delta}}
   \epsilon_{L,n}(k)
 \le\sum_\ell\big(\max_{k\in B_\ell}\Omega(k)+e_{\lambda,B_\ell}\big).
$$
For each $\ell$ keep the same error as for a fixed larger compact neighborhood away from zero in (2). Shrink the packet balls at fixed $\delta,\lambda$ and use continuity. We may now take the supremum over $\delta>0$ even though the number of sampled modes and the rates in (3) depend on the balls. Thus at fixed sufficiently small $\lambda$ the thermodynamic quantity is at most $\sum_\ell(\Omega(p_\ell)+e_{\lambda,\ell})$. Let $\lambda\downarrow0$, then take the infimum over all finite decompositions. Zero vectors can be omitted and $p=0$ has zero energy. This proves (1).

## 5. Uniform statements in the thermodynamic limit

Write $B(p)=\epsilon_{\rm bg}^{\rho}(p)$ for the infimum in (1). For fixed $\rho,v$, the preceding argument gives
$$
 \epsilon_{\rho/\lambda,\lambda}(p)
 \le B(p)+o(1)(1+|p|) \qquad(p\in\mathbb R^3)                      \tag{7}
$$
with a common error as $\lambda\downarrow0$. For Schwartz potentials, including anisotropic Gaussians, the error is bounded by $C_{\rho,v}\lambda |p|$.

To see this, write $c=\sqrt{\rho\widehat v(0)}>0$. Then $B(p)\le c|p|$ by many equal pieces, and $c_0=\inf_{k\ne0}\Omega(k)/|k|>0$ by continuity, positivity and quadratic growth at infinity. For $p\ne0$ take approximating finite decompositions of cost at most $(1+c)|p|$. In them one may restrict all piece lengths to at most $K=4(1+c)$ without increasing cost. Indeed $\Omega(k)/|k|\ge |k|/2$, and a longer piece can be replaced by enough equal short ones with cost per unit length at most $1+c$. The sum of lengths is at most $C_0|p|$ with $C_0=(1+c)/c_0$.

For Schwartz potentials use (M1) in this fixed ball enlarged by one unit. After shrinking the packet radii in §4 the sum of errors is bounded by $C\lambda C_0 |p|$. The errors in (3) have already vanished at each fixed decomposition.

In the general case [general.md](general.md) provides the same absolute error $e_\lambda=O(\sqrt\lambda)$ in (2) at every $0<|k|\le K+1$. The number of pieces may be unbounded. Fix $0<d<1$ and let $\omega(d)=\sup_{0<|k|\le d}|\Omega(k)/|k|-c|$, tending to zero. Replace all pieces shorter than $d$ by their vector sum split into equal pieces of length at most $d$, using the least number necessary. If this sum vanishes simply drop those pieces. Their total cost increases by at most $2\omega(d)C_0|p|$. Including the unchanged pieces we now need at most $1+C_0|p|/d$ terms. Apply §4 to each finite decomposition. It gives an upper error over $B(p)$ of at most
$$
 2\omega(d)C_0|p|+e_\lambda(1+C_0|p|/d)
$$
after taking the infimum over the initial approximants. First send $\lambda$ and then $d$ to zero to obtain (7). No uniform finite-volume convergence in momentum is used.
