# Density moments for the full potential class

Use the notation of [moments.md](moments.md) and all the hypotheses on $v$ in [PC-90696](https://github.com/OpenRSI-Foundation/physics-commons/issues/5356). Thus $v$ is real, even and nonnegative, $v,\widehat v\in L^1(\mathbb R^3)$, $\widehat v$ is strictly positive everywhere, and its sum over each momentum lattice is finite. Use the continuous representative of $v$ given by Fourier inversion. Fix $\rho>0$ and take $n/V=\rho/\lambda$ with $V=L^3$.

**Claim.** For every fixed $K$ we have, uniformly for lattice $0<|k|\le K$,
$$
 m_1(k)=nt_k,\qquad
 \frac{m_3(k)}{m_1(k)}=\Omega(k)^2+O_K(\lambda),\qquad
 \frac{m_2(k)}n\le t_k\sqrt{\Omega(k)^2+C_K\lambda},              \tag{R1}
$$
where $t_k=|k|^2/2$ and $\Omega(k)^2=t_k^2+\rho |k|^2\widehat v(k)$. On compact sets avoiding zero the square root is at most $\Omega(k)+C\lambda$. For Schwartz potentials §5 gives a stronger bound down to zero. All bounds hold uniformly in sufficiently large $L$ at the prescribed density. For finite regularity the moments are spectral integrals for $N_k\psi$. In particular $m_3$ uses the quadratic form of $D$ on $D(N_k\psi)$.

## 1. Uniform bounds and smoothing

The continuous torus function $v_L$ agrees almost everywhere with the periodized sum of $v$, by uniqueness of the Fourier coefficients in $L^1$. Thus it is nonnegative everywhere. Since its Fourier coefficients are nonnegative, $\|v_L\|_\infty=v_L(0)$. We first show
$$
 \sup_{L\ge L_0} v_L(0)<\infty                                     \tag{R2}
$$
for some $L_0$. The finite function $F(L)=L^{-3}\sum_{l\in\mathbb Z^3}\widehat v(2\pi l/L)$ is lower semicontinuous by nonnegativity and continuity of the summands. The closed sets $\{F\le j\}$, $j=1,2,\ldots$, cover $[1,2]$. Baire's theorem gives a nonempty open subinterval on which $F$ is bounded. For large $L$ choose an integer $r$ with $L/r$ in that interval. Absolute Fourier summation and nonnegativity give
$$
 F(L)=v_L(0)\le\sum_{j\in\{0,\ldots,r-1\}^3}v_L(Lj/r)
       =v_{L/r}(0)=F(L/r).
$$
This avoids any assumption on uniform Riemann sum convergence.

At fixed $n,L,\lambda$, regularize by the torus heat flow. Write $u$ for the smoothed potential with coefficients $\widehat u(q)=e^{-\epsilon |q|^2}\widehat v(q)$ in the convention $u(x)=V^{-1}\sum_q\widehat u(q)e^{iq\cdot x}$, $0<\epsilon\le1$. It converges uniformly to $v_L$ as $\epsilon\downarrow0$. It is smooth, nonnegative, positive definite, bounded by (R2), and has integral $\widehat v(0)$. In §§2–4 use $u$ in place of $v_L$ in $H=T+U$, the ground state $\psi$, $\mu=|\psi|^2dx$, expectations and the moments. All estimates there are independent of $\epsilon$. Constants may depend on $v,\rho$. We take $L\ge L_0\ge2\pi$ and $0<\lambda\le1$.

## 2. A bound for the Hessian of the log ground state

Let $b_i=\nabla_i\log\psi$, $A_{ij}=\nabla_i\nabla_j\log\psi$ and
$$
 B=\left\langle\sum_i |b_i|^2\right\rangle=2\langle T\rangle,
 \qquad J=\left\langle\sum_{i,j}\|A_{ij}\|_{\mathrm{HS}}^2\right\rangle .
$$
Here expectations of functions use $\mu$. Write $u_{ij}=u(x_i-x_j)$, summing over ordered pairs when using $i\ne j$. By (M3), whose product-state comparison applies verbatim, and by the same upper bound on the total energy,
$$
 B\le Cn\lambda,\qquad
 \lambda\sum_{i\ne j}\langle u_{ij}\rangle\le n\rho\widehat v(0).   \tag{R3}
$$

For any single scalar coordinate derivative $\partial$, differentiating the eigenvalue equation gives $D(\partial\psi)=-(\partial U)\psi$, with $D=H-E$. Use the full space of labeled particles here. Its ground state is symmetric by positivity and uniqueness, and its ground energy is the bosonic one. For smooth real $f$ the ground-state identity gives $\langle f\psi,D f\psi\rangle_{L^2}=\tfrac12\int|\nabla f|^2\,d\mu$. Apply it to $f=\partial\log\psi$, integrate the term $-\int(\partial\log\psi)(\partial U)\,d\mu$ by parts, and sum over all coordinates. This yields
$$
 J=\langle\Delta_{\rm all} U\rangle
   =\lambda\sum_{i\ne j}\langle(\Delta u)(x_i-x_j)\rangle .
$$
For each pair replace $\Delta u$ by $-\nabla_i\cdot\nabla_j u_{ij}$ and integrate by parts in both particles. Thus
$$
 J=-2\lambda\sum_{i\ne j}
       \big\langle u_{ij}(\operatorname{tr} A_{ij}+2 b_i\cdot b_j)\big\rangle .
$$
The matrix $(u_{ij})$ including its diagonal is positive semidefinite pointwise by the nonnegative Fourier coefficients. Consequently the term involving $b_i\cdot b_j$ is at most $4\lambda u(0)B$. For the Hessian term apply Cauchy–Schwarz and $\sum_{i\ne j}\langle u_{ij}^2\rangle\le C n/\lambda$ from (R2)–(R3). We obtain
$$
 J\le C\sqrt{\lambda n J}+C\lambda B,\qquad J\le C n\lambda.        \tag{R4}
$$

We also need the gradient bound with an interaction weight
$$
 \lambda\sum_{i\ne j}\langle u_{ij}|b_i|^2\rangle\le C n\lambda.    \tag{R5}
$$
Let $E_{n-1}$ be the energy on the same torus at the same coupling and with the same smoothed interaction, after deleting particle $i$. On the labeled space $H\ge E_{n-1}+\lambda\sum_{j\ne i}u_{ij}$. Conversely $E-E_{n-1}\le\lambda(n-1)\widehat v(0)/V$ by adjoining a constant wave function for that particle, using equality of the labeled and bosonic ground energies. Evaluate the operator inequality on each scalar component of $b_i\psi$, then sum over $i$. The ground-state identity bounds the left side of (R5) by $J/2+(E-E_{n-1})B$, proving (R5).

## 3. Uniform control of shifted Fourier weights

Write $S(q)=\langle |N_q|^2\rangle$ and introduce the vector
$$
 C_q=\sum_i e^{iq\cdot x_i} b_i .
$$
For **every** lattice shift $a$ we have
$$
 \sum_q\widehat u(q-a)\langle |C_q|^2\rangle\le CnV,\qquad
 \sum_{q\ne0}\widehat u(q-a) S(q)\le CnV.                         \tag{R6}
$$
Indeed, the first sum is exactly
$$
 V\sum_{i,j}\langle u_{ij} e^{ia\cdot(x_i-x_j)} b_i\cdot b_j\rangle .
$$
Use $u_{ij}\ge0$, $2|b_i\cdot b_j|\le |b_i|^2+|b_j|^2$ and (R5), including also the diagonal cost $Vu(0)B$. For the second sum, integrate the gradients of $e^{iq\cdot x_i}\overline{N_q}\psi^2$ in $x_i$ and sum over $i$. This gives
$$
 iq\,(S(q)-n)+2\langle C_q\overline{N_q}\rangle=0 .
$$
For $|q|\ge1$, Cauchy–Schwarz therefore yields
$S(q)\le 2n+4\langle|C_q|^2\rangle$.
Apply the first bound of (R6) and use $\sum_q\widehat u(q-a)=Vu(0)$. For $0<|q|<1$ the unshifted energy bound (M3) gives $\sum S(q)\le CnV$, since $\widehat u$ has a uniform positive lower bound there. The shifted weights are bounded by $\widehat v(0)$. This proves (R6). The exclusion of the zero mode in the second sum is essential. For the first sum $C_0=0$ by simultaneous translation invariance of $\psi$.

## 4. Moving both derivatives off the potential

For $k\ne0$ write $e=k/|k|$, $x=x_i-x_j$, $p(x)=1-\cos(k\cdot x)$, $b_i^e=e\cdot b_i$. The smooth directional identity (M2) applies, since its proof uses only smoothness on the torus. In its last term $W_k/|k|^2=p(e\cdot\nabla)^2u$. As before use derivatives in two different particles. Direct integration by parts gives
$$
 \begin{aligned}
 \langle p(x)(e\cdot\nabla)^2u(x)\rangle
  =\Big\langle u_{ij}\big[&
      |k|^2\cos(k\cdot x)
      +2|k|\sin(k\cdot x)(b_i^e-b_j^e)\\
      &-p(x)(2e^\top A_{ij}e+4 b_i^e b_j^e)\big]\Big\rangle .
 \end{aligned}
$$
Multiply by $\lambda/n$ and sum over $i\ne j$. The contribution from the product of gradients is $O(\lambda)$ by (R5). The Hessian term is at most
$$
 \frac{C\lambda}n\Big(\sum_{i\ne j}\langle u_{ij}^2\rangle\Big)^{1/2}\sqrt J
 \le C\lambda
$$
by (R2)–(R4). The directional kinetic correction in (M2) is $O_K(\lambda)$ by (R3).

For the first two terms inside the brackets we can include the diagonal pairs at a total cost of at most $\lambda |k|^2u(0)$ after scaling. Fourier expansion gives
$$
 \frac{\lambda}{n}\sum_{i,j}\langle u_{ij}\cos(k\cdot(x_i-x_j))\rangle
 =\frac{\lambda}{nV}\sum_q \widehat u(q-k)S(q)
 =\rho\widehat u(k)+O(\lambda)
$$
by (R6) and $S(0)=n^2$. The linear gradient term uses
$$
 \begin{aligned}
 &\sum_{i,j}\langle u_{ij}\sin(k\cdot(x_i-x_j))(b_i^e-b_j^e)\rangle\\
 &\qquad=\frac2V\operatorname{Im}\sum_{q\ne0}
       \widehat u(q-k)\langle(e\cdot C_q)\overline{N_q}\rangle .
 \end{aligned}
$$
Here exchange $i,j$ in the second summand and use $C_0=0$. By weighted Cauchy–Schwarz and both estimates in (R6) the absolute value is at most $Cn$. After multiplication by $2|k|\lambda/n$ this gives $O_K(\lambda)$. We conclude that
$$
 \frac{m_3(k)}{m_1(k)}=t_k^2+\rho |k|^2\widehat u(k)+O_K(\lambda).
$$

We can now remove the regularization at fixed $n,L,\lambda$. The potentials converge in operator norm. The positive normalized ground states converge in $L^2$ by simplicity and the finite-box gap, then in $H^2$ by the eigenvalue equation. For the limiting bounded potential the positive ground state and simplicity follow from the positivity-improving heat kernel. The vector $DN_k\psi=[T,N_k]\psi$ depends continuously in $H^1$ on this $H^2$ convergence. Thus $m_2$ converges as its squared norm and $m_3$ as the quadratic form of $D$ on that vector. Also $m_1=nt_k$ persists. Passing to the limit and using $m_2^2\le m_1m_3$ by spectral Cauchy–Schwarz proves (R1).

## 5. A stronger rate near zero for Schwartz interactions

For the original potential, the second bound of (R6) holds with $\widehat v$ in place of $\widehat u$, by Fatou and convergence at each fixed frequency. In any unit cube $Q$ parallel to the axes choose the lattice point $a$ nearest its center coordinatewise. Then $|q-a|_\infty\le1$ for $q\in Q$. Strict positivity and continuity on this fixed compact cube imply
$$
 \sum_{q\in Q,\ q\ne0} S(q)\le CnV .                               \tag{R7}
$$
This part holds for the full class.

Now assume $v$ is Schwartz. For $G_k(q)=(k\cdot q)^2\widehat v(q)$ the central second difference in [moments.md](moments.md) satisfies
$$
 |\widehat W_k(q)|=\tfrac12|G_k(q+k)+G_k(q-k)-2G_k(q)|
 \le C_K |k|^4 (1+|q|)^{-4},
$$
by bounding the Hessian on the segment from $q-k$ to $q+k$. Summing (R7) over unit cubes with these weights bounds the nonzero-mode remainder in (M2) by
$$
 \frac{\lambda}{nV|k|^2}\sum_{q\ne0}|\widehat W_k(q)|S(q)
 \le C_K\lambda|k|^2 .
$$
The kinetic correction obeys the same bound. The zero-mode term is $\rho |k|^2\widehat v(k)$. Since $\Omega(k)\ge c_K|k|$ on the ball, we obtain
$$
 \frac{m_3(k)}{m_1(k)}=\Omega(k)^2+O_K(\lambda |k|^2),\qquad
 \frac{m_2(k)}n\le t_k\big(\Omega(k)+C_K\lambda |k|\big).          \tag{R8}
$$
This includes $\widehat v(q)=C e^{-q^\top Bq}$ for any $C>0$ and positive definite matrix $B$, without an isotropy assumption.
