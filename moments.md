# Canonical density moments, including Gaussian interactions

Use the periodic model of [PC-90696](https://github.com/OpenRSI-Foundation/physics-commons/issues/5356), with $V=L^3$, $n/V=\rho/\lambda$ and fixed $\rho>0$. Assume the real even potential $v\ge0$ is Schwartz with $\widehat v>0$ everywhere, using $\widehat v(q)=\int e^{-iq\cdot x}v(x)\,dx$. This includes anisotropic Gaussians. Write
$$
 H=T+U,\qquad T=\tfrac12\sum_j p_j^2,\quad p_j=-i\nabla_j,\qquad
 U=\lambda\sum_{j<l}v_L(x_j-x_l),\qquad
 v_L(x)=V^{-1}\sum_{q\in(2\pi/L)\mathbb Z^3}\widehat v(q)e^{iq\cdot x}.
$$
The normalized positive ground state $\psi$ of energy $E$ is unique and hence translation invariant by positivity improvement of the heat kernel. It is smooth by elliptic regularity. Put $D=H-E$, $\mu=|\psi|^2\,dx$, and denote ground-state expectations by brackets. For a nonzero lattice momentum $k$ put
$$
 N_k=\sum_j e^{ik\cdot x_j},\qquad
 m_r(k)=\langle N_k^*D^r N_k\rangle,\qquad
 t_k=|k|^2/2,\qquad \Omega(k)^2=t_k^2+\rho |k|^2\widehat v(k).
$$

For smooth potentials the key identity is (M2). We give it for smooth periodic interactions with the notation above. The proof of the bound for all potentials is in [general.md](general.md). In particular that file gives, for Schwartz potentials, uniformly on $0<|k|\le K$,
$$
 m_1(k)=nt_k,\qquad
 \frac{m_3(k)}{m_1(k)}=\Omega(k)^2+O_K(\lambda)|k|^2,\qquad
 \frac{m_2(k)}{n}\le t_k\big(\Omega(k)+C_K\lambda|k|\big).                 \tag{M1}
$$
This includes Gaussian interactions. The constants can depend on $v,\rho$.

## 1. Directional third moment

The third-moment method is classical. See [Cornean, Dereziński and Ziń, (5.24), (G.9)](https://arxiv.org/pdf/math-ph/0511007v4). We derive the canonical formula from the proposal, retaining the directional kinetic term as required by [Chenhao Zhou, challenge #5545](https://github.com/OpenRSI-Foundation/physics-commons/issues/5545). No assumption of coordinate permutation symmetry is made.

Write $e_j=e^{ik\cdot x_j}$, $Q_j=k\cdot p_j$, $\partial_j=k\cdot\nabla_j$, $t=t_k$. Then
$$
 A=[H,N_k]=\sum_j e_j(Q_j+t),\qquad A^*=\sum_j\bar e_j(Q_j-t).
$$
Complex conjugation interchanges the measures for $k$ and $-k$, so the moments agree. Expanding the ground-state double commutators gives
$$
 2m_1=\langle[N_k^*,A]\rangle=2nt,\qquad
 2m_3=\langle[A^*,[H,A]]\rangle
$$
since $A\psi=DN_k\psi$ and $A^*\psi=-DN_{-k}\psi$. Now $[T,A]=\sum_j e_j(Q_j+t)^2$. Therefore
$$
 [A^*,[T,A]]=\sum_j\big((Q_j+t)^3-(Q_j-t)^3\big)
             =2nt^3+6t\sum_j Q_j^2 .
$$
For the interaction, $[U,A]=i\sum_j e_j\partial_j U$. Hence
$$
 [A^*,[U,A]]
 =i|k|^2\sum_j\partial_j U+\sum_{j,l}\bar e_l e_j\partial_l\partial_j U
 =2\lambda\sum_{j<l} W_k(x_j-x_l),
 \qquad W_k(x)=(1-\cos(k\cdot x))(k\cdot\nabla)^2v_L(x).
$$
The first sum vanishes by simultaneous translation invariance. Each pair in the second gives the factor $|e_j-e_l|^2$. This proves
$$
 \frac{m_3}{m_1}=t^2+\frac3n\Big\langle\sum_j Q_j^2\Big\rangle
 +\frac{\lambda}{n|k|^2}\Big\langle\sum_{j\ne l}W_k(x_j-x_l)\Big\rangle .
                                                                    \tag{M2}
$$

## 2. Uniform control of Fourier tails

Set $S(q)=\int |N_q|^2\,d\mu$, so $S(0)=n^2$. In the interaction energy each $q$ contributes $\lambda\widehat v(q)(S(q)-n)/(2V)$. Comparison with the constant product state, for which $S(q)=n$ off zero, gives
$$
 2\langle T\rangle+\frac{\lambda}{V}\sum_{q\ne0}\widehat v(q)S(q)
 \le\lambda n v_L(0)\le C\lambda n .                                \tag{M3}
$$
Here and below take $L\ge 2\pi$, so the Schwartz lattice sums divided by $V$ are uniformly bounded. In particular the second term of (M2) is at most $C\lambda|k|^2$.

## 3. Leading pair contribution

With $G_k(q)=(k\cdot q)^2\widehat v(q)$ the Fourier coefficient of $W_k$ in the same convention as $v_L$ is
$$
 \widehat W_k(q)=\tfrac12\big(G_k(q+k)+G_k(q-k)-2G_k(q)\big).
$$
It equals $|k|^4\widehat v(k)$ at $q=0$. Since $W_k(0)=0$ in position space we may include the diagonal pairs in (M2). Thus its last term is exactly
$$
 \rho |k|^2\widehat v(k)
 +\frac{\lambda}{nV|k|^2}\sum_{q\ne0}\widehat W_k(q)S(q).
$$
The second difference and the Schwartz bounds on the Hessian of $G_k$ give
$|\widehat W_k(q)|\le C_{K,M}|k|^4(1+|q|)^{-M}$ for every $M$. The bound on the weighted sum is proved in [general.md](general.md).
