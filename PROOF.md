# Local stable and unstable disks at a deep-water Stokes wave

## Result

Use the free surface elevation and the trace of the velocity potential as coordinates. Write \(H^m_N\) for the real Sobolev space on the circle of length \(2\pi N\), using complexification when taking spectra. The unit of length sets the carrier wavelength to \(2\pi\), and the unit of time sets gravity to one. By reflection take the propagation speed \(c\) positive.

**Theorem.** Fix an integer \(s\ge 8\). For every sufficiently small nonzero Stokes wave of the fundamental branch and every sufficiently large integer \(N\) depending on the wave, the moving-frame gravity wave equations of infinite depth and zero surface tension have nontrivial real analytic local stable and unstable disks through the specified equilibrium in \((H^s_N)^2\). On the stable disk solutions exist for all forward times and approach that equilibrium exponentially in the stated norm. On the unstable disk the corresponding assertions hold for backward times. Both disks are locally invariant under the full equations. More generally the construction works for any multiple admitting an unstable eigenmode in these spaces.

The disks constructed here have real dimension one or two. The assertion concerns existence. It requires neither a classification of all convergent data nor a gap between the imaginary axis and the entire unstable spectrum. We prove the sideband input directly. The main analytic point is that the moving-frame resolvent gains one derivative uniformly on each fixed closed sector strictly inside the right half-plane at large radius. A convergent series then parameterizes actual solutions without any differentiability hypothesis on the ambient Sobolev solution map.

**Background.** [Berti, problem P3,4](https://arxiv.org/abs/2512.22115) asks for stable and unstable manifolds. For the sideband instability see [Nguyen and Strauss](https://arxiv.org/abs/2007.05018) and [Berti, Maspero and Ventura](https://arxiv.org/abs/2109.11852) on the spectrum, and [Chen and Su](https://arxiv.org/abs/2012.15071) on nonlinear instability. [Shatah and Zeng, Section 4](https://arxiv.org/abs/2602.17844) construct invariant manifolds with positive surface tension. A related power-series parameterization appears in [Andrade](https://arxiv.org/abs/2611.19707) for envelope equations. For the pure-gravity Euler system we recover the lost derivative at every nonlinear order and prove convergence and uniqueness for the resulting trajectories in Sections 4–6.

## 1. Surface equations and a Sobolev estimate

Let \(x\) be the horizontal coordinate in the moving frame, \(Y\) the vertical coordinate, \(Y=\eta(x)\) the surface, \(\phi\) the periodic harmonic potential below it, and \(\psi=\phi|_{Y=\eta}\). Require finite Dirichlet energy per period and vanishing velocity at depth. Put
\[
 G(\eta)\psi=(\phi_Y-\eta_x\phi_x)|_{Y=\eta},\qquad
 B=\frac{G(\eta)\psi+\eta_x\psi_x}{1+\eta_x^2},\qquad
 V=\psi_x-B\eta_x .
\]
Then \(B,V\) are the vertical and horizontal fluid velocities on the graph. In a fixed Bernoulli gauge the vector field \(F\) is
\[
 \eta_t=c\eta_x+G(\eta)\psi,\qquad
 \psi_t=c\psi_x-\eta-\tfrac12\psi_x^2+
                 \tfrac12(1+\eta_x^2)B^2.                       \tag{1}
\]
Indeed the first identity is the kinematic boundary condition. For the second, substitute \(\phi_t=\psi_t-B\eta_t\) on the graph in
\(\phi_t-c\phi_x+\frac12|\nabla\phi|^2+Y=0\) there. Conversely these identities give both boundary conditions. The negative of the Bernoulli expression in the fluid gives the pressure, whose gradient gives Euler's equation for the gradient velocity. Thus it is sufficient to solve (1).

For integers \(m\ge2\), the map \((\eta,\psi)\mapsto G(\eta)\psi\) is analytic from \((H^m_N)^2\) to \(H^{m-1}_N\) near the flat surface and near the small carrier waves used below. We give the details, including the dependence on the period. Use Fourier series with frequencies \(k\in N^{-1}\mathbb Z\) and normalized measure on the circle. In the variable \(y=Y-\eta(x)\le0\) the harmonic equation is
\[
 \operatorname{div}(A\nabla u)=0,\qquad
 A=\begin{pmatrix}1&-\eta_x\\-\eta_x&1+\eta_x^2\end{pmatrix},
 \quad u(x,0)=\psi(x).
\]
The second component of \(A\nabla u\) at zero gives \(G(\eta)\psi\). For an array of continuous Fourier coefficients on this half-line use the norm
\[
 \left(\sum_k (1+|k|)^{2(m-1)}
       \left(\sup_{y\le0} e^{-y/(2N)}|f_k(y)|\right)^2\right)^{1/2}.
\]
The gradient of the extension \(u^0_k(y)=e^{|k|y}\psi_k\) has norm at most \(2\|\psi\|_{H^m_N}\) in this convention. Multiplication by \(b(x)\) is bounded in this array space with bound \(C_{m,N}\|b\|_{H^{m-1}_N}\). Indeed the envelopes convolve, the weight on a sum is bounded by a constant times the sum of the two weights, and the unweighted sum of the envelopes is bounded by Cauchy–Schwarz since \(m-1>1/2\). An alternative bound is \(\sum_k(1+|k|)^{m-1}|b_k|\) by submultiplicativity and the convolution inequality. For coefficients of period \(2\pi\) this last bound is independent of \(N\).

The map sending \(f\) to \(\nabla v\) for \(\Delta v=\operatorname{div} f\) and \(v|_{y=0}=0\) is bounded in this norm uniformly in \(N\). At \(k=0\) take \(v_y=f_2\) in that mode. For \(d=|k|>0\) the Green function of \(-\partial_y^2+d^2\) with zero boundary value is
\[
 H(y,t)=\frac{e^{-d|y-t|}-e^{d(y+t)}}{2d},\quad y,t\le0 .
\]
The solution coefficient is the integral of \(-ikH f_{1,k}+\partial_tH f_{2,k}\) in \(t\). Its gradient uses kernels bounded by \(C d e^{-d|y-t|}\) and a diagonal point mass of bounded weight. The exponential weight ratio is at most \(e^{d|y-t|/2}\). Integration gives the asserted bound, with continuous boundary limits.

Denote this map by \(T\). Solve
\[
 \nabla u=\nabla u^0+T((I-A)\nabla u)
\]
by the convergent geometric series of operators. This proves the analytic assertion by taking the flux trace. The series converges for small \(\|\eta\|_{H^m_N}\) at fixed \(N\), and around a carrier with small \(\|\eta\|_{H^{m+1}_1}\) uniformly for the carrier itself by the alternative multiplication bound. The neighborhood size for general perturbations may depend on \(N\). All bounds extend to the complex series without conjugating the unknowns. The decay weight gives finite energy. The flattened equation also gives higher vertical derivatives from horizontal derivatives and the first vertical derivative, by solving for \(u_{yy}\) with coefficient \(1+\eta_x^2\). In particular at the regularity of the theorem all boundary differentiations below are classical.

For real data this is the Dirichlet energy minimizer. To see the variational identity, test the equation against a zero-trace function of finite gradient energy using cutoffs at depth, then remove the cutoffs. Its horizontal square-integral norm at height \(y\) grows at most as \(|y|^{1/2}\) times its gradient norm by integration from zero, and the constructed gradient decays exponentially. The resulting orthogonality and positivity of \(A\) prove minimality and uniqueness. Equivalently, a finite-energy harmonic difference with zero trace vanishes by the same cutoff test, since its gradient energy in a tail tends to zero. Integration by parts gives the symmetric pairing
\[
 \langle f,G(\eta)f\rangle=\min_{u|_0=f}\int_{y<0}\nabla u\cdot A\nabla u .
                                                                    \tag{2}
\]
Here and below horizontal integrals use normalized measure. This form is comparable to \(\sum_k |k||f_k|^2\) by comparison to the flat extension. It annihilates constants. Its variation under \(\delta\eta=h\) with trace fixed equals the variation of the coefficients alone by orthogonality. In physical coordinates the result is
\[
 \int_{Y<\eta} -2h_x\phi_x\phi_Y
 =\int h\left(\psi_x^2-(1+\eta_x^2)B^2\right).
\]
For the equality, integrate horizontally and use \(2\partial_x(\phi_x\phi_Y)=\partial_Y(\phi_x^2-\phi_Y^2)\), retaining the derivative of the upper endpoint. A constant \(h\) gives zero. Thus (1) preserves the mean of \(\eta\), and the derivative of the mean of \(\psi\) is minus the mean of \(\eta\). Set both means to zero for the wave by choice of vertical origin and potential gauge. We may work on the full spaces for the perturbations. Every trajectory converging to this wave in either direction automatically has the same two means.

By the algebra bound just proved, (1) is analytic \(X\to Y_0\) near the wave for \(X=(H^s_N)^2,\ Y_0=(H^{s-1}_N)^2\). The same statement holds with \(s\) replaced by 2.

## 2. The linearized equation

For a variation \((h,\delta\psi)\) write \(k=\delta\psi-Bh\). At fixed physical position the variation of the harmonic potential is harmonic with boundary value \(k\), by differentiating its trace. This differentiation is justified by the flattened series above, subtracting \(h u_y\) to hold physical height fixed. Differentiating the flux and using harmonicity gives
\[
 \delta(G(\eta)\psi)=G(\eta)k-\partial_x(Vh).
\]
Indeed the extra terms are \(h(\phi_{YY}-\eta_x\phi_{xY})-h_x\phi_x=-\partial_x(Vh)\) on the graph. For smooth data the calculation is pointwise, and at a smooth base it extends as an operator \(X\to Y_0\) by density. Put \(p=c-V\). Direct differentiation of (1) yields
\[
 \delta F_1=\partial_x(ph)+G(\eta)k,\qquad
 \delta F_2-B\,\delta F_1=p\,k_x-(1-pB_x)h .
\]
At an equilibrium \(U_*\) this bounded invertible triangular change on both spaces therefore conjugates \(\mathcal L=DF(U_*)\) to
\[
 \mathcal A=\begin{pmatrix}\partial_x(p\,\cdot)&G(\eta)\\
                   -a&p\partial_x\end{pmatrix},\qquad a=1-p B_x .     \tag{3}
\]
The coefficients for the waves below have more than \(s+1\) continuous derivatives, \(p>0\), and \(a>0\). Along a time-dependent base the analogous linear evolution has \(a=1+B_t-pB_x\), accounting for the derivative of the change of variables.

## 3. The small wave and the sideband calculation

Write \(D=|\partial_x|\), the multiplier \(|k|\). Up to degree two in the elevation \(h\), the Taylor expansion of \(G(h)\) is
\[
 \begin{split}
 G_0 &=D,\\
 G_1(h)&=-DhD-\partial_x h\partial_x,\\
 G_2(h)&=DhDhD-\tfrac12 D^2 h^2 D-\tfrac12 D h^2 D^2 .             \tag{4}
 \end{split}
\]
Products with functions on the right denote multiplication operators. For trigonometric polynomials \(h,f\), extend each of \(f,-hDf,hDhDf-h^2D^2 f/2\) by \(e^{YD}\) and sum with weights \(1,t,t^2\). This harmonic sum has trace \(f+O(t^3)\) on \(Y=th\) by Taylor expansion. Applying \(\partial_Y-th_x\partial_x\) before evaluation there gives (4) on \(f\), using \(D^2=-\partial_x^2\) and the product rule. The trace error contributes \(O(t^3)\) by Section 1. Density identifies the combined coefficients as the bounded derivatives supplied there.

**Carrier expansion.** In period \(2\pi\) take the first Fourier harmonic of the elevation to be \(\varepsilon\cos x\), with \(\varepsilon>0\) by translation. For clarity the small branch can be constructed as follows. Work first with regularity \(s+6\) and both means zero. Solve all nonconstant modes of \(F_1=0\) and all modes other than \(0,\pm1\) of \(F_2=0\) for the remaining elevation modes and all nonconstant potential modes. At the origin and \(c=1\) the derivative at frequency \(n\ne0\) is
\[
 A_n=\begin{pmatrix}in&|n|\\-1&in\end{pmatrix}.
\]
For \(|n|\ge2\) its determinant is \(|n|-n^2\) and its inverse is \(O(1/|n|)\). At \(n=\pm1\) the retained equation has coefficient one on the unknown potential. The derivative is therefore an isomorphism from the indicated domain onto the indicated range one derivative lower. The analytic implicit function theorem gives a unique small solution depending on \((\varepsilon,c)\). The same argument at regularity \(s\) identifies any small wave near this bifurcation with the smoother one, by uniqueness.

Reflection \((\eta,\psi)(x)\mapsto(\eta(-x),-\psi(-x))\) preserves this projected stationary system, so \(\eta\) is even and \(\psi\) odd. The remaining cosine coefficient in \(F_2\) is divisible analytically by \(\varepsilon\), and the quotient at zero is \(c^2-1\) since the first potential term is \(c\varepsilon\sin x\). One more implicit function theorem gives the speed, even in \(\varepsilon\) by translation by \(\pi\). The omitted means vanish by Section 1. These arguments use only local uniqueness in the steady bifurcation problem.

In the resulting Sobolev norms the expansions are
\[
 \begin{split}
 \eta&=\varepsilon\cos x+\tfrac12\varepsilon^2\cos 2x+O(\varepsilon^3),\\
 \psi&=\varepsilon\sin x+\tfrac12\varepsilon^2\sin 2x+O(\varepsilon^3),\\
 c&=1+\tfrac12\varepsilon^2+O(\varepsilon^4).
 \end{split}                                                       \tag{5}
\]
Here are the coefficient checks. The first shape term \(G_1(\cos x)\sin x\) vanishes. At second order the unknown second harmonic coefficients \(d,e\) satisfy \(-2d+2e=0,\ -d+2e-1/2=0\), with all other unprescribed modes zero. Thus \(d=e=1/2\) and \(B=\varepsilon\sin x+\varepsilon^2\sin(2x)/2+O(\varepsilon^3)\). Write \(b\) for the cubic first sine coefficient in \(\psi\) and \(c_2\) for the quadratic speed correction. In \(F_1\) the first sine coefficients of \(G_1(\cos(2x)/2)\sin x,\ G_1(\cos x)(\sin(2x)/2),\ G_2(\cos x)\sin x\) are \(1/2,0,1/4\), respectively, by (4). The first cosine coefficient of the cubic kinetic term in \(F_2\) comes from \(-\cos x\cos(2x)+\sin x\sin(2x)/2\) and is \(-1/4\). Hence \(-c_2+b+3/4=0,\ c_2+b-1/4=0\), proving (5). Substitution gives
\[
 \begin{split}
 p&=1-\varepsilon\cos x-\tfrac12\varepsilon^2\cos(2x)+O(\varepsilon^3),\\
 a&=1-\varepsilon\cos x+\tfrac12\varepsilon^2(1-\cos(2x))+O(\varepsilon^3).
 \end{split}                                                       \tag{6}
\]

**Floquet reduction.** Let \(\mu=j/N=\tau\varepsilon\) with \(3/2\le\tau\le2\). Such an integer \(j\) exists for every \(N\ge 2/\varepsilon\) by the interval length. Take \(\varepsilon\) small enough that \(0<\mu<1/4\). On frequencies \(n+\mu,\ n\in\mathbb Z\), (3) is invariant because its coefficients and the flattened elliptic problem have carrier period. Use the corresponding sequence spaces with weights \((1+|n|)^s\) and \((1+|n|)^{s-1}\). In these spaces write
\[
 \mathcal A_\mu=A^0_\mu+\varepsilon A^{(1)}_\mu+
                 \varepsilon^2 A^{(2)}_\mu+O(\varepsilon^3),\qquad
 (A^0_\mu)_n=A_{n+\mu}.
\]
All remainder bounds here are uniform in \(N,\mu\) as maps from the higher to the lower norm. Indeed the geometric series estimate of Section 1 on this coset uses only multiplication by carrier coefficients in weighted absolute sum and the uniform kernels for every nonzero frequency. The analytic carrier (5) is bounded in a common complex amplitude neighborhood. Cauchy estimates therefore give the stated uniform Taylor bound. For the finitely many entries used below, (4) and (6) also show that replacing \(\mu\) by zero in \(A^{(1)}_\mu,A^{(2)}_\mu\) costs \(O(\mu)\). In particular \(A^{(1)}_\mu(n,m)\) vanishes unless \(|n-m|=1\), and for those entries it equals
\[
 \begin{pmatrix}
 -i(n+\mu)/2&((n+\mu)(m+\mu)-|n+\mu||m+\mu|)/2\\
 1/2&-i(m+\mu)/2
 \end{pmatrix}.                                                   \tag{7}
\]

At \(n=\sigma=\pm1\) the slow right columns and dual left rows of \(A^0_\mu\) are
\[
 v_\sigma(\mu)=\binom{1}{-i\sigma/\sqrt{1+\sigma\mu}},\qquad
 w_\sigma(\mu)=\tfrac12(1,\ i\sigma\sqrt{1+\sigma\mu}).
\]
Their eigenvalues are
\[
 i(\sigma+\mu)-i\sigma\sqrt{1+\sigma\mu}
 = i\mu/2+i\sigma\mu^2/8+O(\mu^3).
\]
Write \(P\) for the rank-two projection with these columns and rows, \(Z\) for the entire mode \(n=0\), and \(Q=I-P-Z\), using \(Z\) also for its projection. Seek \(z=i\mu/2+\varepsilon^2\zeta\) with \(|\zeta|\le2\). On \(Q\), \(z-A^0_\mu\) has a uniformly bounded inverse from lower to higher norm. For \(|n|\ge2\) this follows from determinant \((z-i(n+\mu))^2+|n+\mu|\), of modulus bounded below by a constant times \(n^2\) for small \(\varepsilon\). The other two fast eigenvalues stay away from zero. Hence
\[
 R_Q=(z-Q\mathcal A_\mu Q)^{-1}\big|_Q
\]
exists by a geometric series and differs from the flat inverse by \(O(\varepsilon)\). Eliminating \(Q\), define the matrix on \(P+Z\) by
\[
 M_{DE}=D\,\mathcal A_\mu\,E+D\,\mathcal A_\mu Q R_Q Q\mathcal A_\mu\, E,
 \qquad D,E\in\{P,Z\},                                             \tag{8}
\]
where \(D,E\) in this display are projection labels. The eigenvalue equation becomes \(z u=M u\) with the eliminated component uniquely recovered.

The mode \(Z\) needs particular care. By (7), the first-order \(ZZ\) entry vanishes. Moreover \(A^{(1)}_0(0,\sigma)v_\sigma(0)=0\), and the second column of \(A^{(1)}_0(\sigma,0)\) vanishes. All off-block couplings to \(Q\) are \(O(\varepsilon)\) since the flat part preserves the splitting. Consequently
\[
 M_{ZZ}=A_\mu+O(\varepsilon^2),\quad M_{ZP}=O(\varepsilon^2),\qquad
 M_{PZ}=(O(\varepsilon),O(\varepsilon^2))
\]
with the last bounds by column. Here \(A_\mu\) denotes the flat two-by-two matrix at frequency \(\mu\). The determinant of \(z-M_{ZZ}\) is \(\mu+O(\varepsilon^2)\), so its inverse has first row \(O(1),O(1)\) and second row \(O(1/\varepsilon),O(1)\). In particular the correction \(M_{PZ}(z-M_{ZZ})^{-1}M_{ZP}\) is \(O(\varepsilon^3)\). All eliminations are holomorphic in \(\zeta\) on a neighborhood of the closed disk.

It remains to compute \(M_{PP}\). There is no first-order direct coupling by (7). In the term with two off-block factors at order two, only the path \(\sigma\to2\sigma\to\sigma\) contributes. Indeed the other neighbor is in \(Z\), and (7) has no same-frequency entry. The inverse at \(2\sigma\) may be evaluated at \(\mu=z=0\) with error \(O(\varepsilon)\), since the matrix there is nonsingular. Dropping arguments equal to zero, direct multiplication gives
\[
 A^{(1)}_0(2\sigma,\sigma)v_\sigma=\binom{-i\sigma}{0},\quad
 (-A_{2\sigma})^{-1}\binom{-i\sigma}{0}=\binom{1}{-i\sigma/2},\quad
 w_\sigma A^{(1)}_0(\sigma,2\sigma)\binom{1}{-i\sigma/2}=-i\sigma/4 .
\]
For the direct second-order contribution, (4) and (6) give
\[
 A^{(2)}_0(\sigma,\sigma)=
 \begin{pmatrix}0&0\\-1/2&0\end{pmatrix},\qquad
 A^{(2)}_0(\sigma,-\sigma)=
 \begin{pmatrix}-i\sigma/4&-3/4\\1/4&i\sigma/4\end{pmatrix}.
\]
In the upper right entry the quadratic term in (4) contributes zero on the diagonal, since the intermediate frequencies \(0,2\sigma\) give \(1/2\) before subtracting \(1/2\). Off the diagonal the only intermediate frequency is zero, giving \(-1/4\) after subtraction, and the second harmonic in \(G_1\) contributes \(-1/2\). Pairing the two matrices with \(w_\sigma\) on the left and \(v_\sigma,v_{-\sigma}\) respectively on the right yields \(-i\sigma/4,-i\sigma/2\).

After eliminating \(Z\), subtracting \(i\mu/2\) and dividing by \(\varepsilon^2\), the eigenvalue condition is therefore
\[
 0=\det\big(\zeta I-J(\tau)+O(\varepsilon)\big),\qquad
 J(\tau)=
 \begin{pmatrix}
 i(\tau^2/8-1/2)&-i/2\\
 i/2&-i(\tau^2/8-1/2)
 \end{pmatrix}.                                                   \tag{9}
\]
The error is holomorphic and uniformly bounded as stated. The unperturbed determinant is \(\zeta^2-d_\tau^2\) with \(d_\tau=\tau\sqrt{8-\tau^2}/8\). On our interval \(3/8\le d_\tau\le1/2\). On \(|\zeta-d_\tau|=1/8\) the modulus of this polynomial is at least \(5/64\), while the determinant perturbation is \(O(\varepsilon)\). Rouché's theorem gives a root with positive real part. Reconstruction in (8), then inversion of the change in (3), gives an eigenvector in \(X\) of \(\mathcal L\) with eigenvalue \(\lambda_0\) satisfying \(\operatorname{Re}\lambda_0>0\). This proves the required spectral input on the actual long circle.

## 4. Resolvent on a sector and elimination of resonances

Fix the wave and \(N\) from now on. Constants need not be uniform as the amplitude tends to zero or the period grows. For \(K>0\) set
\[
 \Gamma_K=\{z:\ \operatorname{Re}z>0,\quad
                 |\operatorname{Im}z|\le K\operatorname{Re}z\}.
\]
For \(z\) in this sector with sufficiently large real part,
\[
 (z-\mathcal L)^{-1}:Y_0\longrightarrow X
 \quad\text{exists with uniformly bounded norm}.                    \tag{10}
\]
To prove it, first invert \(z-p\partial_x\) and \(z-\partial_x(p\,\cdot)\) on \(H^{s-1}_N\), writing the inverses as \(T_z\) and \(S_z\), respectively. The change of coordinate with derivative \(1/p\) is a diffeomorphism onto a circle of length \(\int_0^{2\pi N}dx/p\). Pullback in either direction is bounded on the integer Sobolev spaces through \(s\) by the chain rule and change of variables. The first differential operator \(p\partial_x\) becomes ordinary differentiation. The second is conjugate to the first by multiplication by \(p\), since \(\partial_x(p f)=p^{-1}(p\partial_x)(p f)\). Thus each inverse has norm \(O(1/\operatorname{Re}z)\) on \(H^{s-1}_N\) and \(O_K(1)\) from there to \(H^s_N\) for \(\operatorname{Re}z\ge1\). Indeed \(|z-i\xi|\ge\operatorname{Re}z\) and \(|\xi|\le |z-i\xi|+K\operatorname{Re}z\) for real \(\xi\).

In the coordinates (3), the resolvent equation with right-hand side \((f,g)\) becomes
\[
 k=T_z(g-ah),\qquad
 (I+S_zG(\eta)T_z a)h=S_z f+S_zG(\eta)T_z g.
\]
On \(H^s_N\) the perturbation of the identity has norm \(O_K(1/\operatorname{Re}z)\), since \(T_z\) has the small same-space bound also on \(H^s_N\), \(G(\eta)\) loses one derivative, and \(S_z\) restores it. Both terms on the right are bounded in \(H^s_N\) by a constant times the lower norm of the input. This proves (10) by geometric inversion and conjugation back.

Choose \(K\) so \(\lambda_0\in\Gamma_K\). The embedding \(X\subset Y_0\) is compact by Fourier truncation. Fix a large positive real \(z_*\) in (10). The inverse \(R_*=(z_*-\mathcal L)^{-1}\) composed with the embedding into \(Y_0\) is compact on \(Y_0\). For every \(z\),
\[
 z-\mathcal L=(I+(z-z_*)R_*)(z_*-\mathcal L).
\]
By the compact operator Fredholm alternative, failure of invertibility \(X\to Y_0\) gives an eigenvector in \(X\). Only finitely many distinct eigenvalues can occur in a bounded region, since the corresponding nonzero compact-operator eigenvalues \(1/(z_*-z)\) are bounded away from zero. Together with (10) this proves that there is an eigenvalue \(\lambda\) of largest real part among those in \(\Gamma_K\). No assertion about spectral growth outside this sector is needed.

Reality gives the conjugate eigenvalue as well. If \(\lambda\) is nonreal take the list \((\lambda_1,\lambda_2)=(\lambda,\bar\lambda)\) with eigenvectors \(v,\bar v\) of \(\mathcal L\). If real take the one-element list with a real nonzero eigenvector. Let \(d\) be the list length, \(A\) the diagonal matrix of these numbers and \(V_0:\mathbb C^d\to X\) the map with the listed columns. For every multi-index \(\alpha\) of degree \(n\ge2\), \(z_\alpha=\sum_j\alpha_j\lambda_j\) belongs to the same sector with real part \(n\operatorname{Re}\lambda\). By maximality it is in the resolvent. The finitely many bounded-degree cases and (10) give a finite constant \(M\) such that
\[
 \sup_{|\alpha|\ge2}\|(z_\alpha-\mathcal L)^{-1}\|_{Y_0\to X}\le M . \tag{11}
\]
This choice avoids all higher-degree resonances even if other eigenvalues have nontrivial Jordan blocks.

## 5. Analytic parameterization

Write \(F(U_*+u)=\mathcal L u+\mathcal N(u)\), where
\[
 \mathcal N(u)=\sum_{j\ge2} N_j(u,\ldots,u),\qquad
 \|N_j\|_{X^j\to Y_0}\le C r^{-j}.
\]
Such bounds follow from Section 1 by Cauchy estimates on a complex ball and polarization, shrinking the radius to absorb \(j^j/j!\le e^j\). Seek \(W(q)=V_0q+\sum_{|\alpha|\ge2}W_\alpha q^\alpha\) satisfying
\[
 DW(q)Aq=\mathcal L W(q)+\mathcal N(W(q)).                          \tag{12}
\]
At degree \(n\ge2\) set
\[
 W_\alpha=(z_\alpha-\mathcal L)^{-1}[q^\alpha]\mathcal N(W(q)).
\]
Every coefficient on the right involves only lower degrees. Let \(b_n=\sum_{|\alpha|=n}\|W_\alpha\|_X\), with the degree-one coefficients given by the columns of \(V_0\). The scalar analytic solution at zero of
\[
 \beta=b_1 t+MC\,\frac{(\beta/r)^2}{1-\beta/r},\qquad \beta(0)=0
\]
exists by the implicit function theorem, since the nonlinear term has zero derivative there. Its coefficients are nonnegative by the recurrence. At each degree they dominate \(b_n\) by (11), multilinearity and the convolution formula for products of series, inductively starting at degree one. This proves absolute convergence in \(X\) on a small polydisk. Differentiating on smaller polydisks and comparing coefficients proves (12) in \(Y_0\).

For a real eigenvalue restrict \(q\) to the real line. In the other case restrict to \(q=(w,\bar w)\) for \(w\in\mathbb C\). On this real parameter space \(W\) is real by uniqueness of the recurrence under conjugation, with exchange of the two coordinates in the second case. The derivative at zero is injective since the columns for distinct eigenvalues are independent. A bounded left inverse exists on the real tangent image extended to the ambient space by orthogonal projection. Composing \(W\) with this left inverse and applying the finite-dimensional inverse function theorem shows that \(U_*+W(q)\) is an embedded analytic disk on a small open ball of parameters.

For any such \(q\), set
\[
 U(t)=U_*+W(e^{tA}q).
\]
The parameter norm equals \(e^{t\operatorname{Re}\lambda}|q|\), so this expression is defined for every \(t\le0\) and also for positive time while the parameter remains in the ball. By (12) it solves the complete system (1). Its distance from \(U_*\) in \(X\) is bounded by \(C' e^{t\operatorname{Re}\lambda}|q|\). The disk may be taken inside a larger embedded disk, so in the expanding direction the local solution is described at least up to the boundary of the smaller disk.

## 6. Uniqueness and identification with the Sobolev flow

We prove uniqueness directly for the trajectories just obtained. Let \(U\) be one of them, and \(\widetilde U\) any other solution continuous into \((H^4_N)^2\) with the same data on a common local interval. Work near their point of agreement where both lie in the analytic neighborhood in \((H^2_N)^2\). Write their difference as \((h,\ell)\) and \(k=\ell-Bh\), with coefficients taken at \(U\). Taylor expansion of (1) and Section 2 give
\[
 h_t=\partial_x(ph)+G(\eta)k+R_1,\qquad
 k_t=-a h+p k_x+R_2,\qquad a=1+B_t-p B_x .
\]
Here \(R_2\) includes subtraction of \(B R_1\). On a compact subinterval the Taylor remainders obey
\[
 \|R_1\|_{H^1_N}+\|R_2\|_{H^1_N}
 \le C\|(h,\ell)\|_{(H^2_N)^2}^{\,2}
 \le C\|(h,\ell)\|_{(H^4_N)^2}\|(h,\ell)\|_{(H^0_N)^2}
 \le C' \|(h,k)\|_{(H^0_N)^2}.
\]
The middle estimate is Cauchy–Schwarz on the weighted Fourier coefficients. Boundedness of the higher norms suffices for the last constant. The base \(U\) and its time derivatives stay close to \(U_*\) and zero respectively by the parameterization on a small enough disk. In particular \(a\) is uniformly positive, with \(a_t,a_x\) bounded.

Consider
\[
 E(t)=\int a h^2+\langle k,G(\eta)k\rangle+\left(\int k\right)^2 .
\]
By (2) this controls \(\|h\|_{H^0_N}^2+\|k\|_{H^{1/2}_N}^2\), with constants allowed to depend on \(N\). We record the estimate for the transport contribution in the second term. At fixed time let \(D_t(f)=\langle f,G(\eta(t))f\rangle\). Varying only \(t\) with \(f\) fixed gives \(|\partial_t D_t(f)|\le C D_t(f)\) by (2), since the matrix coefficient derivative is bounded and the matrix uniformly positive. Also, varying only the trace by \(\chi_\theta(x)=x+\theta p(x)\) gives
\[
 |D_t(f\circ\chi_\theta)-D_t(f)|\le C|\theta|D_t(f)
\]
for small \(\theta\). In fact use the old minimizing extension composed horizontally with \(\chi_\theta\) as a competitor. Change of variables alters the Jacobian and derivative factors by \(O(|\theta|)\) and changes the matrix by \(O(|\theta|)\) in uniform norm since its horizontal derivative is bounded. This gives the upper inequality. Applying the same comparison to the inverse diffeomorphism gives the lower inequality. Differentiation at zero for the regular traces at hand gives \(|2\langle G(\eta)f,p f_x\rangle|\le C D_t(f)\).

Now differentiate \(E\). The mixed terms \(2\int a h\,G(\eta)k\) and \(-2\langle G(\eta)k,a h\rangle\) cancel. The transport term involving \(\partial_x(ph)\) is bounded by \(CE\) by integration by parts. The two estimates just proved bound the time variation of \(G\) and transport of \(k\). The remainders contribute at most \(CE\) by the displayed Taylor bound and Cauchy–Schwarz for the nonnegative form (2). Finally \(|\int k_t|\le C E^{1/2}\) by integration by parts in \(p k_x\). These differentiations are valid since (1) gives time differentiability at least into \(H^1_N\) for both solutions, and the base is analytic in time into \(X\). Hence \(|E'|\le CE\). Vanishing at the agreement time implies vanishing on the interval in either direction, and repetition gives uniqueness throughout the common trajectory.

The disks also embed in the usual velocity-compatible Sobolev phase space. Take \(r=s-1\) and attach \(V,B\) to the surface variables, with the product topology
\[
  (\eta,\psi,V,B)\in (H^{r+1/2}_N)^2\times (H^r_N)^2 .
\]
The map from a neighborhood in \(X\) into this product is analytic by Section 1. Its first two components are the injective Sobolev inclusion, so the same finite-dimensional left-inverse argument gives embedded disks in this topology, with exponential convergence. General same-index well-posedness on \(X\) is unnecessary.

For identification, the Alazard–Burq–Zuily local theory in the periodic infinite-depth formulation of [Berti, Feola and Pusateri, Theorem 1.3(1) and (1.14)](https://arxiv.org/pdf/1810.11549#page=6) gives local existence and uniqueness with this product regularity for compatible initial data and \(r>3/2\). The present data have those velocities, no bottom, mean-zero elevation and strictly positive Taylor coefficient \(a\) by smallness. A fixed finite period is reduced to \(2\pi\) by scaling lengths by \(N\), time by \(\sqrt N\) and potential by \(N^{3/2}\) as units, and horizontal translation passes between frames. The preceding construction and energy argument already give existence and uniqueness on the disks independently of the ambient theorem.

## 7. Time reversal

Let \(\mathscr R(\eta,\psi)(x)=(\eta(-x),-\psi(-x))\). Reflection of the harmonic extension gives \(F(\mathscr R U)=-\mathscr R F(U)\) directly in (1), including the \(c\)-terms. The centered equilibrium satisfies \(\mathscr R U_*=U_*\) by Section 3. Reflect the backward-convergent disk by \(\mathscr R\). Its trajectories are \(\mathscr R U(-t)\), which solve (1) for \(t\ge0\) and converge exponentially to the same equilibrium. Their tangent eigenvalues have negative real part, so the two disks are distinct. Translating both constructions restores any prescribed initial phase. Uniqueness gives local invariance in both time directions while the respective trajectories remain in the local parameter domains. This completes the construction. \(\square\)
