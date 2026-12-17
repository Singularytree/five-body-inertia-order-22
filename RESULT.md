# A planar Newtonian five-body motion with inertia first changing at order 22

[Singularitree](https://github.com/Singularytree) · 16 December 2026 · v1.0.0 · [PDF](Saari5_Order22.pdf)

## Claim and scope

For a particular choice of five strictly positive masses there exists a collision-free solution on a real open interval around zero for which
$$
 I(t)=I(0)+\alpha t^{22}+O(t^{24}),\qquad
 \frac{22496}{231}<\alpha<\frac{22497}{231}.
$$
All ten mutual distances and all five distances to the centre of mass are nonconstant on this interval. For this motion the first 21 derivatives of inertia vanish at zero and the 22nd is positive. The coefficient is about 97.38566 in the chosen units. The derivative is $22!\alpha$.

This example rules out every criterion that infers rigid rotation for **all** five-body positive mass choices from vanishing of just the first $N\le21$ inertia derivatives at one instant. If a universal finite cutoff of that kind exists, it is at least 22. Whether 22 suffices is unresolved here.

The example has a strict local minimum of inertia. Saari's conjecture concerns inertia constant on an interval, so this motion neither proves nor refutes it. The argument gives no long-time collision guarantee, no equal-mass result and no claim of priority. A relative equilibrium has fixed shape and hence all mutual distances constant.

## 1. Data and symmetry

Work in the plane with $G=1$. For $x=(a,b,c,d,e,f,g,h,j,k)$ take these initial data.

| Body | Mass | Position | Velocity |
|---|---|---|---|
| 0 | 1 | (0,0) | (0,0) |
| 1 | h | (a,0) | (0,d) |
| 2 | j | (1,0) | (0,e) |
| 3 | k | (b,c) | (f,g) |
| 4 | k | (b,−c) | (−f,g) |

Body 0 is only instantaneously at rest. The coordinates are inertial. Define $M=\sum_i m_i$, $C=\sum_i m_iq_i/M$, $s_{ij}=\|q_j-q_i\|^2$ and
$$
 q_i''=\sum_{j\ne i}m_j(q_j-q_i)s_{ij}^{-3/2},\quad
 I=\sum_i m_i\|q_i-C\|^2,\quad 2T=\sum_i m_i\|q_i'-C'\|^2,
 \quad U=\sum_{i<j}m_im_j s_{ij}^{-1/2}.
$$
The positive potential convention gives conserved energy $E=T-U$. The uncentred speed sum would give a different test.

The ten integer numerators in `box.json` divided by $2^{384}$ define $x_0$. Read the strings as arbitrary-precision integers. The closed input box is $B=\{x:\|x-x_0\|_\infty\le\rho\}$ with $\rho=2^{-160}$. The exact parameters are characterized by the unique zero described below. Neither the box centre nor any rounded table is asserted to be that zero.

The initial positions stay distinct in this box. The force is analytic near each such state, giving a unique local analytic motion. Reflection across the horizontal axis, exchange of labels 3 and 4, and time reversal together preserve the initial data. Uniqueness makes both $I$ and $U$ even for **every** input in the box. Individual pair distances need not be even.

## 2. Why ten equations suffice for this example

Write $[t^n]f=f^{(n)}(0)/n!$. Differentiating centred inertia twice and pairing the two contributions from each force gives
$$
 I''=4T-2U=4E+2U.
$$
The ten-component function used by the original certificate is
$$
 F(x)=\big(2T(0)-U(0),\ [t^2]U,\ [t^4]U,\ldots,[t^{18}]U\big).
$$
The first component equals $[t^2]I$. For $n\ge1$,
$$
 [t^{n+2}]I=\frac{2[t^n]U}{(n+1)(n+2)}.
$$
Hence $F=0$ kills all the even coefficients of $I$ through degree 20. Symmetry supplies all odd zeros. The next term is $[t^{22}]I=[t^{20}]U/231$. This also shows that the alternative system $G(x)=([t^2]I,[t^4]I,\ldots,[t^{20}]I)$ has the same zeros as $F$ throughout the box.

## 3. Two ways to certify existence

For either system $Y=F$ or $G$, first enclose $Y(x_0)$ and $DY(B)$. Use one fixed real matrix $P$ and the vector sup norm with its induced maximum row-sum norm. The tests require
$$
 \|P Y(x_0)\|_\infty < 2^{-210},\qquad
 \sup_{x\in B}\|\mathrm{Id}-P DY(x)\|_\infty<2^{-50}.
$$
The closed box is convex and complete. For $K(x)=x-PY(x)$, integration along any segment in the box bounds the Lipschitz constant by $2^{-50}$. For any $x\in B$ we obtain
$$
 \|K(x)-x_0\|_\infty<2^{-210}+2^{-50}\rho=2^{-49}\rho<\rho .
$$
Thus a unique fixed point exists in the interior. The norm bound implies that $P DY(x_0)$ is invertible, so the square matrix $P$ is invertible and the fixed point is an exact zero. Interval containment of zero in ten separate outputs would not suffice.

### A. Potential and energy

`Saari5_Check.py` uses interval endpoints on the grid $2^{-384}\mathbb Z$ and automatic differentiation. It writes the squared distance as $r$ in the source. For each pair let $H=s^{-3/2}$. From $2sH'=-3s'H$,
$$
 H_0=1/(s_0\sqrt{s_0}),\qquad
 H_n=-\frac{\sum_{l=1}^n(2n+l)s_l H_{n-l}}{2n s_0}.
$$
Newton's equations determine the next position coefficient from the acceleration coefficient divided by $(n+1)(n+2)$. The reciprocal distance is $sH$. The initial kinetic calculation uses $2T=M^{-1}\sum_{i<j}m_i m_j\|q_i'-q_j'\|^2$. The preconditioner is the exact rational inverse of the midpoint Jacobian, enclosed on the grid. The checker requires $22496<[t^{20}]U<22497$ throughout the box.

### B. Centred positions and variational equations

`PositionAudit.py` uses a different implementation and the system $G$. It takes only the input data from `box.json`. Its arithmetic encloses real numbers by an integer midpoint and integer radius in units of $10^{-145}$. It encloses the same dyadic box, allowing outward rounding on conversion. Each multiplication of midpoint integers adds the division remainder to the error budget before rounding the radius upwards. The preconditioner uses truncated rational inverse entries. Its suitability is checked by the norm test above.

This calculation constructs the series for $d=\sqrt{s}$, $g=1/d$, $H=g/s$, $K=H/s$ by series multiplication and division. For $z=q_j-q_i$, the force kernel has derivative
$$
 D_z(z H)=H\,\mathrm{Id}-3K zz^{\mathsf T}.
$$
The ten linear variations use this derivative together with the explicit mass variation $\delta m_j\,z H$. For $u_i=q_i-C$, the derivative of centred inertia is
$$
 \delta I=\sum_i\delta m_i\|u_i\|^2+2\sum_i m_i u_i\cdot\delta q_i
$$
because $\sum m_i u_i=0$. This path checks the first ten even inertia coefficients directly, bounds the coefficient at degree 22 and checks all 15 variation claims. It does not use potential coefficients or the virial identity. It shares the initial data and mathematical assumptions with A and was prepared in the same research session. Independent human review remains outstanding.

## 4. Checking all 15 variations

A nonzero coefficient at order one or two of the squared quantity implies that the corresponding distance varies. Both certificates test the ten squared pair distances. For each body the identity
$$
 M\|q_i-C\|^2=\sum_{j\ne i}m_j s_{ij}-I
$$
allows A to test the first two coefficients of the sum at the root, where those coefficients of $I$ vanish. B computes the five centred squared radii directly.


## 5. Reproduction and proof status

Follow [VERIFY.md](VERIFY.md). The input box and all four scripts are included. The two contraction arguments supply the existence proof together with the analytic deductions above. The proof depends on the correctness of the implementations, their outward rounding and Python integer operations. No numerical integration, rounded parameter estimate or external review is used as a proof step.

`Saari5_Direct.py` shares A's arithmetic, expands the squared distances through degree 22 and checks consistency of the low-order terms. It has no existence argument of its own. `NegativeTest.py` compares the two centres, then shifts the first coordinate by $2^{-120}$ in temporary copies. Each contraction test should fail specifically at its centre-displacement check. Rejection of one altered input cannot establish general soundness.


Ten free parameters and ten even coefficient equations suggest searching for this order. A count alone gives no positive-mass, collision-free zero, no guarantee of transversality and no argument for optimality.

## 6. Related work

Literature check dated 16 December 2026. Searches covered constant inertia, finite jets, single-instant derivative cutoffs, high-order contact, five-body Newtonian examples and order 22.

- [Saari's conjecture, MathWorld](https://mathworld.wolfram.com/SaarisConjecture.html) gives the constant-inertia formulation and historical references. Here inertia is constant only to finite Taylor order.
- T. Schmah and C. Stoica, [Saari's Conjecture is True for Generic Vector Fields](https://arxiv.org/abs/math/0510012), use jet transversality for generic vector fields. The present example uses the specific Newtonian force law.
- A. Mitra and P. M. Cao, [Saari's conjecture for four equal masses in the plane, v2](https://arxiv.org/abs/2612.01111v2), concern four equal masses. Their separate [project outline, section 8](https://saariproject.web.illinois.edu/proof-outline.html) reports an order-13 witness and a lower bound of 14 for the four-body test. That comparison comes from the outline. It is not a five-body bound. See also their [working repository](https://github.com/am610/SAARI) and [issue tracker](https://github.com/am610/SAARI/issues).

No matching five-body example was identified in the material inspected. The search was limited to publicly accessible indexed material and project pages. It did not cover every appendix, ancillary file, issue discussion or unpublished manuscript. No priority claim follows.
