#import "template.typ": *
#import "macros.typ": *
#import "@preview/xarrow:0.3.1": xarrow
#import "@preview/fletcher:0.4.5" as fletcher: diagram, node, edge
#import "@preview/cetz:0.5.1": canvas, draw
#import "@preview/cetz-plot:0.1.4": plot

= Scalar Gauss--Bonnet
== The Gauss--Bonnet Scalar and the sGB Action
Given a metric $g_(mu nu)$ on a manifold $fM$ (without boundary), its associated Levi-Civita connection $nabla$, and the Riemannian curvature tensor defined by
$
  [nabla_mu, nabla_nu]X^lambda = tensor(R,+lambda,-rho mu nu) X^rho,
$
we introduce the _Gauss--Bonnet scalar_ as
$
  cal(G) = R_(mu nu rho sigma) R^(mu nu rho sigma) - 4 R_(mu nu) R^(mu nu) + R^2,
$
where $R_(mu nu) = tensor(R,+lambda,-mu lambda nu)$ is the Ricci tensor and $R = g^(mu nu) R_(mu nu)$ is the Ricci scalar. The combination $cal(G)thin dvol_g$ is sometimes also referred to as the _Euler density_. 

#text(fill:red)[
In four dimensions, which we will assume from now on, it has the property that its integral over the manifold is topological, more concretely,
$
  integral_cal(M) cal(G) thin dvol_g = 32 pi^2 chi(cal(M)),
$
with $chi(cal(M))$ the Euler characteristic of $cal(M)$.]

Thus, adding it directly to the Einstein-Hilbert action does not change the equations of motion; that is, defining
$
  S[g] = 1/(16 pi) integral_cal(M) (R + alpha cal(G)) dvol_g
$
leads to the same dynamics as general relativity. This is because the Gauss--Bonnet scalar term contributes a constant to $S[g]$, which vanishes in the action's variation.

There is, however, a way to make the $cal(G)$ term contribute to the dynamics of the theory: if we were to scale it by some function on $cal(M)$, different regions of the manifold contribute with different weight, breaking the topological nature of the integral. Since introducing arbitrary fixed functions is bad practice in theoretical physics, we should make this function dynamical; it should be a field. The simplest option here is to introduce a scalar field $phi$. We give it a standard kinetic term, and multiply $cal(G)$ by some function of it, to end up with
$
  S_"GB" [g,phi, Psi_"m"] = 1/(16 pi) integral_M (R - 1/2 g^(mu nu) nabla_mu phi nabla_nu phi + f(phi) cal(G)) dvol_g + S_"m" [g,Psi_"m"],
$<eqScalarGaussBonnetAction>
with $Psi_"m"$ the matter fields and $S_"m"$ their corresponding action. There would of course be the option to add further interaction terms, such as a coupling $h(phi) R$---however, for now, we remain with this model, which we call the _scalar Gauss--Bonnet action_.

Although the introduction of the Gauss--Bonnet scalar to the action---which include four metric derivatives---would appear to drastically alter the theory now that its contribution is no longer topological, there is a remarkable observation we can make here. If we pick $phi$ to be constant, say $phi equiv phi_0 in RR$, then its kinetic term no longer contributes, and the action breaks down to
$
  S [g,phi,Psi_"m"] &= 1/(16 pi) integral_cal(M) (R + f(phi_0)cal(G)) + S_"m" [g,Psi_"m"]\ 
  &= S_"EH" [g] + f(phi_0)/(16 pi) underbrace(integral_cal(M) cal(G) thin dvol_g,=32pi^2 chi(cal(M))) + S_"m" [g,Psi_"m"]\
  &= S_"EH" [g] + S_"m" [g,Psi_"m"] + const
$
This is the standard GR action, up to an irrelevant constant. Hence, GR solutions can potentially remain solutions in sGB, if a the constant configuration of $phi$ is allowed dynamically. In the next section, we examine its equations of motion to see under which conditions this is possible.

== The Scalar Equation of Motion and Spontaneous Scalarisation
To obtain the equation of motion for $phi$, we vary the @eqScalarGaussBonnetAction[action] with respect to it. Requiring $delta S_"GB" = 0$ for all variations leads to 
$
  Box_g phi = - f'(phi)cal(G).
$<eqsGBScalarEoM>
This now gives us an explicit way of checking which constant configurations of $phi$ are allowed dynamically, if any at all. Assuming that $phi equiv phi_0 = const$ solves the EoM, the left-hand side vanishes, and we obtain the condition
$
  f'(phi_0)cal(G) = 0.
$ 
Hence, if $cal(G) = 0$, any constant configuration for $phi$ satisfies the EoM. However, for most background metrics, we have $cal(G) != 0$; for example, in the Schwarzschild spacetime, $cal(G) = 48 M^2\/r^6$. Thus, generically, constant configurations are only allowed if 
$
  f'(phi_0) = 0,
$ 
requiring $f$ to have extrema. 

Let us suppose that a $phi_0$ exists for which $f'(phi_0) = 0$. According to our previous discussion, with this configuration, any metric that is a GR solution is also a solution of the sGB model. Suppose we have such a solution $(g,phi)$ with $phi equiv phi_0 = const$---let us consider whether it is linearly stable. To this end, we consider a small deviation $delta phi$ around the background $phi_0$, 
$
  phi = phi_0 + delta phi,
$
discarding terms $cal(O)(delta phi^2)$. Inserting into the @eqsGBScalarEoM[EoM], we find
$
  Box_g delta phi + f''(phi_0)cal(G) delta phi = 0.
$
Comparing this to a generic Klein-Gordon equation with mass $mu$,
$
  (Box_g delta - mu^2)phi = 0,
$
we identify the effective mass of $delta phi$ to be
$
  mu_"eff"^2 = -f''(phi_0)cal(G).
$
While for a Klein--Gordon, $mu^2$ is non-negative, this effective mass may take any sign. For example, for Schwarzschild, where $cal(G) = 48M^2\/r^6 > 0$ everywhere, the sign of $mu_"eff"^2$ depends entirely on whether $f$ has a maximum ($mu_"eff"^2 > 0$) or a minimum ($mu_"eff"^2 < 0$) at $phi_0$. The (local) dispersion relation for waves that can be approximated locally by $e^(-i omega t + i vk dot vx)$ in some suitable coordinate system $(t,x^i)$ reads
$
  omega^2 = vk^2 + mu_"eff"^2,
$
which can be solved for $omega$ as
$
  omega = pm sqrt(vk^2 + mu_"eff"^2).
$
For $mu_"eff"^2 >= 0$, $omega$ is real, and hence both branches have no imaginary part. If, however, $mu_"eff"^2 < 0$, for small enough $|vk|$, the argument of the square root is negative and hence $omega$ imaginary. In this case, the positive branch leads to an exponentially growing mode; this is called a _tachyonic instability_, and leads $delta phi$ to grow exponentially.

To summarise, we have discovered the following: for $-f''(phi_0) cal(G) >= 0$, constant configurations $phi equiv phi_0$ are linearly stable. The case $-f''(phi_0) cal(G) <= 0$ however opens up the possibility of tachyonic instabilities---though not guaranteeing them---which produce exponential growth of the perturbation $delta phi$. From the argument above, we can see that such exponentially growing modes become more abundant the larger the magnitude of $mu_"eff"^2$; it is a strong-field effect, and thus does not influence the weak field dynamics of e.g. the solar system (depending on coupling constants, of course).

As a last remark for this section, we should note that the exponential growth of the linearised perturbation $delta phi$ does not have to be catastrophic. Its growth rapidly makes the linearised approximation invalid, and non-linear effects kick in which depending on the model can just as rapidly slow the growth and allow for a new stable configuration to emerge.

== The Metric Equations of Motion and New Solution Branches