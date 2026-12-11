#import "template.typ": *
#import "macros.typ": *
#import "@preview/xarrow:0.3.1": xarrow
#import "@preview/fletcher:0.4.5" as fletcher: diagram, node, edge
#import "@preview/cetz:0.5.1": canvas, draw
#import "@preview/cetz-plot:0.1.4": plot

= Initial Data
== Deriving CTT and CTTK
The starting point for any initial data formulation are the ADM constraints,
$
  macron(R) + K^2 - K_(i j) K^(i j) - 16 pi rho &= 0,\
  mnabla_i K - mnabla_j tensor(K,+j,-i) + 8 pi j_i &= 0.
$<eqStartID>
Here, $K_(i j)$ is the extrinsic curvature, $K = gamma^(i j) K_(i j)$ its trace, and $macron(R)$ the Ricci scalar associated with the Levi-Civita connection $mnabla$ compatible with $gamma_(i j)$. The energy density $rho$ and energy current $j_i$ are the projections of the energy-momentum tensor we introduced in a preceding section; they source the constraints. The unknown dergrees of freedom in the above equation are $(gamma_(i j), K_(i j))$---a total of 12 unknown functions, fixed by only 4 equations. This means that there is substantial freedom in choosing initial data. It is, however, unclear what can be chosen freely and what is subsequently fixed by the constraints.

To make reasonable choices on which degrees of freedom we specify and which are fixed by the constraints, we must further decompose the variables $(gamma_(i j), K_(i j))$. We do this by successively splitting them and presenting the intermediate forms of the @eqStartID[constraints]. As a first step, we split the extrinsic curvature $K_(i j)$ into its trace and traceless parts as
$
  K_(i j) = A_(i j) + 1/3 gamma_(i j) K.
$
This (purely algebraic) step turns the constraints into
$
  macron(R) + 2/3 K^2 - A_(i j) A^(i j) - 16 pi rho &= 0,\
  2/3 mnabla_i K - mnabla_j tensor(A,+j,-i) + 8 pi j_i &= 0.
$
Next, we perform a similar step for the metric: we extract a conformal factor as
$
  gamma_(i j) = psi^4 tilde(gamma)_(i j).
$
Before stating the new form of the constraints with this split of variables, we should introduce some more conventions. Firstly, since we now have two metrics, raising and lowering indices is no longer a unique operation. To resolve this, we adopt the convention that a quantity without $tilde$ has its indices raised and lowered by $gamma_(i j)$ and its inverse, whereas quantities with a $tilde$ have their indices raised with $tilde(gamma)_(i j)$ and its inverse. Note that in general, $tilde(gamma)^(i j) != gamma^(i k) gamma^(j ell) tilde(gamma)_(k ell)$; it is defined by
$
  tilde(gamma)^(i k) tilde(gamma)_(k j) = tensor(delta,+i,-j).
$
Further, since when splitting $gamma_(i j)$ into $psi$ and $tilde(gamma)_(i j)$, the metric available to compute Christoffel symbols is now $tilde(gamma)_(i j)$, we should write everything in terms of its Levi-Civita connection $tnabla$. Further, we also need to reexpress the Ricci scalar $macron(R)$ in terms of the one associated with $tnabla$, denoted by $tilde(R)$. Concretely, we have the relationships
$
  tensor(Gamma,+k,-i j) &= tensor(tilde(Gamma),+k,-i j) + tensor(C,+k,-i j),\
  tensor(C,+k,-i j) &= 2 psi^(-1)(tensor(delta,+k,-i) diff_j psi + tensor(delta,+k,-j) diff_i psi - tilde(gamma)_(i j) tilde(gamma)^(k ell) diff_ell psi)\
  macron(R) &= psi^(-4) tilde(R) - 8 psi^(-5) Delta_(tilde(gamma)) psi,\
  Delta_tilde(gamma) psi &= tilde(gamma)^(i j) tnabla_i tnabla_j psi.
$
Carrying out these substitutions, the constraints turn into
$
  psi^(-4) tilde(R) - 8 psi^(-5) Delta_tilde(gamma) psi + 2/3 K^2 - A_(i j) A^(i j) - 16 pi rho &= 0,\
  2/3 tnabla_i K - tnabla_j tensor(A,+j,-i) - 6 psi^(-1) tensor(A,+j,-i) diff_j psi+ 8 pi j_i &= 0.
$
To decouple these equations a bit more, we would like to get rid of the $sim diff psi$ term in the momentum constraint. For this, $tensor(A,+j,-i)$ must acquire a monomial factor in $psi$ such that the covariant derivative acting on it gives a factor of $-6$; that is, we need to introduce a $tilde(A)_(i j)$ such that 
$ 
  tensor(A,+i,-j) = psi^(-6) tensor(tilde(A),+i,-j).
$ 
To get a relationship between the corresponding $A_(i j)$ and $tilde(A)_(i j)$, we recall that $tilde$-quantities have their indices lowered with $tilde(gamma)_(i j)$, to arrive at
$
  A_(i j) = gamma_(i k) tensor(A,+k,-j) = psi^(4) tilde(gamma)_(i k) psi^(-6) tensor(tilde(A),+k,-j) = psi^(-2) tilde(A)_(i j). 
$
In a similar computation, we establish that
$
  A^(i j) = psi^(-10) tilde(A)^(i j) quad => quad A_(i j) A^(i j) = psi^(-12) tilde(A)_(i j) tilde(A)^(i j).
$
In terms of $(psi,tilde(gamma)_(i j), K, tilde(A)_(i j))$, the constraints now read
$
  psi^(-4) tilde(R) - 8 psi^(-5) Delta_tilde(gamma) psi + 2/3 K^2 - psi^(-12) tilde(A)_(i j) tilde(A)^(i j) - 16pi rho &= 0,\
  2/3 tnabla_i K - psi^(-6) tnabla_j tensor(tilde(A),+j,-i)+ 8 pi j_i &= 0.
$
This is more or less how far we can get with algebraic splitting of degrees of freedom. To get further, we need to incorporate differential conditions to meaningfully separate qualitatively distinct degrees of freedom. Since both $psi$ and $K$ are scalar functions which cannot be split further, and the action of $tnabla$ annihilates $tilde(gamma)_(i j)$, we are left to consider $tilde(A)_(i j)$. Concretely, we split it into a transverse and longitudinal part as
$
  tilde(A)_(i j) = tilde(A)_(i j)^"TT" + \(tilde(LL) W\)_(i j),
$
where $tilde(A)_(i j)^"TT"$ is the transverse part of $tilde(A)_(i j)$, that is,
$
  tnabla^i tilde(A)_(i j)^"TT" = 0, 
$
and $\(tilde(LL) W\)_(i j)$ is the longitudinal remainder. This is motivated by the fact that a divergence of $tilde(A)_i j$ appears in the momentum constraint, to which a transverse component would not contribute. In particular, this splitting is unique, in the sense that 
$
  \(tilde(LL) W\)_(i j) = tnabla_i W_j + tnabla_j W_i - 2/3 tilde(gamma)_(i j) tnabla_k W^k 
$
for a unique#footnote[up to the kernel of $tilde(LL)$, which corresponds to conformal Killing vectors of the initial slice.] vector field $W$. This explains the suggestive notation $tilde(LL) W$: we can think of $tilde(LL)$ as a differential operator.

In terms of the variables $(psi, tilde(gamma)_(i j), K, tilde(A)_(i j)^"TT", W^i)$, the constraint equations read
$
  psi^(-4) tilde(R) - 8 psi^(-5) Delta_tilde(gamma) psi + 2/3 K^2 - psi^(-12) tilde(A)_(i j) tilde(A)^(i j) - 16pi rho &= 0,\
  2/3 tnabla_i K - psi^(-6) Delta_tilde(LL) W_i+ 8 pi j_i &= 0.
$
Here, 
$
  Delta_tilde(LL) W^i = tnabla_j \(tilde(LL) W\)^(j i) = tnabla^2 W^i + 1/3 tnabla^i (tnabla_j W^j) + tensor(tilde(R),+i,-j) W^j
$
is the longitudinal Laplacian. Typically, these equations are presented with a leading factor of 1 for the Laplacian terms, and with the sources moved to the right-hand side:
$
  Delta_tilde(gamma) psi - 1/8 psi tilde(R) - 1/12 psi^5 K^2 + 1/8 psi^(-7) tilde(A)_(i j) tilde(A)^(i j) &= -2 pi psi^5 rho,\
  Delta_tilde(LL) W_i - 2/3 psi^6 diff_i K &= 8 pi psi^6 j_i. 
$<eqCTTDecomposition>
Let us review these equations. Firstly, we examine the variables $(psi, tilde(gamma)_(i j), K, tilde(A)_(i j)^"TT", W^i)$; $psi$ is a single scalar degree of freedom, $tilde(gamma)_(i j)$ has 6, $K$ brings in one, $tilde(A)_(i j)^"TT"$ two (symmetric transverse traceless), and $W^i$ three. This makes for a total of 13, one more than we started with. Obviously, we introduced some redundancy by splitting off the conformal factor $psi^4$. This can be removed by imposing e.g.
$
  det tilde(gamma) = 1.
$
A further observation to be made here is that $tilde(A)_(i j)^"TT"$ appears only algebraically. To interpret it, we note that in the linearised theory---in the transverse-traceless gauge---we have $tilde(A)_(i j)^"TT" approx dot(h)_(i j)$, meaning that $tilde(A)_(i j)^"TT"$ can be assoiated with gravitational wave degrees of freedom.

Technically speaking, also $rho$ and $j_i$ are variables of the constraint equations. Since, however, they are derived from the matter action and depend on the (usually independently specified) matter field configurations, we treat them as specifiable by default. 

From the @eqCTTDecomposition[decomposition], we can obtain various initial data formulations by picking which variables to fix and which to solve for, which we outline in the following subsections.

=== Conformal Transverse-Traceless (CTT)
This is arguably the most standard formulation for initial data. We choose as freely specifiable the variables $(tilde(gamma)_(i j),K,tilde(A)_(i j)^"TT")$, and solve the equations for the remaining four, that is, for $(psi, W^i)$. Typically, one chooses $K = tilde(A)_(i j)^"TT" = 0$, which corresponds to maximal slicing and no TT gravitational wave content. This breaks down the equations to
$
  Delta_tilde(gamma) psi - 1/8 psi tilde(R) + 1/8 psi^(-7) tilde(A)_(i j) tilde(A)^(i j) &= - 2 pi psi^5 rho,\
  Delta_tilde(LL) W^i &= 8pi psi^10 j^i.
$<eqD.1.19>
On a flat background, with $tilde(gamma)_(i j) = hat(gamma)_(i j)$ the Euclidean metric, this further simplifies to 
$
  Delta_hat(gamma) psi + 1/8 psi^(-7) tilde(A)_(i j) tilde(A)^(i j) &= -2pi psi^5 rho,\
  Delta_hat(gamma) W^i +1/3 hat(nabla)^i \(hat(nabla)_j W^j\) &= 8 pi psi^(10) j^i
$<eqCTTSimplified>
The associated homogeneous linear principal part equations, 
$
  Delta_hat(gamma) psi &= 0, quad Delta_hat(gamma) W^i + 1/3 hat(nabla)^i (hat(nabla)_j W^j) = 0,
$
can actually be solved (up to puncture points $vy_((i))$ as written in cartesian coordinates $vx = (x^i)$. Introducing the offset coordinates $vx_((i)) = vx - vy_((i))$, such solutions take the Bowen-York form
$
  psi_0 (vx) &= 1+sum_((i)) M_((i))/(2|vx_((i))|),\
  vW_0 (vx) &= sum_((i))(-(7 vP_((i)))/(4|vx_((i))|)  - ((vx_((i)) dot vP_((i)))vx_((i)))/(4|vx_((i))|^3) + (vx_((i)) times vS_((i)))/(|vx_((i))|^3))
$
where we denote $vW = (W^i)$ etc. Here, $M_((i))$, $vP_((i))$ and $vS_((i))$ are the respective bare mass, ADM momentum and ADM angular momentum associated with the asymptotic end of the puncture.

To solve the full inhomogeneous equations, we can write 
$
  psi = psi_0 + u, quad W^i = W^i_0 + V^i, 
$
where $(u,V^i)$ are regular functions on the initial slice, which we then solve the full nonlinear @eqCTTSimplified for.
=== Conformal Transverse-Traceless with $K$ (CTTK)
Although the assumption of $K=0$ in CTT simplifies the equations, we can make use of the fact that it appears algebraically in the Hamiltonian constraint to our advantage. In particular, we note that $K^2$ and $rho$ appear with the same sign and power of $psi$---we can hence remove the source from the Hamiltonian constraint by choosing
$
  -1/12 psi^5 K^2 = -2pi psi^5 rho quad <=> quad K^2 = 24 pi rho.
$
This turns the constraints into
$
  Delta_tilde(gamma) psi - 1/8 psi tilde(R) + 1/8 psi^(-7) tilde(A)_(i j) tilde(A)^(i j) = 0,\
  Delta_tilde(LL) W_i = pm 2 sqrt((6 pi)/rho) psi^6 diff_i rho + 8pi psi^(10) j^i. 
$
This hence removes two non-linear terms from the Hamiltonian constraint while modifying the source term of the momentum constraint. We note that since $K^2 >= 0$, this requires $rho>=0$ to work. For most sensible matter, this is satisfied, but might not hold for EFT gravity where the energy-momentum tensor contains effective sources from higher order curvature terms. 
=== CTT Without Conformal Flatness
There are many reasons to want to pick other conformal backgrounds than the flat metric $tilde(gamma)_(i j) = hat(gamma)_(i j)$---for example, Kerr admits no conformally flat slices, meaning that we cannot reproduce a single Kerr black hole with the Bowen-York construction. This does not contradict the fact that we can produce black hole spacetimes with angular momentum; these spacetimes simply also contain gravitational radiation, known as "junk radiation". 

Having motivated why we would want to move to curved backgrounds, let us discuss its implications. We again assume $K = 0$ and $A_(i j)^"TT"$, but remain with a general metric $tilde(gamma)_(i j)$. The constraints for this scenario are given by @eqD.1.19, which we repeat in more complete form below:
$
  Delta_(hat(gamma)) psi - 1/8 psi tilde(R) + 1/8 psi^(-7) tilde(A)_(i j) tilde(A)^(i j) &= - 2pi psi^5 rho,\
  tnabla^2 W^i + 1/3 tnabla^i (tnabla_j W^j) + tensor(tilde(R),+i,-j) W^j &= 8pi psi^10 j^i.
$
Naively, one might think that the Bowen-York approach works just the same here---after all, we were able to ignore the non-principal terms before, and the new $sim tilde(R)$ terms should not obstruct this further. However, there is a more fundamental issue than getting additional terms. More specifically, the connection and thus the differential operators are different, so the Bowen-York form of $psi$ and $W^i$ no longer necessarily solve the corresponding principal homogeneous equations
$
  Delta_tilde(gamma) psi &= 0,\
  tnabla^2 W^i + 1/3 tnabla^i tnabla_j W^j &= 0.
$
At this point, we should note that this is merely one of many problems that emerge from a non-flat $tilde(gamma)_(i j)$. Instead of continuing to list these, let us briefly go over some ideas of how one could attempt to make non-flat $tilde(gamma)_(i j)$ work.

Let us take a step back and consider what the Bowen-York solutions provided us with. Concretely, they allowed us to split off a singular part as an analytical expression, leaving us to solve for the smooth corrections $(u,V^i)$ numerically. A priori, however, it is not a god-given requirement that we must have an analytical expression for the singular part; we could just as well solve for it  numerically, with appropriate boundary conditions at the punctures. Alternatively, if the deviation of $tilde(gamma)_(i j)$ from a flat background is "small" in some appropriate sense of the word, we might be able to use the analytical Bowen-York singular part and absorb their deviations from the correct singular part into the smooth corrections $(u,V^i)$. This would of course require a rigorous analysis of whether $(u,V^i)$ remain smooth, but is certainly an approach worth entertaining. 

At this point, one might also start to wonder what even constitutes a sensible alternative to a flat conformal background. The answer to this depends on the goal one wants to achieve. For example, to obtain more accurate initial data for boosted or spinning black holes---with less junk radiation---one can use as a starting point boosted versions of a Schwarzschild or Kerr black hole and extract conformal geometries and associated conformal factors from them.

== Conformal Thin Sandwich (CTS)
In this section, we review the Conformal Thin Sandwich (CTS) formalism for constructing initial data. It will turn out to be useful in finding initial data that describes quasi-equilibrium spacetimes, such as BBH in quasicircular orbits, some time away from merger.
=== Deriving the CTS Constraints
We start by making the same initial substitutions as for CTT,
$
  gamma_(i j) &= psi^4 tilde(gamma)_(i j), &wide&& K_(i j) &= A_(i j) + 1/3 gamma_(i j)K,\
  A_(i j) &= psi^(-2) tilde(A)_(i j), &<=>&quad& A^(i j) &= psi^(-10) tilde(A)^(i j), 
$ 
again adopting the convention that (non-)$tilde$-quantities have their indices lowered and raised by $tilde(gamma)_(i j)$ ($gamma_(i j)$). This brings us to the form
$
  Delta_tilde(gamma) psi - 1/8 tilde(R) psi - 1/12 K^2 psi^5 + 1/8 tilde(A)_(i j) tilde(A)^(i j) psi^(-7) &= -2 pi rho psi^5,\
  tnabla_k tilde(A)^(k i) - 2/3 (tnabla^i K) psi^6 = 8 pi j^i psi^(10).
$
for the constraints.

From here, we deviate from how CTT separated the remaining degrees of freedom in $tilde(A)_(i j)$. Instead of splitting into transverse and longitudinal contributions, we go back to the @eqADM[ADM evolution equations], specifically the one relating the extrinsic curvature to the time derivative of the metric, the equation
$
  diff_t gamma_(i j) &= cal(L)_beta gamma_(i j) - 2 alpha K_(i j).
$
We can rearrange this for $K_(i j)$ to obtain
$
  K_(i j) = 1/(2alpha)(cal(L)_beta gamma_(i j) - diff_t gamma_(i j)).  
$
Taking its trace-free part leaves us with
$
  A_(i j) = 1/(2alpha) (cal(L)_beta gamma_(i j) - diff_t gamma_(i j))^"TF",
$
which we should now re-express in terms of $psi$ and $tilde(gamma)_(i j)$. We note that
$
  cal(L)_beta gamma_(i j) &= cal(L)_beta (psi^4 tilde(gamma)_(i j)) = psi^4 cal(L)_beta tilde(gamma)_(i j) + 4 psi^3 (cal(L)_beta psi) tilde(gamma)_(i j) \
  &= psi^4 (tnabla_i tilde(beta)_j + tnabla_j tilde(beta)_i) + 4/psi (fL_beta psi) gamma_(i j),
$
with the conformal shift $tilde(beta)^i = beta^i$ and $tilde(beta)_i = tilde(gamma)_(i j) tilde(beta)^j = psi^(-4) gamma_(i j) beta^j = psi^(-4) beta_i$. Analogously,
$
  diff_t gamma_(i j) = psi^4 diff_t tilde(gamma)_(i j) + 4/psi (diff_t psi) gamma_(i j).
$
Since for both of these expressions, the second term is proportional to the metric and hence pure trace, only the first respective terms contribute. Consequently,
$
  tilde(A)_(i j) &= psi^6/(2alpha) (tnabla_i tilde(beta)_j + tnabla_j tilde(beta)_i - diff_t tilde(gamma)_(i j))^"TF"\
  &= psi^6/(2 alpha) (tnabla_i tilde(beta)_j + tnabla_j tilde(beta)_i - 2/3 tilde(gamma)_(i j) tnabla_k tilde(beta)^k - tilde(u)_(i j))\
  &= psi^6/(2 alpha) (\(tilde(LL) tilde(beta)\)_(i j) - tilde(u)_(i j)),
$
where
$
  tilde(u)_(i j) &= (diff_t tilde(gamma)_(i j))^"TF" = diff_t tilde(gamma)_(i j) - 1/3 tilde(gamma)_(i j) tilde(gamma)^(k ell) diff_t tilde(gamma)_(k ell)\
  &= diff_t tilde(gamma)_(i j) - 2/3 tilde(gamma)_(i j) diff_t log sqrt(tilde(gamma)).
$
We now further introduce the conformal lapse as $tilde(alpha) = psi^(-6) alpha$, to find
$
  tilde(A)_(i j) = 1/(2 tilde(alpha)) (\(tilde(LL) tilde(beta)\)_(i j) - tilde(u)_(i j)).
$
This reparametrisation turns the constraint equations into 
$
  Delta_tilde(gamma) psi -1/8 tilde(R) psi - 1/12 K^2 psi^5 + 1/8 tilde(A)_(i j)tilde(A)^(i j) psi^(-7) &= - 2 pi rho psi^5,\
   Delta_tilde(LL) tilde(beta)^i - tnabla_k tilde(u)^(k i) -2 tilde(A)^(i k) tnabla_k tilde(alpha) - 4/3 tilde(alpha)(tnabla^i K) psi^6 &= 16 pi tilde(alpha) j^i psi^(10).
$ 
=== Imposing the CTS Choices
To decide on a sensible split of the variables $(psi, tilde(gamma)_(i j), K, tilde(alpha),tilde(beta)^i, tilde(u)^(i j))$, we have to review what we want our initial data to look like, physically speaking. Let us say that we want to produce initial data for a binary black hole system, far enough from merger that the amount of gravitational radiation is minimal and we can assume that it is quasi-stationary (that is, has an approximate timelike Killing vector). Then, there exists a coordinate system in which the metric coefficients are approximately constant along the integral curves of the approximate symmetry. In this scenario, the shift---which quantifies the coordinate motion relative to normal observers---encodes the _motion_ of the black holes. Put differently, the coordinate system is initially comoving with the black holes, so that the black holes remain at the same coordinate values and that the _coordinates themselves_ carry them around the spacetime. 

This tells us the following: We should impose $diff_t tilde(gamma)_(i j) = 0$ initially, which implies $tilde(u)^(i j) = 0$. As with CTT, it is convenient to further impose $tilde(gamma)_(i j)$, e.g. by making it flat. Out of the remaining six variables $(psi,K,tilde(alpha),tilde(beta)^i)$, we now have to pick two to impose values for, with the remaining four being solved for. We choose to specify $K$ and $tilde(alpha)$, since this gives us the ability to pick e.g. maximal slicing, and to select an initial (conformal) lapse. This leaves us to solve for $(psi,tilde(beta)^i)$, which should contain the punctures. 

A convenient choice is $tilde(gamma)_(i j) = hat(gamma)_(i j)$ (flat), $tilde(u)^(i j) = 0$, $tilde(alpha) = 1$, for now leaving $K$ unspecified. This breaks down the equations to
$
  Delta_hat(gamma) psi - 1/12 K^2 psi^5 + 1/8 tilde(A)_(i j) tilde(A)^(i j) psi^(-7) &= -2pi rho psi^5,\
  Delta_hat(LL) tilde(beta)^i -4/3 (hat(nabla)^i K) psi^6 &= 16 pi j^i psi^(10).
$ 
Further imposing maximal slicing, $K = 0$, simplifies this further to
$
  Delta_hat(gamma) psi + 1/8 tilde(A)_(i j) tilde(A)^(i j) psi^(-7) &= -2pi rho psi^5,\
  Delta_hat(LL) tilde(beta)^i &= 16 pi j^i psi^(10).
$
which we can solve with an approach analogous to the Bowen-York puncture data from the CTT section.

=== Extended Conformal Thin Sandwich (XCTS)

