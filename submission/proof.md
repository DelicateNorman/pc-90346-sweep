# Extracting the full sorting energy with an arbitrarily weak helical wave

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Physics Commons PC-90346, December 2026.

## 1. Result

**Theorem.** For the annular system in [PC-90346][Q], for every $\epsilon>0$,
$$
                            A_\epsilon=A_* .
$$
The equality is of suprema. In particular the answer to the weak-limit question is yes. There is no uniform bound here on duration, number of pulses, or the distance of the wave support from the walls. The control is one deterministic common envelope for each desired accuracy.

Use $P\in[-3,7]$, $1\le R\le2$, $\chi\in\mathbb R/2\pi\mathbb Z$, area $d\mu=dR\,d\chi/(2\pi)$ and
$$
 E_P=\tfrac12(P/R-1)^2,\quad
 G_P=\tfrac{3465}{2048}\left(1-\frac{(P/R-1)^2}{4a(R)^2}\right)_+^4,\qquad
 a(R)=(3/2-1/(2R^2))^{1/3}.
$$
The equations, with $\Phi=\operatorname{Re}(A(R,t)e^{i\chi})$, are
$$
 \dot R=\partial_\chi\Phi,\qquad
 \dot\chi=\Omega(P,R)-\partial_R\Phi,\qquad
 \Omega=-E_P'=\frac{P(P-R)}{R^3}.
$$

All envelopes are smooth and compactly supported in $(1,2)\times(0,T)$, with every joint derivative of order at most two, including order zero, bounded by $\epsilon$. The payoff is $\int G_P(R)(E_P(R)-E_P(R_T))\,dP\,d\mu$, with supremum $A_\epsilon$. By area preservation, both radial marginals of each layer coupling are uniform. The least final product integral is bounded below by pairing increasing energy quantiles with decreasing population quantiles: integrate the minimum overlap $(s+t-1)_+$ of two superlevel sets of masses $s,t$. Thus the work is at most
$$
 A_*=\int_{-3}^7\left(\int_1^2 E_PG_P\,dR-
             \int_0^1 E_P^\uparrow(y)G_P^\downarrow(y)\,dy\right)dP .
$$

Only the intervals $0<P<1/4$ and $1<P<2$ need be sorted. Indeed $G$ decreases with $E/a^2$, including the cutoff, and the signs of the two radial derivatives of $E,E/a^2$ are the signs of $-P(P-R)$ and $-(P-R)((9R^2-1)P-2R)$ respectively. Outside those intervals they give the same ordering, or $E$ is constant. This upper bound and layer reduction are from the [proposal note, §3][N].

\newpage

## 2. Strategy and admissible averages

The proposal gave positive work with weak waves and optimal work with strong waves. Slowing down the strong controls would leave the drift running. Our replacement is to realize **averages between radial intervals** using resonance. The conversion from small averages to sorting uses the idea of Kolmes and Fisch [1]. That conversion alone does not give a way to realize any of the averages with a common field.

Two derivatives determine the construction:
$$
 \Omega_P=\partial_P\Omega=(2P-R)/R^3,\qquad
 \Omega_R=\partial_R\Omega=P(2R-3P)/R^4 .
$$
The former is nonzero on the open layers needing sorting. The latter vanishes there only at the possible turning line $R=3P/2$.

- Away from the turning line we sweep a narrow wave between two intervals. In moving coordinates a fixed-area region of a tilted pendulum travels with it. A volume estimate shows that the rest gives vanishing quadratic error on the transport scale. The second momentum with the same frequency does not travel with the wave over a macroscopic distance.
- To cross the turning line we use a different average on a thin interval straddling it. This also mixes a reflected strip, but that entire strip is in layers requiring no sorting, and its measure can be made small once for the whole procedure.

Work on the real space $\mathcal H=L^2([-3,7]\times[1,2],dP\,dR)$. For a drive let $K f$ be $f(P,R_T)$ averaged over the initial angle at fixed $(P,R)$. This is a contraction in $L^2$ and $L^\infty$. Its adjoint is given by the inverse motion by area preservation, also realizable on radial functions: reflect $\chi\mapsto-\chi$ and run the reversed conjugate envelope $\overline{A(R,T-t)}$. Substitution gives the reflected inverse, with the **same** drift.

Fix $\epsilon>0$. Call an operator available if it is in the strong operator closure of the convex hull of the $K$ for the given bound. This is a convex set of contractions containing the identity and closed under products. Indeed, to implement a product in expectation, give each pulse an independent uniform phase shift. Whatever the incoming angle, the relative angle is then uniform. The phases, pulse choices and durations are common to all layers. Temporal collars permit concatenation with the same bound. For finite lists, integration of the resulting operators is a strong limit of finite mixtures (approximate on any finite list of $L^2$ vectors, first using continuous data). Products pass to strong limits by contractivity. We use only ordinary measurable choices with continuous parameter dependence on compact pieces.

Thus if available operators bring $\langle G,KE\rangle$ arbitrarily close to the sorted cost, some actual finite deterministic drive does too: approximate the scalar by a finite convex combination and take a term with cost at most its mean. No operation conditions on a particle's state or on its value of $P$.

\newpage

## 3. A projection criterion

Here is a convenient way of using many very small transfers. Let $K_j$ be available symmetric contractions, also contractions on $L^\infty$, and let $c_j>0$. Write
$$
 \mathcal D_j(f)=c_j^{-1}\langle f,(I-K_j)f\rangle .
$$
For a symmetrized average of drives this equals
$$
 \frac{1}{2c_j}\,\mathbb E\int |f(P,R_T)-f(P,R)|^2\,dP\,d\mu .       \tag{3.1}
$$
This follows by expanding the square using the two equal marginals.

**Criterion.** The orthogonal projection onto a closed subspace $H$ is available if:

1. $\mathcal D_j(g)\to0$ for each $g$ in a dense subset of $H$;
2. whenever uniformly bounded functions $f_j$ converge weakly in $\mathcal H$ along a subsequence and $\mathcal D_j(f_j)\to0$ there, their weak limit belongs to $H$.

It suffices to check the first condition on a countable dense subset. Choose $t_j\to\infty$ so slowly that $t_j\mathcal D_j(g)\to0$ on that subset, by diagonalization. For bounded $f$ take
$$
 u_j=\big(I+(t_j/c_j)(I-K_j)\big)^{-1}f.
$$
This inverse is available: for $a=t_j/c_j$ it is the sum of $K_j^n$ with probabilities $(1+a)^{-1}(a/(1+a))^n$, approximable by finite mixtures. Thus $\|u_j\|_\infty\le\|f\|_\infty$. The inverse equation says $u_j$ minimizes
$$
                      \|u-f\|_2^2+t_j\mathcal D_j(u).
$$
Comparison with zero gives vanishing $\mathcal D_j(u_j)$. Every weak limit belongs to $H$. Comparison with the dense subset gives a limsup for the squared distance to $f$ at most $\operatorname{dist}(f,H)^2$. By weak lower semicontinuity and uniqueness of nearest point this proves weak convergence to the projection and convergence of the distances, hence strong convergence. Extend by contractivity from bounded data.

We will use this to produce projections averaging over prescribed intervals at each $P$ separately. On sets outside those intervals the target projection is the identity, a requirement just as significant as mixing the intervals themselves.

\newpage

## 4. An interval average away from a turning point

**Sweep lemma.** Let $J$ be a bounded open momentum interval with closure inside one of the two sorting ranges. Let $U,V$ be nonempty radial intervals with $\bar U$ strictly to the left of $\bar V$, with both closures in $(1,2)$. Throughout $\bar J$ times their closed convex hull assume $\Omega_R\ne0$. Then it is available to replace $f(P,\cdot)$ by its average on $U\cup V$ there for $P\in J$, doing nothing elsewhere.

The proof occupies §§4–9. Constants are uniform on these fixed boxes. Enlarge them slightly, keeping the strict inequalities, and write $\sigma=\operatorname{sign}\Omega_R$. Pick a design momentum $p\in J$, start $a\in U$ and finish $b\in V$. Put
$$
 \omega(r)=\Omega(p,r),\quad \beta(r)=|\omega'(r)|,\quad
 L(r)=|\Omega_P(p,r)|/\beta(r).
$$
Both $\beta$ and $L$ are bounded above and below by positive constants with bounded derivatives. The letter $r$ is the moving wave centre, not the particle radius.

Let $\delta\downarrow0$, $\gamma=\sqrt\delta$, $h=\delta^5$. Take a smooth even cutoff $0\le\xi_\gamma\le1$ equal to one on $|v|\le1-\gamma$, zero on $|v|\ge1$, with derivatives of order $m=1,2$ bounded by $C_m\gamma^{-m}$. Write
$$
 F(r,R)=2\xi_\gamma\left(\frac{R-r}{\delta L(r)}\right).
$$
During the main pulse use
$$
 \dot r=h^2\beta(r),\quad a\le r\le b,\qquad
 \dot\psi=\omega(r),\qquad A(R,t)=h^2\beta(r)F(r,R)e^{-i\psi(t)}.       \tag{4.1}
$$

Extend the same formulas one physical time unit at each end, multiplying $A$ there by smooth temporal ramps constant near the joins and zero near the outer ends. The centre extensions are $O(h^2)$. These ramps move radii by $O(h^2)$. The entire pulse has the required compact support and joint derivatives through order two bounded by $C h^2(\delta\gamma)^{-2}=o(1)$, since the phase rate and its derivative are bounded. Large total phase does not enter that estimate.

Use $\phi=\chi-\psi$ and prime for $d/dr$ during the main pulse. Its exact equations are
$$
 R'=-F\sin\phi,\qquad \phi'=\frac{\Omega(P,R)-\omega(r)}{h^2\beta(r)}
                                       -F_R\cos\phi .                \tag{4.2}
$$
In particular $|R'|\le2$. Neither (4.1) nor the ramps use the particle label $P$.

\newpage

## 5. Passage and the other root

Put $Q=\sigma(\Omega(P,R)-\omega(r))$ along a trajectory. We claim that there is a fixed large $B$ with the following properties. If $|Q|\le Bh$ occurs, take $I$ from the first to the last such time in $r$; otherwise take $I$ empty.

- Throughout $I$, $|Q|\le 2Bh$.
- On the at most two outside pieces, the change of $R$ between any two points of one piece is $O(h)$.

**Proof.** Where $|Q|\ge Bh$ use the corrected quantities
$$
 \widetilde R= R-\frac{h^2\sigma\beta F}{Q}\cos\phi,\qquad
 \widetilde Q= Q-\frac{h^2\beta\Omega_R F}{Q}\cos\phi .
$$
They differ from $R,Q$ by at most $C h^2/|Q|$. By (4.2),
$$
 |\widetilde R'|+|\widetilde Q'+\beta|
 \le C\left(\frac{h^2}{Q^2}+\frac{h^2}{\delta\gamma |Q|}\right).         \tag{5.1}
$$
Indeed $Q'=-\beta-\sigma\Omega_R F\sin\phi$ is bounded and differentiating $\cos\phi$ cancels the oscillatory terms; first derivatives of $F$ cost $O(1/(\delta\gamma))$. For fixed large $B$ and small $\delta$, $\widetilde Q$ decreases at speed at least $\min\beta/2$ there, and $|\widetilde Q-Q|\le Bh/8$. A component outside the band with both ends at the same band boundary cannot reach $2Bh$ in magnitude: at the positive boundary this violates decrease on departure and at the negative one on return. This proves the first claim, without assuming the band is visited just once.

On an outside piece integrate (5.1) using $\widetilde Q$ as variable, comparable in magnitude to $Q$ and bounded. This costs $O(h+h^2\log(1/h)/(\delta\gamma))=O(h)$, proving the second claim. Thus for the full pulse, with $R_0,R_T$ the physical endpoints,
$$
 |R_T-R_0|\le C h+2\ell,\qquad
 \ell=\int_I [F(r,R(r))\ne0]\,dr .                               \tag{5.2}
$$

**Total active time.** At each $r$, on $F\ne0$ we have $|R-r|\le C\delta$. For such $R$, the two roots in $P$ of $\Omega(P,R)=\omega(r)$ are separated, close to $p$ and $r-p$, respectively. Indeed the roots at $R=r$ have gap $|2p-r|$ bounded below. The quadratic and compactness thus give $P$-length at most $Ch$ for $|Q|\le 2Bh$. Using area preservation at every $r$ and integrating,
$$
                        \int \ell\,dP\,d\mu\le C\delta h .         \tag{5.3}
$$

\newpage

## 6. Which momenta can travel far?

Near the target root define $x=x(P,p,r)$ by
$$
           \Omega(P,x)=\omega(r),\qquad x(p,p,r)=r.
$$
This is smooth on fixed neighbourhoods. Uniformly there
$$
 x=r-\frac{\Omega_P(p,r)}{\Omega_R(p,r)}(P-p)+O((P-p)^2),\qquad
 x'=1+O(|P-p|),\quad x''=O(|P-p|).                              \tag{6.1}
$$
Derivatives here hold $P,p$ fixed.

While $r\in I$ and $F\ne0$, one of two alternatives holds:

1. $|P-p|\le (1+\gamma)\delta$, $|R-x|\le C h$;
2. $|P-(r-p)|\le C\delta$.

In fact near the first root $|P-p|=O(\delta)$, the radial derivative is bounded away from zero and (6.1) with $|R-r|\le\delta L(r)$ gives $|P-p|\le\delta+C(\delta^2+h)$. The second alternative follows from the other root in §5. Near-target momenta cannot be in the second alternative anywhere on the sweep, since $|2p-r|$ is bounded below.

Call $|P-p|\le(1-2\gamma)\delta$ the core, and the remaining part of $|P-p|\le(1+\gamma)\delta$ the edge. Three useful consequences follow.

**Distant momenta.** Outside the enlarged band only alternative 2 is possible, and for each $P$ this confines the active part of $I$ to an interval of length $C\delta$ in $r$. From (5.2)–(5.3),
$$
             \int_{\rm distant}|R_T-R_0|^2\,dP\,d\mu
                     \le C(h^2+\delta^2 h)=o(\delta h).          \tag{6.2}
$$
The measure of all these momenta need not vanish. It is the short active time per trajectory that matters.

**Near momenta.** For fixed $P$ in the enlarged band, (5.2) and the length $O(h)$ of the active radial slice give
$$
             \int |R_T-R_0|\,d\mu\le C h.                       \tag{6.3}
$$
Thus the edge contributes $O(\gamma\delta h)$ to the integrated squared displacement, using $|R_T-R_0|\le1$.

**Core tube.** For core momenta, if $\ell>0$ then $|R-x|\le C_B h$ throughout $I$. It holds at one active point and cannot fail by continuity: in a fixed neighbourhood of $x$ the slope is bounded away from zero, so leaving it would violate $|Q|\le2Bh$. Moreover on any fixed bounded range of $q=(R-x)/h$, (6.1) gives $F=2$ identically for small $\delta$, since the errors $O(\delta^2+h)$ fit inside the cutoff margin $\gamma\delta\min L$.

\newpage

## 7. A fixed region transported by the core

With fast variable $z=(r-a)/h$, the core equations on bounded $q$ are
$$
 \frac{dq}{dz}=-2\sin\phi-x',\qquad
 \frac{d\phi}{dz}=\frac{\Omega(P,x+hq)-\omega(r)}{h\beta(r)}.
$$
On the covering angle line their Hamiltonian (with $dq/dz=-H_\phi$) is
$$
 H(q,\phi,r)=\int_0^q\frac{\Omega(P,x+hu)-\omega(r)}{h\beta(r)}\,du
                         -2\cos\phi+x'\phi.
$$
On compact lifted sets,
$$
 H=H_0+O(\delta+h),\quad \partial_r H=O(\delta+h),\qquad
 H_0=\sigma q^2/2-2\cos\phi+\phi .                              \tag{7.1}
$$
Indeed the linear term in the integrand is $\Omega_R(P,x)u/\beta(r)$, with coefficient $\sigma+O(\delta)$ and $r$ derivative $O(\delta)$ by smoothness and its constant value at $P=p$. The remainder and its $r$ derivative are $O(h)$; use (6.1) for the tilt.

**Frozen well.** On the cylinder, the points with $q$ bounded for all positive and negative times of $H_0$ form a closed island $\mathcal I$ of positive finite area (including its boundary). To see this multiply by $\sigma$ and use the mechanical potential $\sigma(-2\cos\phi+\phi)$. In each period it has one minimum and one maximum, with successive maxima differing by $2\pi$ in magnitude. In one well, the closed ovals run from the minimum up to the lower adjacent maximum. At this critical energy include the loop and saddle. The loop has angular extent less than $2\pi$ and its boundary has zero area. All translates give the same island. On every other energy component the motion goes arbitrarily far downhill in at least one time direction and hence has unbounded momentum. This includes the outer branches at a saddle energy.

Choose a closed subannulus $S$ of the island bounded by two regular ovals, strictly above the minimum and below that maximum. Write $|S|$ for $dq\,d\phi/(2\pi)$ area. These annuli exhaust the island up to null sets. The area scales to $h|S|$ on the physical cylinder.

**Persistence.** All initial points of $S$ at $r=a$ stay near this annulus throughout the main sweep, uniformly in the core. Until exit from a slightly enlarged compact annulus in the same lifted well, $dH/dr=\partial_r H$ along the exact motion. Thus the change in $H_0$ is $O(\delta+h)$ by (7.1), precluding exit. The image at every $r$ differs from $S$ in scaled area by $o(1)$: it lies in an energy enlargement tending to $S$ and has equal area by preservation. This statement concerns the set, not the angle of any particular orbit.

\newpage

## 8. Accounting for all long displacements

We need a converse in measure to the transport in §7. Fix $\eta>0$. Uniformly in the core and the design parameters, the initial area of trajectories with $|R_T-R_0|\ge\eta$ **outside** the initial copy of $S$ satisfies
$$
 \limsup_{\delta\to0}\ \sup\ \frac{1}{h}
       \mu\{\text{such trajectories}\}
       \ \le C_\eta (|\mathcal I|-|S|).                          \tag{8.1}
$$
Here membership in the initial copy is tested at $a$, after the first ramp. This formulation avoids any estimate of separatrix-crossing probabilities.

Indeed by (5.2), for small $\delta$ each long trajectory has $\ell\ge\eta/4$. Throughout $I$ it has $|q|\le C_B$ by §6. Enlarge the fixed bound if necessary to contain the whole frozen island. Select a fixed mesh on the radial sweep axis of spacing at most $\eta/32$ on the whole design range. Some mesh point lies inside $I$ with distance at least $\eta/16$ from both ends.

At that mesh point the scaled state must approach the closed island uniformly as $\delta\to0$. Otherwise pass to a convergent subsequence on the compact cylinder strip, with distance bounded below. For every fixed fast time interval around that point the exact vector fields converge on bounded $q$ to the frozen field, since $h\to0$ and (7.1) holds also in first phase derivatives. The trajectories stay bounded on fast intervals of radius at least $\eta/(16h)$. Continuous dependence on each fixed interval gives a two-sided bounded frozen orbit through the limit, impossible outside $\mathcal I$. This argument uses both directions in time along the actual sweep, not negative-time controls.

At this mesh point the transported copy of $S$ already fills $|S|-o(1)$ of the scaled area of the island. The other long trajectories assigned here are disjoint from it by invertibility. The area of shrinking neighbourhoods of the island tends to $|\mathcal I|$. Multiply the remaining area by $h$ and sum over the finite mesh to obtain (8.1).

**Quadratic estimate.** Choose $p,a,b$ independently uniformly in $J,U,V$, and symmetrize with the reflected inverse as in §2. Let $K_\delta$ be this average and use $c_\delta=h\delta$ in (3.1). For a smooth test $g$ constant in $R$ on $U\cup V$ for each $P\in J$, the form tends to zero. Distant and edge parts follow from (6.2)–(6.3). In the core, displacements below $\eta$ cost at most $C_g\eta h$ per $P$ by (6.3), before division by $c_\delta$. Long displacements off $S$ cost at most $C_{g,\eta}h(|\mathcal I|-|S|+o(1))$ by (8.1). On $S$ the two radii are within $O(\delta+h)$ of $a,b$, and $P$ is within $\delta$ of $p$. The test values thus differ by $O_g(\delta+h)$, including the ramps. Integrate over the core of length at most $2\delta$, divide by $h\delta$, then exhaust the island at fixed $\eta$ and finally let $\eta\to0$.

\newpage

## 9. Why the two intervals actually mix

Let $f_\delta$ be uniformly bounded, weakly convergent to $f$ in $\mathcal H$, with vanishing scaled form. Use any fixed subannulus $S$ of positive area. By Cauchy-Schwarz and (3.1), the following expression tends to zero for every smooth compactly supported test $W$ on $J\times U\times V$:
$$
 \frac1{h\delta}\int dp\,da\,db\, W(p,a,b)
 \int_{\rm core}dP\int_{\rm initial\ copy}d\mu\,
                    [f_\delta(P,R_T)-f_\delta(P,R_0)].             \tag{9.1}
$$
The restricted measure before division is $O(h\delta)$ and the forward form alone controls the square. We suppressed fixed probability normalizations.

**Endpoint marginals.** In either physical endpoint integral use the actual area there. In the scaled coordinates centred at $x(P,p,a)$ or $x(P,p,b)$, the set of integration may be replaced by $S$ at an $o(1)$ cost in (9.1). For the main pulse this is §7. For a ramp the radial change divided by $h$ is $O(h)$; relative to the continued wave phase the angular change on these sets is $O(h+h^2/(\delta\gamma))$, since the detuning is $O(h)$ and the ramp duration is one. Hence the image or preimage of the fixed annulus changes by $o(1)$ scaled area (use its null boundary and preservation). Uniform boundedness of $f_\delta$ is enough. We have **not** replaced its arguments by nearby points.

For instance after $P=p+\delta y$, the initial term now reads
$$
 \int_{|y|\le1-2\gamma}dy\int_S\frac{dq\,d\phi}{2\pi}
 \int W(p,a,b)
 f_\delta(p+\delta y,x(p+\delta y,p,a)+h q)\,dp\,da\,db .
$$
For fixed $y,q,\phi$ change variables from $p,a$ to the two displayed arguments. The map is a translation in $p$ followed by a strictly increasing radial change with derivative $1+O(\delta)$ by (6.1). The pushed-forward test densities after integration in $b$ converge strongly in $L^2$ to $\int W(P,R,b)\,db$, uniformly in the bounded parameters, by compact support and uniform convergence of the maps and Jacobians. The same holds using $b$ in place of $a$ at the final end. Weak convergence therefore gives
$$
           2|S|\int W(P,a,b)\,[f(P,b)-f(P,a)]\,dP\,da\,db=0.
$$
So at almost every $P\in J$ the limit is constant on the union. The smooth tests of §8 are dense in this subspace: approximate its common value by smooth functions of $P$ with cutoff in $J$, extend constantly across the two intervals and taper just outside, and approximate the remaining data away from the closed boxes. Their boundaries have zero measure. Section 3 proves the sweep lemma.

\newpage

## 10. A local average across the turning line

Let $\bar J\subset (1,4/3)$. For small $d>0$ set
$$
  B_J=\{(P,R):P\in J,\ |R-3P/2|<d\},\qquad
  \iota(P,R)=(R-P,R).
$$
Require the closure of $B_J$ away from the walls. For small $d$, $\iota B_J$ lies in $1/4<P<1$, disjoint from all sorting layers, and
$$
                    |R-3P|<2d\quad\text{on }\iota B_J.             \tag{10.1}
$$
Both sets have interval sections at fixed $P$ (possibly empty).

**Bridge lemma.** The projection averaging on these open sections at each $P$, separately, and fixing everything else is available.

**Design in frequency.** The map $(P,R)\mapsto(\Omega(P,R),R)$ is one-to-one with smooth inverse on a neighbourhood of $\overline{B_J}$ on the upper root branch. Its only other preimage is given by $\iota$, since the quadratic roots sum to $R$. Choose a smooth real function $b(R,\nu)$ positive exactly on the image of $B_J$ (with coordinates ordered accordingly), zero elsewhere, compactly supported away from the walls. For instance use products of flat interval bumps in $P$ and $R-3P/2$ on this inverse chart. Then
$$
                     V(P,R)=\tfrac12|b(R,\Omega(P,R))|^2
$$
is positive exactly on the two open sets.

Take the inverse Fourier transform in $\nu$ with forward convention $\int F(R,t)e^{i\nu t}dt$. It decays rapidly with all derivatives. Cut off smoothly on growing finite time intervals, then translate each into positive time, obtaining envelopes $F_j$. Translation gives just a phase before taking absolute values. Thus the functions
$$
             V_j=\tfrac12\left|\int F_j(R,t)e^{i\Omega(P,R)t}\,dt\right|^2
$$
converge smoothly to $V$ on the compact physical domain. Each pulse will be scaled down **after** fixing its duration and shape.

\newpage

## 11. Local averaging from weak pulses

For a fixed shape $F_j$, use amplitude $\alpha F_j$ and symmetrize its radial operator with the reflected inverse. Call the result $K_{j,\alpha}$. For smooth radial observables $f(P,R)$,
$$
 \alpha^{-2}(I-K_{j,\alpha}) f
      =-\tfrac12\partial_R(V_j\partial_R f)
                 +O_j(\alpha)\|f\|_{C^3}                        \tag{11.1}
$$
in uniform norm. We recall the argument from [N, §4.1]. Smooth dependence of finite-time flows gives an expansion of the radial increment, uniform in initial points at fixed $j$. Its first coefficient is
$$
          \operatorname{Re}\left(i e^{i\chi}
                    \int F_j(R,t)e^{i\Omega(P,R)t}\,dt\right)
$$
of mean zero and second moment $V_j$. For the inverse the first displacement is its negative with initial angle shifted by the free motion, with the same two moments. Thus the second-order operator before sign reversal has form $l\partial_R+V_j\partial_R^2/2$. Integrating against constant density gives zero at each $P$ by area preservation. Integration by parts (support away from the walls) and freedom of $\partial_R f$ imply $l=\partial_R V_j/2$.

Choose $\alpha_j\downarrow0$ so small that all actual derivative bounds are met and the remainder coefficient in (11.1) tends to zero. With $c_j=\alpha_j^2$ the forms on smooth tests converge to
$$
                   \frac12\int V|\partial_R f|^2\,dP\,dR .
$$
If uniformly bounded $f_j$ with vanishing form converge weakly to $f$, Cauchy-Schwarz for the nonnegative form, tested against any smooth $g$, and (11.1) give
$$
             \int f\,\partial_R(V\partial_R g)\,dP\,dR=0 .
$$
Consequently $\partial_R(V\partial_R f)=0$ distributionally on almost every layer (test products and use a countable dense family of radial tests). The distribution $V\partial_R f$ is constant there, and zero near the walls. Thus $f$ is constant on each open section where $V>0$. No boundary condition across a zero of $V$ has been inferred.

Conversely, smooth functions constant on those sections are dense in the desired subspace. Each section is an interval and the two regions have disjoint compact momentum projections. Approximate the common values by smooth functions of $P$ in the section-length weighted norm, extend these across their respective regions and taper in arbitrarily small outer neighbourhoods. The rest is approximated away from the two closures, as in §9. These tests have zero limiting form. Section 3 proves the bridge lemma.

\newpage

## 12. Using averages as exchanges

We give the details of two approximation rules to specify exactly what operations are being composed.

**Variable endpoints.** On a momentum band with closure inside the sorting ranges, one may average two disjoint equal-length intervals on the **same** side of the turning line, with endpoints depending affinely on $P$. Assume their closures fit in the physical cylinder and their interiors lie strictly on that side. Here the side is determined by the sign of $\Omega_R$. This includes adjacent intervals, and the end of one may be the turning point. We mean an average over their union, at each $P$ in the band.

First shrink both intervals slightly and trim band ends so the strict conditions of §4 hold with a uniform margin (the entire radial segment between them has nonzero slope). Freeze the endpoints piecewise on a fine partition of the momentum band. The sweep lemma applies on each piece, with the product acting independently on the disjoint pieces. These projections converge strongly to the desired one as the mesh and trimmings go to zero: check by dominated convergence on continuous data off the boundaries and extend by contractivity. In particular arbitrary fine subintervals of such intervals are permitted.

**Exchange on constant data.** If two cells admit the preceding rule on all their subcells, their constant values can be exchanged to arbitrarily small $L^2$ error, leaving the rest unchanged. Values may depend on $P$. This is the pair-averaging procedure of [1, §§II–III]. Divide both cells into $m$ equal parts $A_i,B_j$, $1\le i,j\le m$. For each $i$ in order average $A_i$ with $B_1,\ldots,B_m$ in order.

For incoming values zero on $A$ and one on $B$, let $v_{ij}$ be the output of the indicated elementary average. Then $v_{ij}=(v_{i,j-1}+v_{i-1,j})/2$ with $v_{i0}=0$, $v_{0j}=1$ for positive indices. The final value on $B_j$ is $v_{mj}=\Pr(S_m<j)$ where $S_m$ counts failures before $m$ successes of a fair coin: trace the recurrence to a boundary. Hence
$$
        \frac1m\sum_{j=1}^m v_{mj}
          =\frac{\mathbb E(m-S_m)_+}{m}\le\sqrt{2/m}
$$
by mean $m$ and variance $2m$. Conservation and the unit box give a vanishing squared error on both cells relative to exchange. Linearity gives the general case. This asserts exchange on cell-constant inputs, not an invertible map on arbitrary data.

\newpage

## 13. Routing through the turning line

Fix a band $J$ compactly inside $(1,4/3)$ and let $R_c=3P/2$. Use radial cells of a common width $l$ with one boundary at $R_c$, arranged in consecutive rows on the left and right. Their endpoints follow $R_c$ and they fit inside the walls for every $P$ in the band. There is at least one cell on each side.

We can approximately exchange any pair of these cells on cell-constant data in the sorting layers. For the same side use §12. For opposite sides apply the averaging procedure of §12 with $m$ parts in each, $d=l/m$. For **each elementary cross average** use these steps:

1. Exchange the chosen left part with the part $(R_c-d,R_c)$, and the right part with $(R_c,R_c+d)$, omitting a redundant exchange. Both exchanges are on one side and can be approximated by finer averages from §12.
2. Use the bridge lemma at width $d$. On $J$ it averages just these adjacent parts.
3. Undo the two same-side exchanges on the new cell-constant values by the same approximation rule.

For fixed $m$ the list has finite length. Refine the same-side implementations enough at each step on the **ideal** input to make the total error arbitrarily small: contractions propagate previous errors without enlargement. In the ideal list the parts are constant at each operation. Letting $m$ be sufficiently large gives the macro exchange. The same reasoning applies to any finite permutation: prescribe the tolerances first for its finite number of transpositions, then for their substeps.

**Collateral operations.** Only the bridge averages have an additional action. Choose $m$ large enough that all such widths are at most a prescribed $d_0<1/24$. For any of the bands used above, the other momentum is of the form $P/2+u$, $P\in(1,4/3)$, $|u|<d_0$. Thus it stays in the already sorted layers $1/4<P<1$. By (10.1), over **all** bands and repeated operations the extra action is confined there to $|R-3P|<2d_0$. The resulting change in the product integral on those layers is at most $C d_0$ for bounded input and bounded $G$, independently of the length of the list. This bound is for the available limiting projections; the actual drives approximate a fixed finite product in $\mathcal H$ afterwards. We do not multiply a small per-pulse leakage estimate by an uncontrolled number of pulses.

\newpage

## 14. Sorting and the order of limits

For completeness fix a desired accuracy and the size bound $\epsilon>0$. Write $\mathcal C(f,g;P)$ for the minimum product cost of layer couplings of uniform radial marginals. Replacing either bounded function by a bounded approximation changes **every** coupling cost by at most the radial $L^1$ error times a bound on the other function. This holds also for the minimum.

Retain compact subintervals inside $(0,1/4)$, $(1,4/3)$ and $(4/3,2)$, discarding arbitrarily small total momentum length. In the middle range use cells following $R_c$ as in §13; on the other two use a fixed radial grid since there is no interior turn. More explicitly take width $l$ small compared with the retained middle range's minimum wall clearance of $R_c$. Subdivide each momentum range into bands of length at most $l^2$. In each band take consecutive full cells on both sides up to the walls, retaining only those that fit for the entire band. For the fixed grids start at the inner wall. Discarding a wall cell if needed, the leftover radial length is uniformly $O(l)$ since the turning radius moves by at most $3l^2/2$. Endpoints of intervals have measure zero.

Approximate both $E$ and $G$ on each retained cell by their values at the cell centre at the band midpoint, and set both approximations to zero on the leftover wall pieces. The integrated errors tend to zero by uniform continuity and boundedness. With the approximations the minimum is obtained by pairing the two lists of equal cells in opposite order; the wall zeros can also be held fixed at a cost error $O(l)$. Indeed forcing the leftover to be fixed can be done in any coupling by removing pairs involving it and reconnecting the unmatched marginals outside. The reconnected mass is at most the leftover length, with uniformly bounded cost. On the equal cells the superlevel argument of §1 is exact for the opposite permutation. The permutation is common throughout each band.

Apply §§12–13 to place the observable $E$ in the desired order against the original population. The cost errors on the sorting layers are arbitrarily small by the finite list construction and contractivity (or $L^1$ contraction for the data replacements, by the averaging formulas). The omitted momentum lengths and the collateral strip cost arbitrarily little. Elsewhere the limiting operators act as the identity.

Finally approximate the resulting finite product on $E$ by actual mixtures as in §2. The order is: fix grids and all finite lists to the desired accuracy, then approximate each needed projection sufficiently well on its given inputs. No uniform rate of strong convergence of the projections is needed. Choose one realization by the scalar cost bound. This yields one admissible drive with work arbitrarily close to $A_*$ and proves the theorem. $\square$

\newpage

## 15. Scope, checks and references

The construction gives no efficient time bound. The pendulum width $h$ tends to zero faster than the radial envelope width, and even one pulse in (4.1) takes order $h^{-2}$ physical time. The radial projections are limits of averages of admissible controls; they are not claimed to be individual invertible Hamiltonian motions. The deterministic conclusion is for the integrated energy. This does not establish exact attainment or simultaneous pointwise sorting by a finite drive.

The kinetic model is the prescribed one in the question, without self-consistent electric fields or a driver energy penalty. No stability claim for other plasmas is implied. In particular the two sorting ranges and the second-root geometry enter essentially. The finite tests supplied with this note check identities and controls, not the infinite-time conclusion.

**Prior work.** The rotating-frame well and the distinction between passage and capture are standard in resonance theory [2,3]. Swept waves have been studied for particle control in different physical models [4,5]. We make no claim to originate that mechanism or the diffusive rearrangement procedure [1]. Here the common-control issue requires, in particular, control of the unwanted branch, long-passage error, weak limits for both transported marginals, and a way around the turning line. We have given the estimates used here rather than invoking an adiabatic capture formula.

- X. Zhang and Z. Cui, [PC-90346, proposal #3221][Q] and [Work from a single helical potential][N], §§2–6, especially the layer reduction and the finite weak-pulse expansion. The unrestricted control theorem there is not used.
- [1] E. J. Kolmes and N. J. Fisch, [Recovering Gardner Restacking with Purely Diffusive Operations](https://arxiv.org/pdf/2009.03882v2), the two-region subdivision and recurrence.
- [2] D. Vainchtein, A. Neishtadt and I. Mezić, [On passage through resonances in volume-preserving systems](https://arxiv.org/pdf/nlin/0604047v1), §4, especially (6).
- [3] A. I. Neishtadt, A. A. Vasiliev and A. V. Artemyev, [Capture into resonance and escape from it in a forced nonlinear pendulum](https://arxiv.org/pdf/1309.6501v1).
- [4] D. V. Makarov, M. Yu. Uleysky and S. V. Prants, [Control of atomic transport using autoresonance](https://arxiv.org/pdf/1309.7805v1).
- [5] E. Gudinetsky, T. Miller, I. Be'ery and I. Barth, [Autoresonant Removal of Fusion Products in Mirror Machines](https://arxiv.org/pdf/2402.18687v3).

[Q]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3221
[N]: https://github.com/DelicateNorman/helical-plasma-work/tree/bc438e540e945ab3a063fa8061cd98e6be215d80
