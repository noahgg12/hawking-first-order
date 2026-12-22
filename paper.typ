#set document(title: "Hawking radiation of an interacting field at first order", author: "Noah Gibson")
#let ink = rgb("#191919")
#let soft = rgb("#5c5c5c")
#let blue = rgb("#257de0")
#let orange = rgb("#f47230")
#let aqua = rgb("#00b894")
#set page(paper: "us-letter", margin: (x: 1.18in, top: 1.0in, bottom: 0.88in),
  header: context if counter(page).get().first() > 1 [
    #set text(8.5pt, fill: soft)
    #smallcaps[Hawking radiation of an interacting field at first order] #h(1fr) #counter(page).display()])
#set text(font: "New Computer Modern", size: 10.5pt, fill: ink, lang: "en")
#show math.equation: set text(font: "New Computer Modern Math")
#set par(justify: true, leading: 0.62em, spacing: 0.62em, first-line-indent: 1.4em)
#set heading(numbering: "1.1")
#show heading.where(level: 1): it => block(above: 1.9em, below: 0.9em, text(12.5pt, weight: "bold", it))
#show heading.where(level: 2): it => block(above: 1.35em, below: 0.7em, text(10.5pt, weight: "bold", it))
#show link: set text(fill: rgb("#1c4f8f"))
#show ref: set text(fill: rgb("#1c4f8f"))
#show ref: it => {
  let e = it.element
  if e != none and e.func() == math.equation { link(e.location(), [(#counter(math.equation).at(e.location()).first())]) } else { it }
}
#set math.equation(supplement: none)
#show math.equation.where(block: true): set block(above: 0.95em, below: 0.95em)
// short formulas are not broken at the end of a line
#show math.equation.where(block: false): it => context if measure(it).width < 1.15in { box(it) } else { it }
#set enum(numbering: "(i)", indent: 0.4em, spacing: 0.6em)
#set list(indent: 0.4em, spacing: 0.6em)
#show list: set block(above: 0.9em, below: 0.95em)
#show enum: set block(above: 0.8em, below: 0.8em)
#set footnote.entry(separator: line(length: 25%, stroke: 0.4pt))

// numbered equation with a label
#let eqn(lab, e) = [#math.equation(block: true, numbering: "(1)", e.body)#label(lab)]
// theorem-like environments, one global count
#let env(kind, lab, title: none, body) = [#figure(kind: "thm", supplement: kind, numbering: "1", caption: none,
  { if title != none [ (#title)]; [. ]; emph(body) })#label(lab)]
#show figure.where(kind: "thm"): set block(breakable: false)
#show figure.where(kind: "thm"): it => block(width: 100%, breakable: false, above: 1.15em, below: 1.0em,
  align(left)[#set par(first-line-indent: 0pt)
    *#it.supplement #context counter(figure.where(kind: "thm")).display("1")*#it.body])
#let theorem = env.with("Theorem")
#let lemma = env.with("Lemma")
#let prop = env.with("Proposition")
#let proof(of: none, body) = block(width: 100%, above: 0.9em, below: 1.05em)[
  _Proof#if of != none [ of #of]._ #body#h(0.6em)#h(1fr)$square$]
#let remark(title, body) = block(width: 100%, above: 1.05em, below: 1.05em)[#set par(first-line-indent: 0pt)
  _Remark (#title)._ #body]
#show figure.where(kind: image): set figure.caption(separator: [. ])
#show figure.where(kind: table): set figure.caption(separator: [. ], position: top)
#show figure.caption: it => block(width: 94%, text(9pt, it))
#show figure.where(kind: image): set par(justify: true)

#let scr = $cal(I)$
#let ang(x) = $chevron.l #x chevron.r$
#let jb(x) = $chevron.l #x chevron.r$
#let Tr = $cal(T)$
#let Rf = $cal(R)$
#let dvol = $upright("dvol")$
#let wick(x) = $class("normal", :) #x class("normal", :)$
#let up = "up"
#let inn = "in"

// ------------------------------------------------------------------ title
#align(center)[
  #v(0.25in)
  #text(17pt, weight: "bold")[Hawking radiation of an interacting field\ at first order]
  #v(0.7em)
  #text(11pt)[Noah Gibson]
  #v(0.15em)
  #text(9.5pt, fill: soft)[Working draft, 22 December 2026#footnote[Prepared with the help of an AI system. The proofs have not been checked by an independent expert. Scripts for every number are in the folder of this file.]]
]
#v(0.9em)
#block(inset: (x: 0.42in))[
  #set text(9.5pt)
  #set par(first-line-indent: 0pt, leading: 0.58em)
  *Abstract.* A massless scalar field with interaction $lambda phi^4\/4!$ lives on the spacetime of a spherically symmetric star that collapses to a black hole. We prove that at first order in $lambda$ the state seen at future null infinity converges at late times. The statement covers all $n$-point functions of the detected field, smeared in time and angle, and all interaction points, before, during and after the collapse. The limit is stationary. It depends neither on the collapse nor on the choice of renormalization. Its two-point function is thermal at the Hawking temperature, as in the free theory: only the grey-body factors change, because the radiation scatters on the potential $1/2 lambda chevron.l phi^2 chevron.r$ of the hole's own quantum atmosphere. But the limit is no longer Gaussian: it has a connected four-point function, which we give explicitly and prove to be nonzero. The energy flux in each angular mode converges as well. Summed over the modes, the interaction multiplies the late luminosity by $1-(1.364 plus.minus 0.002) times 10^(-3) lambda$ and the number of emitted quanta by $1-(2.014 plus.minus 0.006) times 10^(-3) lambda$. These error bounds are proved with the help of a computer. The proof of convergence uses one published decay theorem for waves on Schwarzschild spacetime and standard facts on heat kernels and Hadamard states.
]
#v(0.5em)

= Introduction

Hawking's calculation @hawking concerns a free field. Fredenhagen and Haag @fh gave it the form of a statement about states: whatever the details of the collapse, a late detector far away finds the state that is now named after Unruh. What happens when the field interacts with itself? The question is listed as problem G2 in a collection of open problems @g2. It asks whether the state near future null infinity converges at late times, order by order in the coupling, and it asks for the first correction: does it change only the grey-body factors, or also the thermal spectrum?

This paper answers both questions at first order, for a massless scalar field with interaction $lambda phi^4\/4!$ and a spherically symmetric collapse. In short:

- _The first-order state converges_ (@thm:conv). This holds for every $n$-point function of the detected field. No interaction point is excluded, however early or far away.
- _The spectrum stays thermal_ (@thm:limit). In the two-point function the interaction changes the grey-body factors $Gamma_l$ and nothing else. The change is that of the transmission probability when the potential $1/2 lambda F chevron.l phi^2 chevron.r$ is added to the wave equation, with $chevron.l phi^2 chevron.r$ taken in the Unruh state.
- _The radiation is no longer Gaussian_ (@prop:nong). The limit has a connected four-point function, and it is not zero. So it is not thermal radiation that has merely passed a modified filter.
- _The energy flux converges_ (@thm:flux). This holds in each angular mode, at a sharp time. The luminosity is the sum of the limits.
- _The effect is small_ (@thm:size). A repulsive interaction lowers the late luminosity by $0.136%$ at $lambda=1$. The number comes from a computation with proven error bounds.

For free fields there are the results of @fh, the recent argument of Gralla, Mizuno and Salamat @gms, and rigorous results with rates for bosons by Alford @alford. With interaction, Bouvier and Gérard @bg proved convergence to a thermal state for a $1+1$ dimensional fermion model. Leahy and Unruh @lu studied $lambda phi^4$ in two dimensions, and Collini, Moretti and Pinamonti @cmp the thermal factor for tunnelling through a horizon with a $phi^3$ interaction. For a massive field and a collapsing thin shell Akhmedov, Godazgar and Popov @agp found corrections at order $lambda^2$ that grow with time. In four dimensions Emelyanov @emelyanov found the one-loop mass term $1/2 lambda chevron.l phi^2 chevron.r$ of our model in the Unruh state, near the hole and far from it, but not its effect on the emission. We know of no earlier proof of convergence for an interacting field in four dimensions, and of no earlier value for the first-order change of the emission.

*Why first order needs a proof.* There are three difficulties. First, Hawking radiation fills all of space at late times. So the state does not approach the Unruh state at fixed rate everywhere, and it is far from the static vacuum even at large radius. Second, the interaction acts at all times. The points before the collapse form an infinite region in which the state is a different one. Third, the thermal distribution diverges at low frequency, like $1\/k$, while the interaction does not decay in time.

The three are met as follows. Instead of the state we estimate its _rate of change_ under a common shift of both points in time. This rate vanishes far away, because there the collapse has not yet been noticed, and so ordinary decay of waves applies to it (@sec:free). Interaction points before the collapse are moved into complex time, where the positivity of energy makes everything decay (@sec:early). And the low frequencies are harmless because the barrier around the hole lets waves of frequency $k$ through only with amplitude $O(k)$ (@sec:modes). For the energy flux, which refers to a single time, positivity of energy is used once more (@sec:flux).

*What is not claimed.* Nothing is said here about order $lambda^2$ and higher, massive fields, or collapses without spherical symmetry. @sec:scope lists the limits of the result.

= Setting and results <sec:setting>

== The collapsing star

Units are $ℏ=c=k_B=1$ and $2M=1$, so the Hawking temperature is $T_H=1\/4pi$. Let $(cal(M),g)$ be a smooth, globally hyperbolic, spherically symmetric spacetime with a regular center. For $t<0$ it contains a static star, with metric $-alpha^2 dif t^2+h$. From $t=0$ on the star collapses. Outside the star the metric is
$ -F dif t^2+F^(-1) dif r^2+r^2 dif Omega^2 , quad F=1-1/r , quad x=r+log(r-1) , quad u=t-x , quad v=t+x . $
The surface of the star crosses the horizon $r=1$ and falls in. In the exterior we use the measure
#eqn("eq:mu", $ dif mu=F/r^2 dif t dif x dif Omega , quad quad integral_(-infinity)^infinity F/r^2 dif x=integral_1^infinity (dif r)/r^2=1 . $)
The finiteness of the second integral is used all the time. A hat multiplies by radii: $hat(phi)=r phi$ and $hat(W)(y,y')=r r' W(y,y')$.

== The free field and the detector

The free field obeys $square phi=0$. Its state $omega$ is quasi-free, and before the collapse it is the ground state of the static star. Let $W(y,y')=omega(phi(y) phi(y'))$. Ground states have the Hadamard singularity @sv and the wave equation preserves it, so $W$ is Hadamard on $cal(M)$.

At future null infinity $scr^+$ the field has the limit $Phi(u,Omega)=lim r phi$. The detector measures
$ N(f)=integral f(u,Omega) thin partial_u Phi(u,Omega) dif u dif Omega , quad f in cal(D)=C_c^infinity (RR times SS^2) . $
The derivative is there for a reason: the variance of the undifferentiated field $r phi$ grows like $log r$ as $r->infinity$. A detector that is switched on at the late time $T$ has $f^T (u,Omega)=f(u-T,Omega)$. The basic object is its correlation with the field,
#eqn("eq:F", $ F_f (y)=omega(N(f) phi(y)) . $)
It is a smooth function of $y$. For real $f$ it is real when $y$ is not in the past of $scr^+$, since $N(f)$ and $phi(y)$ then commute.

== The interaction

Let $g$ be a smooth cutoff of compact support and $V_g=integral g thin phi^4\/4! dvol$. The interacting state is given by Bogoliubov's formula. A detector at $scr^+$ is never in the past of the support of $g$. So on products $A$ of the $N(f)$ the formula is
$ omega_(lambda,g) (A)=omega(S^(-1) A S)=omega(A)+lambda omega_g^((1)) (A)+O(lambda^2) , quad omega_g^((1)) (A)=-i omega([A,V_g]) . $
Letting $g->1$ also in the distant past produces the interacting vacuum of the star before the collapse. @sec:vac gives the proof at first order.

The products $phi^4$ and $phi^2$ are local and covariant @hw1. Let $q(y)=omega(phi^2 (y))$ be the local square, defined by subtracting the Hadamard singularity. Then $phi^4=wick(phi^4)+6 q thin wick(phi^2)+3 q^2$, with normal ordering in the state $omega$. The only freedom that matters at this order is $q->q+c_0 R_g$, where $R_g$ is the scalar curvature and $c_0$ a real constant @hw1. It is zero outside the star. Below, $q$ stands for any one of these choices.

By Wick's theorem, for real $f_i$ and with $F_i=F_(f_i)$,
#eqn("eq:w", $ w_2 [f_1,f_2;g]=integral g thin q thin "Im"(F_1 F_2) dvol , quad w_4 [f_1,...,f_4;g]=2 integral g thin "Im"(F_1 F_2 F_3 F_4) dvol , $)
extended to complex $f_i$ by linearity, determine the whole first-order state:
#eqn("eq:wick", $ omega_g^((1)) (N(f_1) dots.c N(f_n))=sum_(I subset {1,...,n}, thin abs(I)=2,4) w_(|I|) [f_I;g] thick omega(product_(j in.not I) N(f_j)) . $)
Each $w$ is a connected function of the first-order state. As cutoffs take $g_m=chi((|tilde(t)|+r)\/m)$ with $m->infinity$, where $chi in C_c^infinity (RR)$ is one near zero and $tilde(t)$ is a smooth time function, equal to $t$ in the static region and for large $r$. Behind the horizon $g_m$ may be cut off in any smooth way: points there do not contribute to @eq:w, because the $F_i$ are real.

== The Unruh state

Fix a degree $l$. A solution $r phi=e^(-i k t) psi(x)$ obeys
#eqn("eq:mode", $ -psi''+V_l psi=k^2 psi , quad V_l=F((l(l+1))/r^2+1/r^3) . $)
For $k!=0$ let $psi_k^inn$ and $psi_k^up$ be the solutions that come in from infinity and up from the past horizon:
#eqn("eq:inup", $ psi_k^inn -> cases(Tr e^(-i k x),e^(-i k x)+Rf e^(i k x)) quad quad psi_k^up -> cases(e^(i k x)+Rf' e^(-i k x) quad & (x->-infinity),Tr e^(i k x) & (x->+infinity).) $)
Here $psi_(-k)=overline(psi_k)$, $|Tr|^2+|Rf|^2=1$ and $Rf'=-overline(Rf) Tr\/overline(Tr)$. The grey-body factor is $Gamma_l (k)=|Tr_l (k)|^2$. With
$ n(k)=1/(1-e^(-4 pi k)) , quad nu(k)=1/(e^(4 pi k)-1) , quad theta(k)=1_(k>0) , $
the Unruh state $omega_U$ is the quasi-free state on the exterior with two-point function
#eqn("eq:WU", $ hat(W)_U (y,y')=sum_(l,m) Y_(l m) (Omega) overline(Y_(l m) (Omega')) integral_RR (dif k)/(4 pi k) e^(-i k(t-t')) [n(k) psi_k^up (x) overline(psi_k^up (x'))+theta(k) psi_k^inn (x) overline(psi_k^inn (x'))] . $)
This is the state constructed in @dmp, as we check in @sec:app. Write $F_f^U$ for @eq:F and $q_U (r)$ for the local square in this state. Let $w_2^U$ and $w_4^U$ be the integrals @eq:w over the whole exterior with $g=1$, $F^U$ and $q_U$, and let $omega_U^((1))$ be the functional that they define through @eq:wick, with $omega_U$ in place of $omega$.

== Results

#theorem("thm:conv", title: "convergence")[
  Let $f_1,...,f_n in cal(D)$.
  + For every $T$ the limits $w_2 [f_1^T,f_2^T]$ and $w_4 [f_1^T,...,f_4^T]$ of @eq:w as $g->1$ exist. They do not depend on $chi$.
  + The integrals $w_2^U$ and $w_4^U$ converge absolutely.
  + As $T->infinity$, $w_2 [f_1^T,f_2^T]->w_2^U [f_1,f_2]$ and $w_4 [f_1^T,...,f_4^T]->w_4^U [f_1,...,f_4]$. Consequently
  $ lim_(T->infinity) omega^((1)) (N(f_1^T) dots.c N(f_n^T))=omega_U^((1)) (N(f_1) dots.c N(f_n)) quad "for every" n . $
  The limit is stationary. It does not depend on the star, on the collapse, or on the constant $c_0$.
]

#theorem("thm:limit", title: "the limit")[
  + _Two-point function._ Let $f=f(u) Y_(l m)$ and $f'=f'(u) overline(Y_(l m))$, with $tilde(f)(k)=integral f(u) e^(-i k u) dif u$. Then
    #eqn("eq:two", $ omega_U (N(f) N(f'))+lambda thin w_2^U [f,f']=integral_RR (k dif k)/(4 pi) [theta+(Gamma_l+lambda thin delta Gamma_l) (n-theta)](k) thin tilde(f)(k) tilde(f)'(-k) , $)
    with
    #eqn("eq:dG", $ delta Gamma_l (k)=1/k "Im"(overline(Tr_l (k)) integral_(-infinity)^infinity U psi_k^inn psi_k^up dif x) , quad U=1/2 F q_U . $)
    This $delta Gamma_l$ is the derivative at $lambda=0$ of the transmission probability through the potential $V_l+lambda U$.
  + _Four-point function._ For $f_i=f_i (u) Y_i$ with spherical harmonics $Y_i$ of degree $l_i$,
    #eqn("eq:four", $ w_4^U=B/(64 pi^3) "Im" integral dif^4 k thin delta(k_1+dots.c+k_4) product_(i=1)^4 tilde(f)_i (k_i) integral_(-infinity)^infinity F/r^2 product_(i=1)^4 g_(k_i)^((l_i)) (x) dif x , $)
    where $B=integral Y_1 Y_2 Y_3 Y_4 dif Omega$ and $g_k^((l))=n(k) Tr_l (k) overline(psi_k^up)+theta(k) Rf_l (k) overline(psi_k^inn)$. The formula holds for real $f_i$ and real harmonics and extends by linearity. The function $w_4^U$ is not identically zero, not even for $l_1=dots.c=l_4=0$. All other connected functions vanish at first order.
]

Since $k(n(k)-theta(k))=abs(k) nu(abs(k))$, formula @eq:two says that the detector finds quanta of frequency #box($k>0$) and degree $l$ at the mean rate
$ (dif k)/(2 pi) thin (Gamma_l (k)+lambda thin delta Gamma_l (k))/(e^(4 pi k)-1) $
per angular mode, on top of the vacuum. The Boltzmann factor is that of the free theory. This answers the question of @g2 at first order, for the two-point function. Part (ii) shows that this is not the whole answer: the quanta are now correlated.

A detector in $cal(D)$ is smeared in time. The energy flux is a statement about a single time.

#theorem("thm:flux", title: "energy flux")[
  Let $Y$ be a real spherical harmonic of degree $l$ and let $N_Y (u)=integral Y thin partial_u Phi(u,Omega) dif Omega$, a detector that is sharp in time.
  + At the orders $1$ and $lambda$ the two-point function of $N_Y (u)$ and $N_Y (u')$, minus its vacuum value $(4 pi)^(-1) integral_0^infinity k thin e^(-i k(u-u')) dif k$, is a continuous function of $u$ and $u'$. Its value $e_Y (u)$ at $u'=u$ is the energy flux in the mode $Y$.
  + As $u->infinity$, at both orders,
    #eqn("eq:flux", $ e_Y (u) -> 1/(2 pi) integral_0^infinity (k thin (Gamma_l+lambda thin delta Gamma_l)(k))/(e^(4 pi k)-1) dif k . $)
  + The sum of these limits over all modes converges absolutely.
]

The limit is taken in each mode, and the sum comes afterwards. A remark in @sec:flux explains why the order matters.

The energy flux at $scr^+$ is the limit of $r^2 T_(u u)$. It is $(partial_u Phi)^2$, as in the free theory, because the interaction enters $r^2 T_(u u)$ only through $lambda r^2 phi^4\/4!$, which falls off like $r^(-2)$ up to logarithms. The late luminosity $L$ is the sum over all modes of the limits @eq:flux. The late rate $dot(N)$ of emitted quanta is defined in the limit state, by @eq:two. They are
#eqn("eq:LN", $ L=sum_l (2l+1)/(2 pi) integral_0^infinity (k thin Gamma_l)/(e^(4 pi k)-1) dif k , quad quad dot(N)=sum_l (2l+1)/(2 pi) integral_0^infinity Gamma_l/(e^(4 pi k)-1) dif k , $)
with $Gamma_l+lambda thin delta Gamma_l$ in place of $Gamma_l$. We restore the mass $M$ of the hole.

#theorem("thm:size", title: "size of the correction")[
  To first order in $lambda$ the late luminosity and the late rate of emitted quanta are
  #eqn("eq:result", $ L&=(7.438687 plus.minus 0.000001) times 10^(-5) thin M^(-2) thin [1-(1.364 plus.minus 0.002) times 10^(-3) lambda] , \
    dot(N)&=(6.648539 plus.minus 0.000001) times 10^(-4) thin M^(-1) thin [1-(2.014 plus.minus 0.006) times 10^(-3) lambda] . $)
]

The bounds are strict: each number lies in the interval that is given. The proof is in @sec:proof. It is computer-assisted: the numbers are reduced to finitely many operations, and a program carries these out and adds up a bound for every error. @sec:size discusses the result.

#figure(kind: image, placement: auto, caption: [The collapse, schematically, with light rays at 45°. The gray region is the star. Before the slice $S_0$ and at large radius the state is that of the static star. After $S_0$ all points outside the horizon are in vacuum. Interaction points are divided into early and late ones by a smooth cutoff between $S_0$ and $S_1$. The dashed line bounds the past of a detector at the late time $T$.])[
  #let W = 3.15in
  #let s = W / 5.6
  #let H = 7.25 * s
  #let p(x, y) = (x * s, H - y * s)
  #let ln(..a, st: 0.7pt + ink, fill: none, close: false) = {
    let q = a.pos()
    place(curve(stroke: st, fill: fill, curve.move(p(..q.at(0))), ..q.slice(1).map(c => curve.line(p(..c))), ..if close { (curve.close(),) }))
  }
  #let cub(a, b, c, d, st: 0.7pt + ink) = place(curve(stroke: st, curve.move(p(..a)), curve.cubic(p(..b), p(..c), p(..d))))
  #let lab(x, y, body, c: ink, size: 9pt) = place(dx: x * s, dy: H - y * s, text(size, fill: c, body))
  #box(width: W, height: H)[
    #place(curve(fill: rgb("#e7e7e4"), stroke: none, curve.move(p(0, 0)), curve.cubic(p(0.95, 1.5), p(1.15, 2.6), p(1.02, 3.6)),
      curve.cubic(p(0.93, 4.5), p(0.75, 5.6), p(0.42, 7)), curve.line(p(0, 7)), curve.close(mode: "straight")))
    #cub((0, 0), (0.95, 1.5), (1.15, 2.6), (1.02, 3.6), st: 0.6pt + soft)
    #cub((1.02, 3.6), (0.93, 4.5), (0.75, 5.6), (0.42, 7), st: 0.6pt + soft)
    #ln((0, 0), (0, 7), st: 0.7pt + ink)
    #ln((0, 0), (5, 5), (3, 7))
    #ln((0, 4), (3, 7), st: 1.1pt + ink)
    #ln(..range(0, 25).map(i => (i * 3 / 24, 7 + if calc.odd(i) { 0.07 } else { -0.0 })), st: 0.6pt + ink)
    #cub((1.22, 5.55), (2.0, 5.2), (3.6, 4.85), (5, 5), st: 1.2pt + blue)
    #cub((1.5, 6.0), (2.4, 5.75), (3.8, 5.12), (5, 5), st: 1.2pt + orange)
    #ln((3.55, 6.45), (0, 2.9), (1.45, 1.45), st: (paint: soft, thickness: 0.7pt, dash: "dashed"))
    #ln((3.42, 6.58), (3.68, 6.32), st: 3pt + aqua)
    #lab(3.72, 6.62)[detector]
    #lab(4.35, 6.0)[$scr^+$]
    #lab(3.0, 2.85)[$scr^-$]
    #lab(1.2, 6.82, size: 8.5pt)[black hole]
    #place(dx: 2.18 * s, dy: H - 6.42 * s, rotate(-45deg, text(8.5pt)[horizon]))
    #lab(2.6, 5.0, c: ink)[$S_0$]
    #lab(1.16, 6.2, c: ink)[$S_1$]
    #lab(0.13, 2.0, c: soft, size: 8.5pt)[static\ star]
    #lab(2.05, 3.9, size: 8.5pt)[early points]
    #lab(3.2, 6.08, size: 8.5pt)[late\ points]
    #lab(5.05, 5.12)[$i^0$]
  ]
] <fig:collapse>

= Waves of one frequency <sec:modes>

Constants $C$ and $c>0$ may change from line to line. In this section they do not depend on the degree $l$, unless they are written $C_l$ or $c_l$.

#lemma("lem:bound", title: "uniform bound")[
  $|psi_k^inn (x)|+|psi_k^up (x)|<=C(l+1)$ for all $k!=0$, all $x$ and all $l$.
]
#proof[
  Put $cal(E)=|psi'|^2+(k^2-V_l)|psi|^2$. By @eq:mode, $cal(E)'=-V'_l abs(psi)^2$. The potential has a single maximum: as a function of $s=1\/r in (0,1)$ its derivative is $s$ times a quadratic that is non-negative at $s=0$, negative at $s=1$ and has leading coefficient $-4$. So $cal(E)$ first decreases and then increases, and it is at most the larger of its limits at $x->plus.minus infinity$. By @eq:inup these are at most $2k^2 (1+|Rf|^2)<=4k^2$. Hence $cal(E)<=4k^2$ everywhere.

  Where $V_l<=k^2\/2$ this gives $|psi|^2<=8$. Where $k^2\/2<V_l<k^2$ it gives $|psi'|<=2|k|$. This set consists of at most two intervals, each with an end where $V_l=k^2\/2$. It is empty unless $k^2<=2 max V_l<=C(l+1)^2$, so a part of bounded length has length at most $C(l+1)\/|k|$. The part in $6\/5<=r<=3$ is of this kind. So is the part in $r<=6\/5$, because there $V'_l>=V_l\/4$, and $V_l$ changes at most by a factor of two. In the part $r>=3$ we have $k^2\/2<V_l<=(l+1)^2\/r^2$, so $r<=2(l+1)\/|k|$. Altogether $|psi|<=C(l+1)$ on this set. Where $V_l>=k^2$, which is an interval, $(|psi|^2)''=2|psi'|^2+#box($2(V_l-k^2)|psi|^2>=0$)$. A convex function is largest at the ends of the interval, where the bound is known.
]

At zero frequency let $phi_0=r P_l (2r-1)$, which is bounded at the horizon, and $phi_infinity=r Q_l (2r-1)$, which is $O(r^(-l))$ at infinity. No solution has both properties.

#lemma("lem:low", title: "low frequencies")[
  + For all $k!=0$, $x$ and $l$ we have $|Tr_l (k)|<=C(l+1)^3 abs(k)$ and $|psi_k^inn|<=sqrt(2) thin abs(Tr_l (k)) thin phi_0$. As $k->0$, $psi_k^inn=Tr_l (k)(phi_0+o(1))$ locally uniformly.
  + For $l>=1$ and $|k|<=(l+1)\/8$ we have $|Tr_l (k)|<=C e^(-c l)$.
  + Let $|k|<=1$. For some $x_1$, $psi_k^up=kappa_k (phi_infinity+o(1))$ near $x_1$ with $c_l abs(k)<=|kappa_k|<=C_l abs(k)$, and $|psi_k^up (x)|<=C_l abs(k)(1+|x|)$ for $x<=x_1$.
]
#proof[
  (i) Write $psi^inn=Tr phi_0 h$. The function $phi_0$ solves @eq:mode at $k=0$. It is positive and increasing, and it is $1$ at the horizon. So $(phi_0^2 h')'=-k^2 phi_0^2 h$, and $h$ behaves like $e^(-i k x)$ at the horizon. Hence
  $ (|h'|^2+k^2 abs(h)^2)'=-4 (phi'_0)/phi_0 abs(h')^2<=0 , quad quad |h|<=sqrt(2) , quad |h'|<=sqrt(2) thin abs(k) . $
  This is the second bound. The function $p=h'+i k h$ obeys $(e^(-i k x) p)'=-2(phi'_0\/phi_0) e^(-i k x) h'$. So $|p|<=2 sqrt(2) thin abs(k) log phi_0$, and since $(e^(i k x) h)'=e^(i k x) p$,
  #eqn("eq:h", $ |h(x)-e^(-i k x)|<=2 sqrt(2) thin abs(k) integral_(-infinity)^x log phi_0 dif x' . $)
  This is the last claim. For the first one note that the zeros of $P_l$ lie in $(-1,1)$, symmetrically about zero. So $l\/s<=P'_l (s)\/P_l (s)<=l\/(s-1)$ for $s>1$, which gives $F(l+1)\/r<=phi'_0\/phi_0<=#box($(l+1)\/(r-1)$)$ and
  #eqn("eq:grow", $ (phi'_0)^2-V_l phi_0^2>=(l+1) F/(2 r^2) phi_0^2 quad quad "for" r>=r_2=4(l+1) . $)
  Since $P_l (s)<=(s+sqrt(s^2-1))^l$, we have $log phi_0<=log r+2 l "arsinh" sqrt(r-1)$, and the integral in @eq:h up to $r_2$ is at most $C(l+1)^3$. Let $|k|<=c(l+1)^(-3)$ with small $c$. Then $|h|^2>=1\/2$ at $r_2$, and by @eq:grow the function $cal(E)$ of the last proof, taken for $psi^inn\/Tr=phi_0 h$, is there at least
  $ phi_0^2 ((l+1) F/(2 r_2^2) abs(h)^2-2 (phi'_0)/phi_0 abs(h) abs(h'))>=c phi_0^2/(l+1)>=c . $
  Beyond the maximum of $V_l$ it increases to its limit, which is at most $4k^2\/|Tr|^2$. So $|Tr|<=C abs(k)$. For all other $k$ the claim follows from $|Tr|<=1$.

  (ii) For $3\/2<=r<=2$ we have $V_l>=l(l+1)\/8>=2k^2$, so $V_l-k^2>=kappa^2$ with $kappa=l\/4$. The function $b=|psi^up|$ is positive and obeys $b''>=(V_l-k^2) b>=kappa^2 b$ there, and $b<=C(l+1)$ by @lem:bound. By comparison with a hyperbolic cosine, $b<=C(l+1) e^(-c l)$ in the middle of the interval. There the conserved flux gives $|k| abs(Tr)^2<=b abs(psi')$, and $cal(E)<=4k^2$ gives $|psi'|<=2|k|+V_l^(1\/2) b$. So $|Tr|^2<=2b+C(l+1) b^2\/|k|$. This proves the claim for $|k|>=e^(-c l)$. For smaller $|k|$ use (i).

  (iii) Normalize $psi^up$ at a point $x_1$ so that $|psi|+|psi'|=1$. The conserved flux $"Im"(overline(psi) psi')$ is then at most one. At infinity it equals $k a^2$, with $a$ the amplitude, and there $cal(E)->2k^2 a^2<=2|k|$. Beyond the maximum of $V_l$ the function $cal(E)$ increases to this limit. So a limit $y$ of the normalized solutions as $k->0$ obeys $y'^2-V_l y^2<=0$ there. By @eq:grow this excludes a component along $phi_0$, so $y$ is a multiple of $phi_infinity$. Next, $phi_infinity$ is unbounded at the horizon, so $phi'_infinity$ has a nonzero limit there and $(phi'_infinity)^2-V_l phi_infinity^2>0$ for $x_1$ sufficiently negative. In the original normalization $cal(E)[psi^up]<=4k^2$, which gives the upper bound on $kappa_k$. For $x<=x_1$, $|psi'|<=2|k|+V_l^(1\/2) abs(psi)$ with $V_l^(1\/2)$ integrable gives the last claim. Finally $cal(E)->2k^2 (1+|Rf'|^2)>=2k^2$ at the horizon, and up to $x_1$ it decreases by $integral V'_l abs(psi)^2<=C k^2 integral_(-infinity)^(x_1) V'_l (1+|x|)^2 dif x$, which is at most $k^2$ if $x_1$ is sufficiently negative. So $cal(E)(x_1)>=k^2$, which is the lower bound.
]

#prop("prop:FU", title: "the detector function in the Unruh state")[
  For $f=sum f_(l m) (u) Y_(l m)$ in $cal(D)$,
  #eqn("eq:FU", $ hat(F)_f^U (y)=-i/(4 pi) sum_(l,m) integral_RR tilde(f)_(l m) (k) e^(i k t) g_k^((l)) (x) dif k thin Y_(l m) (Omega) . $)
  The sum converges absolutely, $hat(F)_f^U$ is bounded, and $integral abs(hat(F)_f^U)^2 dif mu<infinity$.
]
#proof[
  Let $f$ have one component. Let $y$ in @eq:WU go to $scr^+$. The part of the modes that depends on $v$ drops out after smearing, by the Riemann–Lebesgue lemma. What is left is $Tr e^(-i k u)$ for $psi^up$ and $Rf e^(-i k u)$ for $psi^inn$. The derivative $partial_u$ gives $-i k$, which cancels the $1\/k$ in @eq:WU. This is @eq:FU.

  The functions $g_k^((l))$ are at most $C(l+1)^4$, uniformly in $k$ and $x$. Indeed $n(k)$ is bounded for $|k|>=1$, it is at most $C\/|k|$ for $|k|<=1$, and there $|Tr_l|<=C(l+1)^3 abs(k)$ by @lem:low. The rest is @lem:bound. For $f in cal(D)$ the functions $tilde(f)_(l m) (k)$ decrease faster than any power of $l+|k|$. So the sum in @eq:FU converges absolutely and is bounded. By Plancherel in $t$ and on the sphere, $integral abs(hat(F)_f^U)^2 dif t dif Omega<=C_f$ for each $x$, and @eq:mu gives the last claim. Finally, @eq:FU extends from finite sums to all of $cal(D)$: smeared in $y$ with a test function $h$, the left side is the reading of the solution $W_U (dot,h)$. This solution has a smooth limit at $scr^+$, by @lem:slow and @prop:settle, whose proofs do not use the present proposition. So both sides are continuous in $f$.
]

In terms of hatted functions the volume element cancels all powers of $r$ but those in $dif mu$:
#eqn("eq:hat", $ q thin F_1 F_2 dvol=(r^2 q) thin hat(F)_1 hat(F)_2 dif mu , quad quad F_1 F_2 F_3 F_4 dvol=hat(F)_1 hat(F)_2 hat(F)_3 hat(F)_4 dif mu . $)
So once $r^2 q_U$ is known to be bounded (@lem:square), @prop:FU proves part (ii) of @thm:conv. The four-point integral converges because two factors are square integrable and two are bounded.

= The free state settles <sec:free>

== Slices and decay of waves

Fix $r_e<1$ close to 1 and a small constant $c$. Let $S_0$ and $S_1$ be spacelike slices with
$ S_0={t=-2c r} , quad S_1={t=-c r} quad "for" r>=R_1 , $
which cross the horizon at places where the star has already fallen through $r=r_e$, with $S_1$ to the future of $S_0$ (@fig:collapse). This is possible if $R_1$ is large. The time function $tilde(t)$ equals $t$ for $r>=R_1$ and is regular across the horizon, with $partial_t tilde(t)=1$. Let $x_+$ be a smooth function of $r$, equal to $x$ for $r>=R_1$ and bounded for smaller $r$. Put
$ sigma=tilde(t)-x_+ , quad quad jb(a)=1+abs(a) . $
For large $r$, $sigma=u$. At bounded $r$, $sigma$ is the time that has passed, up to a constant.

We say that a bound on a slice holds _with scaled derivatives_ if it survives finitely many applications of $r partial_r$ and rotations, for $r<=2R_1$ of all derivatives, and if each $partial_t$ improves it as stated. The one deep input is the following theorem.

#theorem("thm:tataru", title: [Tataru @tataru, Theorem 1.4 and Corollary 1.5])[
  Let $phi$ be a smooth solution of $square phi=0$ in the region $r>=r_e$, $tilde(t)>=0$. Then
  $ |hat(phi)|<=C cal(N) jb(sigma)^(-2) , quad abs(partial_t hat(phi))<=C cal(N) jb(sigma)^(-3) , quad cal(N)=sum_(R=1,2,4,...) R a_R , $
  where $a_R$ is the supremum of $R^2 abs(phi)+R^3 abs(partial_t phi)$ over the shell $r tilde R$ of the slice $tilde(t)=0$, with finitely many scaled derivatives.
]

#lemma("lem:slow", title: "slowly decaying data")[
  Let $phi$ solve $square phi=0$ in $r>=r_e$ to the future of $S_0$ or $S_1$, with data on that slice that obey one of the following bounds with scaled derivatives.
  + If the data vanish for $r>=2R_1$, then $|hat(phi)|<=C jb(sigma)^(-2)$.
  + If $|phi|<=r^(-2)$ and each $partial_t$ gains $r^(-1)$, then $|hat(phi)|<=C jb(sigma)^(-1)$.
  + If $|phi|<=(m+r)^(-2)$ with $m>=1$ and each $partial_t$ gains $(m+r)^(-1)$, then at every point of $scr^+$
    $ abs(partial_u hat(phi)(u,Omega))<=C (1+log jb(u))/(m+jb(u))^2 . $
  In (i) and (ii) a time derivative of $hat(phi)$ gains a factor $jb(sigma)^(-1)$. Rotations and further time derivatives keep all bounds.
]
#proof[
  Between the given slice and $tilde(t)=0$ a shell $r tilde R$ evolves for a time of order $R$ only. After rescaling by $R$ the geometry there is uniformly bounded. So the data on $tilde(t)=0$ obey the same bounds, up to constants. Rotations and $partial_t$ commute with $square$ and keep the bounds on the data. Now (i) is @thm:tataru.

  Split the data smoothly into shells $r tilde R=2^j$. For a point with $jb(sigma)>=R\/8$ use @thm:tataru, which gives $C R a_R jb(sigma)^(-2)$. For $jb(sigma)<R\/8$ the wave from the shell is still at $r>=R\/6$. There put $u=R tilde(u)$ and $r=R\/tilde(s)$. Then
  $ r^(-2) g=-(1-tilde(s)/R) tilde(s)^2 dif tilde(u)^2+2 dif tilde(u) dif tilde(s)+dif Omega^2 , quad 0<=tilde(s)<=6 , $
  is a bounded family of smooth metrics, up to and including $scr^+$ at $tilde(s)=0$. Since $hat(phi)$ solves the conformally invariant wave equation of this metric, it is bounded by its data, $|hat(phi)|<=C a_R\/R$, and a time derivative gains $1\/R$.

  In case (ii) $a_R<=C$, and
  $ sum_(R<=8 jb(sigma)) R jb(sigma)^(-2)+sum_(R>8 jb(sigma)) R^(-1)<=C jb(sigma)^(-1) . $
  With one time derivative the sums are $sum R jb(sigma)^(-3)+sum R^(-2)<=C jb(sigma)^(-2)$. In case (iii) apply the same to the solution $partial_t phi$, for which $a_R<=C R^2 (m+R)^(-3)$. At $sigma=u$ the sums are
  $ jb(u)^(-2) sum_(R<=8 jb(u)) R^3/(m+R)^3+sum_(R>8 jb(u)) R/(m+R)^3<=C (1+log jb(u))/(m+jb(u))^2 , $
  and this is (iii).
]

== The vacuum of the static star

For $t<0$ the wave equation reads $partial_t^2 phi=-A phi$, where $A$ is a positive, uniformly elliptic operator in divergence form, self-adjoint in $L^2$ with weight $alpha^(-1) sqrt(det h)$. Let $K(z;bold(x),bold(y))$ be the kernel of $1/2 A^(-1\/2) e^(-z A^(1\/2))$ for $"Re" z>0$. The vacuum has $W(t,bold(x);t',bold(y))=K(i(t-t')+0;bold(x),bold(y))$. Let $d$ be the distance of $bold(x)$ and $bold(y)$.

#lemma("lem:kernel")[
  + $|K(z;bold(x),bold(y))|<=C ("Re" z)^(-2)$ for all $z$ with $"Re" z>0$.
  + $|K(z;bold(x),bold(y))|<=C (|z|+d)^(-2)$ if $|"Im" z|<=b ("Re" z+d)$, with a constant $b>0$.
  + Let $bold(x)$ and $t$ stay in a compact set. Then $W(t,bold(x);t',bold(y))=O(r_y^(-2))$ as $r_y->infinity$ with $|t'|<=3c r_y$, with scaled derivatives in $(t',bold(y))$, each $partial_(t')$ gaining $r_y^(-1)$, and with all derivatives in $(t,bold(x))$.
]
#proof[
  The heat kernel obeys $0<=e^(-s A) (bold(x),bold(y))<=C s^(-3\/2) e^(-c_1 d^2\/s)$ @aronson. By subordination
  $ K(z;bold(x),bold(y))=1/(2 sqrt(pi)) integral_0^infinity s^(-1\/2) e^(-z^2\/4s) e^(-s A) (bold(x),bold(y)) dif s , $
  first for real $z$ and then by analytic continuation as long as $"Re" z^2+4c_1 d^2>0$. So $|K|<=C integral s^(-2) e^(-("Re" z^2+4c_1 d^2)\/4s) dif s=4C ("Re" z^2+4c_1 d^2)^(-1)$. This implies (ii). For general $z$ the spectral theorem and Cauchy–Schwarz give $|K(z;bold(x),bold(y))|<=K("Re" z;bold(x),bold(x))^(1\/2) K("Re" z;bold(y),bold(y))^(1\/2)$, and (i) follows. In (iii) we have $|t-t'|<=4c r_y$ and $d>=r_y\/2$ for large $r_y$. If $c$ is small, (ii) applies in a complex disc of radius $c r_y$ around $i(t-t')$, so by Cauchy's formula each time derivative gains $r_y^(-1)$. Space derivatives follow from $A K=partial_z^2 K$ and scaled elliptic estimates.
]

A point $y$ after the beginning of the collapse is reduced to this case by the field equation: there is a distribution $rho_y$ of finite order, supported in a compact part of ${-2<t< -1}$, with
#eqn("eq:rho", $ phi(y)=phi(rho_y) . $)
It depends smoothly on $y$, and its support and order are bounded when $y$ stays in a compact set.

== The rate of change

For points in $r>=r_e$ after $S_0$ let $partial_t$ be the Killing field, and put
$ dot(W)(y,y')=(partial_t+partial_(t')) W(y,y') . $

#lemma("lem:rate")[
  In $r,r'>=r_e$ after $S_0$, $dot(W)$ is a smooth solution of the wave equation in both variables, and
  #eqn("eq:rate", $ |r r' dot(W)(y,y')|<=C(jb(sigma)^(-2) jb(sigma')^(-1)+jb(sigma)^(-1) jb(sigma')^(-2)) . $)
  Where neither point is in the future of the collapse, $dot(W)=0$. A time derivative in $y$ gains $jb(sigma)^(-1)$, and one in $y'$ gains $jb(sigma')^(-1)$. Rotations and further time derivatives keep the bound.
]
#proof[
  In this region $dot(W)$ solves the wave equation in both variables. It is symmetric in $y$ and $y'$, because the commutator does not change under translations along $partial_t$. Its wave front set lies in that of $W$, where the covector at $y$ is always in the same half of the light cone and the one at $y'$ in the other half @radzikowski. By the symmetry it is also in the opposite halves. So it is empty, and $dot(W)$ is smooth. If both points are outside the future of the collapse, $W$ is the vacuum of the static star and depends on $t-t'$ only. This includes all pairs on $S_0$ with $r,r'>=R_1$. If $y in S_0$ has $r<=2R_1$ and $y' in S_0$ has $r'>=R_1$, then $W(y,y')=W(rho_y,y')$ by @eq:rho, and the same formula with $partial_t$ on $y$ or $y'$ gives $dot(W)$. By @lem:kernel (iii), $dot(W)=O(r'^(-2))$ with scaled derivatives in $y'$ and all derivatives in $y$.

  Now split the data on $S_0 times S_0$ with a cutoff in $r$ and one in $r'$, each equal to one for $r<=R_1$ and to zero for $r>=2R_1$. The part with both points far vanishes. The part with both near has compact support. In the mixed parts one variable has compact data and the other has data as in @lem:slow (ii). Applying @lem:slow to one variable after the other gives @eq:rate.
]

This is the point of the argument. Hawking radiation fills all of space, so $W$ itself is not close to its limit far away. But it _changes_ only near the hole.

Let $y+a$ be the point $y$ moved by the time $a$ along $partial_t$. By @lem:rate the limit $W_infinity (y,y')=lim_(a->infinity) W(y+a,y'+a)$ exists, and $W_infinity-W=integral_0^infinity dot(W)(y+a,y'+a) dif a$.

#prop("prop:settle", title: "the free state settles")[
  $W_infinity=W_U$ in the exterior. There, after $S_0$,
  $ |r r' (W-W_U)(y,y')|<=C J(sigma,sigma') , $
  $ J(sigma,sigma')=integral_0^infinity [jb(sigma+a)^(-2) jb(sigma'+a)^(-1)+jb(sigma+a)^(-1) jb(sigma'+a)^(-2)] dif a . $
  Moreover $J=jb(sigma)^(-1) jb(sigma')^(-1)$ if $sigma,sigma'>=0$, $J<=C(jb(sigma)+jb(sigma'))^(-1)$ if at least one of them is non-negative, and $J<=C$ always.
]
#proof[
  The first claim is proved in @sec:app. The bound is @lem:rate, integrated. If $sigma,sigma'>=0$ the integrand is the derivative of $-(jb(sigma)+a)^(-1) (jb(sigma')+a)^(-1)$. If $sigma'>=0>sigma$, divide the integral at $a=|sigma|\/2$ and $a=3|sigma|\/2$. The middle part is at most $C(jb(sigma')+|sigma|)^(-1)$, because $integral jb(sigma+a)^(-2) dif a<=C$ and $integral jb(sigma+a)^(-1) dif a<=C(1+log jb(sigma))$ on it. The outer parts are at most $C jb(sigma)^(-1) jb(sigma')^(-1)+C jb(sigma)^(-2) (1+log jb(sigma))$ when $sigma'<=|sigma|$, and at most $C jb(sigma)^(-1) jb(sigma')^(-1)$ otherwise.
]

Apply this with $y$ at $scr^+$, where $sigma=u approx T$. For $f in cal(D)$ let $D_T=F_(f^T)-F_(f^T)^U$. In the exterior after $S_0$, for $T>=1$,
#eqn("eq:DT", $ |hat(D)_T (y)|<=cases(C_f T^(-1) jb(sigma)^(-1) quad & (sigma>=0),C_f (T+|sigma|)^(-1) & (sigma<0),) quad quad sup|hat(D)_T|<=C_f/T , quad quad integral abs(hat(D)_T)^2 dif mu<=C_f/T . $)
The last bound uses @eq:mu and $dif sigma=dif t$ at fixed $x$. By the last statement of @lem:rate the same bounds hold for $partial_t hat(D)_T$, and also for a detector that is sharp in time. With both points at $scr^+$ we get $omega(N(f_1^T) N(f_2^T))=omega_U (N(f_1) N(f_2))+O(T^(-2))$.

#lemma("lem:square", title: "the local square")[
  The functions $r^2 q$ for $t<0$, $r^2 q$ in the exterior after $S_0$, and $r^2 q_U$ for $r>=1$ are bounded. In the exterior $r^2 abs(q-q_U)<=C jb(sigma)^(-2)$ for $sigma>=0$.
]
#proof[
  _Static star._ Near the star $q$ is smooth and independent of $t$. At a point with large $r$ consider the Euclidean Green function $G=K(|tau-tau'|;bold(x),bold(y))$ on a ball of radius $r\/2$. By @lem:kernel, $0<=G<=C(|tau-tau'|+d)^(-2)$. Rescaled to unit size, the metric on the ball is uniformly smooth, and $r^2 G$ minus the rescaled Hadamard singularity solves an elliptic equation with bounded right side and bounded boundary values. So it is bounded, and $q=O(r^(-2))$.

  _After $S_0$._ Where both states are defined, $q-q_U=(W-W_U)(y,y)$, because the singularity that is subtracted is the same. So $r^2 abs(q-q_U)<=C J(sigma,sigma)$. On $S_0$ with $r>=R_1$ the first part applies to $q$. Hence $r^2 q_U<=C$ there, and since $q_U$ depends on $r$ only, for all $r>=R_1$. For $1<=r<=R_1$ it is bounded because the Unruh state is Hadamard across the future horizon @dmp. The bound on $q$ follows.
]

= Interactions before the collapse <sec:early>

Choose a smooth function $theta_-$ that is one before $S_0$ and zero after $S_1$, and that depends only on $t\/r$ for $r>=R_1$. Put $theta_+=1-theta_-$. We show that the points weighted by $theta_-$ do not matter at late times.

Let $Q_2=q$ and $Q_4=2$. Choose a partition $1=sum_m chi_m$ into smooth functions of $|t|+r$ with $m=1,2,4,...$, such that $chi_m$ lives at $|t|+r tilde m$ for $m>1$ and $chi_1$ covers the part of the collapse before $S_1$. For $n=2,4$ and points $y_1,...,y_n$ near $S_1$ with $r_i>=r_e$ let
$ cal(W)_n^((m)) (y_1,...,y_n)=integral theta_- chi_m Q_n (z) product_(i=1)^n W(y_i,z) dvol(z) . $

#prop("prop:early", title: "early interactions")[
  $cal(W)_n^((m))$ is a smooth solution of the wave equation in each variable. On $S_1$
  #eqn("eq:early", $ |cal(W)_n^((m)) (y_1,...,y_n)|<=C m^n product_(i=1)^n (m+r_i)^(-2) , $)
  with scaled derivatives, where each $partial_(t_i)$ gains $(m+r_i)^(-1)$. The constant does not depend on $m$.
]
#proof[
  _The compact part, $m=1$._ In each factor $W(y_i,z)$ the covectors at $z$ in the wave front set lie in one and the same closed half of the light cone, without its tip. So the product in $z$ is defined, and integration against a smooth function of compact support gives a function of $(y_1,...,y_n)$ whose wave front set could only contain covectors for which the parts at $z$ add up to zero @hormander. Since they all lie in one half cone, each must vanish, and with it the covector at $y_i$. So $cal(W)_n^((1))$ is smooth. For large $r_i$ write $W(y_i,z)=W(y_i,rho_z)$ by @eq:rho. By @lem:kernel (iii) this is smooth in $z$ and $O(r_i^(-2))$ with scaled derivatives.

  _The parts $m>=2$._ With a suitable choice of $chi_1$ these lie in $t<0$, where $W$ is given by $K$. Fix the position $bold(z)$ and write $z^0$ for the time of $z$. By @eq:rho we may replace points $y_i$ with $r_i<R_1$ by points in a compact part of $t<0$. So let all $y_i=(t_i,bold(y)_i)$ be in the static region, with $|t_i|<=C+2c r_i$. As a function of $z^0$ the product
  $ G(z^0)=product_i K(i(t_i-z^0);bold(y)_i,bold(z)) $
  is the boundary value of a function that is analytic for $s="Im" z^0>0$. This is the positivity of energy. The weight $beta(z^0)=theta_- chi_m$ is not analytic, but smooth on the scale $m$. It has an almost analytic extension $tilde(beta)$, supported in $|z^0|<=C m$, $|s|<=m$, with $|overline(partial) tilde(beta)|<=C_N m^(-1) (|s|\/m)^N$ for a fixed large $N$. Here $q$ does not depend on $z^0$. By Stokes' theorem
  $ abs(integral beta G dif z^0)<=2 integral.double_(s>0) abs(overline(partial) tilde(beta)) abs(G) dif s dif "Re" z^0 . $
  By @lem:kernel (i) each factor of $G$ is at most $C s^(-2)$. If $r_i>=C' m$ it is at most $C r_i^(-2)$ by (ii). Both are contained in
  $ |K|<=C (m+r_i)^(-2) (1+m^2\/s^2) , $
  and by Cauchy's formula a derivative in $t_i$ costs at most $(m+r_i)^(-1) (1+m\/s)$. The factor $(s\/m)^N$ compensates all powers of $m\/s$. So the integral over $z^0$ is at most $C m product_i (m+r_i)^(-2)$. It remains to integrate over $|bold(z)|<=C m$. For $n=4$ this gives $m^3$. For $n=2$ it gives $integral abs(q) thin dif^3 bold(z)<=C m$ by @lem:square. In both cases the power is $m^n$. Space derivatives follow from the equation and scaled elliptic estimates, as before.
]

#block(width: 100%)[#set par(first-line-indent: 0pt)
*Consequence.* Let $w_n^- (T)$ be the part of $w_n [f_1^T,...,f_n^T]$ with $g$ replaced by $theta_-$. The function $F_(f_i^T) (z)$ is the reading $N(f_i^T)$ of the solution $W(dot,z)$. So the part $chi_m$ of $w_n^-$ is the imaginary part of the reading of $cal(W)_n^((m))$ in all its variables. The data @eq:early are those of @lem:slow (iii) in each variable. Therefore
#eqn("eq:wminus", $ |w_n^- (T)|<=C sum_(m=1,2,4,...) m^n ((1+log T)/(m+T)^2)^n<=C ((1+log T)/T)^n quad (n=2,4) . $)
Values of $theta_-$ behind the horizon play no role, since $F$ is real there. With an additional cutoff $g_M=chi((|tilde(t)|+r)\/M)$ the weights are still smooth on the scale $m$, uniformly in $M$. The sum is dominated by @eq:wminus, so the limit $M->infinity$ exists and is independent of $chi$.]

= Proof of the convergence theorem

It remains to treat the points weighted by $theta_+$. They lie after $S_0$. Behind the horizon $F$ is real and the integrands in @eq:w vanish. In the exterior write, for each $f_i$,
$ hat(F)_(f_i^T)=hat(F)_(i,T)^U+hat(D)_(i,T) , quad quad hat(F)_(i,T)^U (t,x,Omega)=hat(F)_(f_i)^U (t-T,x,Omega) . $
By @prop:FU and @eq:DT all four functions are bounded, uniformly in $T$. The norm of $hat(F)_(i,T)^U$ in $L^2 (dif mu)$ is finite and does not depend on $T$, and that of $hat(D)_(i,T)$ on the support of $theta_+$ is at most $C T^(-1\/2)$. By @lem:square $r^2 q$ is bounded there. With @eq:hat, both integrals
$ integral theta_+ thin (r^2 q) "Im"(hat(F)_1 hat(F)_2) dif mu , quad quad 2 integral theta_+ "Im"(hat(F)_1 hat(F)_2 hat(F)_3 hat(F)_4) dif mu $
converge absolutely, also without cutoff. Together with @eq:wminus this proves part (i) of the theorem. Expand the products. By Cauchy–Schwarz every term with at least one $hat(D)$ is $O(T^(-1\/2))$. In the remaining term shift the time by $T$:
$ integral theta_+ (t+T,x) thin (r^2 q)(t+T,x) thin "Im"(hat(F)_(f_1)^U hat(F)_(f_2)^U) dif mu , $
and similarly for the four-point integral. As $T->infinity$, $theta_+ (t+T,x)->1$ at every point of the exterior, and $r^2 q(t+T,x)->r^2 q_U$ by @lem:square. The integrand is dominated by $C|hat(F)_(f_1)^U hat(F)_(f_2)^U|$, which is integrable. So the integral converges to $w_2^U [f_1,f_2]$. In the same way the other one converges to $w_4^U [f_1,...,f_4]$. The parts with $theta_-$ vanish in the limit by @eq:wminus. This proves $w_n [f^T]->w_n^U [f]$.

In @eq:wick there remain the free factors $omega(product N(f_j^T))$. They are sums of products of two-point functions and converge to their Unruh values by the remark after @eq:DT. The limit is invariant under a common translation of the $f_i$, because $F^U$ is only translated and $q_U$ and $dif mu$ are invariant. The constant $c_0$ has disappeared, since $R_g=0$ in the exterior. This completes the proof of @thm:conv. #h(0.6em)#h(1fr)$square$

#remark("rate")[The proof gives convergence without a rate, because nothing is said about how fast the tails of $hat(F)^U$ in $L^2 (dif mu)$ decrease.]

= Proof of the limit theorem

*Two-point function.* The free part of @eq:two follows from @eq:WU at $scr^+$: the bracket there becomes $n Gamma_l+theta(1-Gamma_l)$. For $w_2^U$ insert @eq:FU into @eq:w and @eq:hat. The angular integral is one. With $U=1/2 F q_U$ and Plancherel's theorem in $t$,
$ w_2^U [f,f']=2 "Im" integral U hat(F)_f^U hat(F)_(f')^U dif t dif x=-1/(4 pi) "Im" integral_RR tilde(f)(k) tilde(f)'(-k) thin G(k) dif k , quad G(k)=integral U g_k g_(-k) dif x , $
for real $f$ and $f'$ (the harmonics are taken out). $G$ is even in $k$, and $tilde(f)(k) tilde(f)'(-k)$ goes into its complex conjugate under $k->-k$. So only $"Im" G$ contributes. Let $k>0$. Since $n(-k)=1-n(k)=-nu(k)$ and $theta(-k)=0$, $g_(-k)=-nu overline(Tr) psi_k^up$. Therefore
$ G=-nu overline(Tr) integral U (n Tr overline(psi^up)+Rf overline(psi^inn)) psi^up dif x , quad quad "Im" G=-nu "Im"(overline(Tr) Rf X) , quad X=integral U psi^up overline(psi^inn) dif x . $
Let $I=integral U psi^inn psi^up dif x$ and $P=integral U abs(psi^up)^2 dif x$. Comparing @eq:inup at both ends,
$ overline(psi^inn)=overline(Rf) psi^inn+overline(Tr) psi^up , quad quad psi^up=Rf' overline(psi^up)+Tr overline(psi^inn) . $
Insert the first relation into $X$, and then the second into one factor of $integral U (psi^up)^2 dif x$. This gives $X=overline(Rf) I+overline(Tr) (Rf' P+Tr X)$, that is $|Rf|^2 X=overline(Rf) I+overline(Tr) Rf' P$. With $Rf'=-overline(Rf) Tr\/overline(Tr)$,
$ overline(Tr) Rf X=overline(Tr) I-|Tr|^2 P . $
$P$ is real. So $"Im" G=-nu "Im"(overline(Tr) I)=-nu k thin delta Gamma_l$ with @eq:dG, and
#eqn("eq:w2", $ w_2^U [f,f']=1/(4 pi) integral_RR abs(k) nu(|k|) thin delta Gamma_l (abs(k)) thin tilde(f)(k) tilde(f)'(-k) dif k . $)
Since $k(n-theta)=abs(k) nu(abs(k))$ for both signs of $k$, this is @eq:two.

It remains to see that $delta Gamma_l$ is the derivative of the transmission probability. The Wronskian $psi^inn (psi^up)'-(psi^inn)' psi^up$ is $2 i k Tr$. So a small potential $lambda U$ changes $psi^inn$ by
$ lambda integral (psi^inn (x_<) psi^up (x_>))/(2 i k Tr) U(x') psi^inn (x') dif x' -> lambda I/(2 i k) e^(-i k x) quad (x->-infinity) , $
where $x_<$ and $x_>$ are the smaller and the larger of $x,x'$. That is, $delta Tr=(2 i k)^(-1) I$, and the transmission probability changes by $2 "Re"(overline(Tr) delta Tr)=k^(-1) "Im"(overline(Tr) I)$ per unit of $lambda$. The integral $I$ converges by @lem:bound, @lem:square and @eq:mu.

*Four-point function.* Insert @eq:FU into the second formula of @eq:hat. The integral over $t$ gives $2 pi delta(k_1+dots.c+k_4)$, and $2 dot 2 pi\/(4 pi)^4=1\/(64 pi^3)$. Absolute convergence was shown in @sec:modes. That there are no other connected functions is @eq:wick. The following proposition shows that $w_4^U$ is not zero, and completes the proof of @thm:limit.

#prop("prop:nong", title: "the limit is not Gaussian")[
  Let all degrees be zero and put $A(k_1,...,k_4)=integral F r^(-2) g_(k_1) g_(k_2) g_(k_3) g_(k_4) dif x$. Then
  #eqn("eq:nong", $ "Im" A(k,k,-k,-k)=-(4 log 2)/pi^2 thin k^3 (1+o(1)) quad quad (k->0+) , $)
  and $w_4^U$ is not identically zero.
]
#proof[
  Let $k>0$. By @eq:inup $overline(psi^inn)=overline(Rf) psi^inn+overline(Tr) psi^up$, so $g_k=psi^inn+nu Tr overline(psi^up)$ and $g_(-k)=-nu overline(Tr) psi^up$. Hence $-g_k g_(-k)=B+P$ with $B=nu overline(Tr) psi^inn psi^up$ and $P=nu^2 abs(Tr)^2 abs(psi^up)^2>=0$, and
  $ "Im" A(k,k,-k,-k)=integral F/r^2 ("Im" B^2+2 P thin "Im" B) dif x . $

  _Bounds._ For $l=0$ we have $phi_0=r$. By @lem:bound and @lem:low, $|Tr|<=C k$ and $|psi^inn|<=C min(k r,1)$. For $r>=4\/3$, beyond the maximum of $V_0$, the function $cal(E)[psi^up]$ increases to $2k^2 abs(Tr)^2$. This gives $|psi^up|<=2|Tr|$ where $V_0<=k^2\/2$, and further in $|psi'|<=2k|Tr|+V_0^(1\/2) abs(psi)$. Since $V_0^(1\/2)<=r^(-3\/2)$ is integrable and that region has $r<=2k^(-2\/3)$, we get $|psi^up|<=C k$ for all $r>=4\/3$. For $r<=4\/3$, $|psi^up|<=C k(1+|x|)$ by @lem:low. With $nu<=1\/4 pi k$ it follows that
  $ |B|<=C k min(k r,1) , quad P<=C k^2 quad (r>=4/3) , $
  while for $r<=4\/3$ there are additional powers of $1+|x|$, which the factor $F$ makes integrable. So the term with $P$ contributes $O(k^4 log(1\/k))$, and the part $r<=4\/3$ of the term with $B^2$ contributes $O(k^4)$.

  _Main term._ Put $r=rho\/k$. We claim that for fixed $rho>0$
  $ k^(-1) B -> -(2 i)/pi thin e^(i rho) sin rho quad quad (k->0) . $
  Since $|k^(-1) B|<=C min(rho,1)$, dominated convergence then gives
  $ k^(-3) integral F/r^2 B^2 dif x -> -4/pi^2 integral_0^infinity e^(2 i rho) (sin^2 rho)/rho^2 dif rho . $
  The imaginary part of the last integral is $integral_0^infinity (1/2 sin 2 rho-1/4 sin 4 rho) rho^(-2) dif rho=log 2$, which is @eq:nong.

  To prove the claim, let $delta>0$. For $r>=delta\/k$ we have $integral V_0 dif x<=C k^2\/delta^2$. So by variation of constants from infinity $psi^inn=e^(-i k x)+Rf e^(i k x)+O(k\/delta^2)$ and $psi^up=Tr(e^(i k x)+O(k\/delta^2))$ there. At $rho=delta$ we know $|psi^inn|<=C delta$, and $k x-rho->0$. So $|1+Rf|<=C delta+o(1)$ for every $delta$. That is $Rf->-1$, and $psi^inn->-2 i sin rho$. On the other hand $psi^inn=Tr r h$. By @eq:h and $|h'|<=sqrt(2) thin k$, $|h|=1+O(delta)+o(1)$ at $rho=delta$. Hence $2 sin delta=|Tr| (delta\/k) (1+O(delta))+o(1)$, and $|Tr|\/k->2$. As $k nu->1\/4 pi$, the claim follows from $B=nu abs(Tr)^2 psi^inn (e^(i k x)+o(1))$.

  _Conclusion._ Let the $f_i$ be real and of degree zero. Then $tilde(f)_i (-k)=overline(tilde(f)_i (k))$, and by @eq:four $w_4^U$ is a nonzero constant times
  $ integral dif^4 k thin delta(k_1+dots.c+k_4) product_(i=1)^4 tilde(f)_i (k_i) thin [A(k_1,...,k_4)-overline(A(-k_1,...,-k_4))] . $
  Suppose that this vanishes for all real $f_i$. By linearity it vanishes for all complex ones. The bracket is continuous where no $k_i$ is zero, by dominated convergence in $x$. So it vanishes there on the plane $k_1+dots.c+k_4=0$. But $A$ is symmetric in its arguments, so at $(k,k,-k,-k)$ the bracket is $2 i thin "Im" A(k,k,-k,-k)$. This contradicts @eq:nong.
]

#remark("why the temperature does not change")[The factor $n(k)$ in @eq:WU expresses that the state is regular at the horizon. The interaction acts outside, through a potential that is bounded and falls off at both ends. It changes how much of each wave gets out, not how the waves are populated near the horizon.]

= The energy flux <sec:flux>

Now the detector is sharp in time. Fix a real harmonic $Y$ of degree $l$. In this section constants may depend on $l$. Write $cal(F)_u (y)=omega(N_Y (u) phi(y))$, a distribution in $y$, and let $cal(F)_u^U$ be the same in the Unruh state. As in @eq:FU,
$ hat(cal(F))_u^U=-i/(4 pi) integral_RR e^(i k(t-u)) g_k (x) dif k thin Y=cal(F)_u^+ +cal(F)_u^- , $
where $cal(F)^+$ is the part $k>0$ and $cal(F)^-$ the part $k<0$. There is no longer a function $tilde(f)$ that makes the integral over $k$ converge. The help comes again from the positivity of energy: large negative frequencies are exponentially rare, and the positive ones are analytic in time.

#lemma("lem:sharp", title: "sharp detectors")[
  Let $rho(t,x)$ be a function with $|partial_t^j rho|<=1$ for $j<=2$, and let $G$ be a function with $norm(G)^2=integral (|G|^2+|partial_t G|^2) dif mu<infinity$.
  + The integrals $integral rho hat(cal(F))_u^U hat(cal(F))_(u')^U dif mu$ and $integral rho G thin hat(cal(F))_u^U dif mu$ are well defined and at most $C$ and $C norm(G)$. The first one is continuous in $u,u'$.
  + Let $rho_j$ be a sequence of such functions that tends to zero pointwise, together with two time derivatives. Then $integral rho_j hat(cal(F))_u^U hat(cal(F))_(u')^U dif mu->0$, uniformly for $u,u'$ in a compact set.
]
#proof[
  For $k>0$ we have $|g_(-k)|=nu abs(Tr) abs(psi^up)<=C e^(-4 pi k)$, by @lem:bound and @lem:low. So $cal(F)_u^-$ and its time derivative are bounded in $L^2 (dif t)$, uniformly in $x$. The part $cal(F)_u^+$ is the boundary value of the analytic function $cal(F)_u^+ (t+i s,x)$, $s>0$. Since $g_k$ is bounded, its norm in $L^2 (dif t)$ is at most $C s^(-1\/2)$, by Plancherel. Put
  $ p=integral_0^infinity s thin e^(-s) cal(F)_u^+ (t+i s) cal(F)_(u')^+ (t+i s) dif s , quad quad h=integral_0^infinity e^(-s) cal(F)_u^+ (t+i s) dif s . $
  By Cauchy–Schwarz $p$ is bounded in $L^1 (dif t)$, uniformly in $x$. The function $h$ has the Fourier coefficients $g_k\/(1+k)$, so it is bounded in $L^2 (dif t)$. Because $integral_0^infinity s thin e^(-s(1+k+k')) dif s=(1+k+k')^(-2)$, we have $(1-i partial_t)^2 p=cal(F)_u^+ cal(F)_(u')^+$ and $(1-i partial_t) h=cal(F)_u^+$. Therefore
  $ integral rho thin cal(F)_u^+ cal(F)_(u')^+ dif mu=integral p thin (1+i partial_t)^2 rho dif mu , quad quad integral rho G cal(F)_u^+ dif mu=integral h thin (1+i partial_t)(rho G) dif mu . $
  The second formula with $G=cal(F)_(u')^-$ covers the mixed products, and $cal(F)_u^- cal(F)_(u')^-$ is integrable. With @eq:mu this proves all bounds. A change of $u$ is a translation in $t$, which is continuous in $L^1$ and in $L^2$. This gives the continuity in (i), and (ii) follows by dominated convergence.
]

#proof(of: [@thm:flux])[
  _Order $1$._ The difference of $omega$ and $omega_U$ on $N_Y (u) N_Y (u')$ is the limit of a time derivative of @prop:settle in each variable. It is continuous, and it is $O(u^(-2))$ at $u'=u$. By @eq:two, $omega_U (N_Y (u) N_Y (u'))$ minus its vacuum value is $(4 pi)^(-1) integral_RR abs(k) nu(|k|) Gamma_l (k) e^(-i k(u-u')) dif k$. This proves (i) and (ii) at order one.

  _Order $lambda$._ Split $w_2$ with $theta_- +theta_+=1$. The part with $theta_-$ is the imaginary part of the reading of $cal(W)_2^((m))$ at the times $u$ and $u'$, summed over $m$. @lem:slow (iii) holds at every point of $scr^+$. So this part is continuous, and by the estimate @eq:wminus it vanishes as $u,u'->infinity$. The other part is
  $ "Im" integral rho thin hat(cal(F))_u hat(cal(F))_(u') dif mu , quad quad rho=theta_+ r^2 q . $
  By @lem:square and @lem:rate $rho$ is bounded together with its time derivatives, since $partial_t (r^2 q)(y)=r^2 dot(W)(y,y)$. Write $hat(cal(F))_u=hat(cal(F))_u^U+hat(cal(D))_u$. By @eq:DT and the remark after it, $norm(hat(cal(D))_u)<=C u^(-1\/2)$ on the support of $theta_+$ for $u>=1$. For every other $u$ the norm is finite, by @prop:settle, and it is continuous in $u$. So by @lem:sharp (i) this part of $w_2$ is continuous, and every term with a factor $hat(cal(D))$ is $O(u^(-1\/2))$ as $u->infinity$. In the remaining term shift the time by $u$. As $u->infinity$, $rho(t+u,x)->r^2 q_U$ pointwise, and the time derivatives of $rho(t+u,x)$ tend to zero. By @lem:sharp (ii) the term converges, uniformly for bounded $u'-u$, to the same expression with $rho=r^2 q_U$. This is a continuous function of $u'-u$. Smeared with test functions it is $w_2^U$, so by @eq:w2 it equals
  $ 1/(4 pi) integral_RR abs(k) nu(|k|) thin delta Gamma_l (|k|) thin e^(-i k(u-u')) dif k . $
  For $u'=u$ this is the term of order $lambda$ in @eq:flux.

  _Sum over the modes._ By @lem:bound, @lem:square and @eq:mu the integral in @eq:dG is at most $C(l+1)^2$, now with $C$ independent of $l$. So $k nu(Gamma_l+|delta Gamma_l|)<=C(l+1)^2 (1+1\/k) e^(-2 pi k) abs(Tr_l (k))$. For $k<=(l+1)\/8$ the two bounds in @lem:low give $|Tr_l|<=C(l+1)^2 k^(1\/2) e^(-c l)$, and for larger $k$ the exponential is small. So the integrals in @eq:flux are at most $C e^(-c l)$, and there are $2l+1$ modes of degree $l$.
]

#remark("the order of sum and limit")[At a finite time the sum over the modes should not be expected to converge at order $lambda$. Near $scr^+$ the function $r^2 q$ approaches a function $c(u)$, which changes while the star collapses. In flat space, with $r^2 q$ replaced by $c(u)$, the flux of order $lambda$ in a mode of degree $l>=1$ is
$ -(s_l)/(16 pi) thin c''(u) , quad quad s_l=4 integral_0^1 kappa(1-kappa) integral_0^infinity e^(-y) i_l (kappa y) thin i_l ((1-kappa) y) dif y dif kappa , $
where $i_l$ are the modified spherical Bessel functions. Numerically $3 l(l+1) s_l->1$: the product is $0.987$ for $l=5$ and $0.9998$ for $l=40$. With $2l+1$ modes of each degree, the sum diverges like a logarithm wherever $c''(u)!=0$. The divergent term is a second derivative in $u$. It disappears as $u->infinity$, and it carries no energy in total. A detector in $cal(D)$, which has a finite angular resolution, does not see it.]

= The size of the correction <sec:size>

#let sq = csv("square.csv").slice(1).filter(r => r.at(0) != "inf").map(r => (float(r.at(0)), float(r.at(0)) * float(r.at(0)) * float(r.at(3)) * 1000))
#let em = csv("emission.csv").slice(1).map(r => r.map(float))
#let plot(w, h, xr, yr, xt, yt, xlab, title, series, labels, log: true, dashes: ()) = {
  let fx(x) = if log { (calc.ln(x) - calc.ln(xr.at(0))) / (calc.ln(xr.at(1)) - calc.ln(xr.at(0))) * w } else { (x - xr.at(0)) / (xr.at(1) - xr.at(0)) * w }
  let fy(y) = h - (y - yr.at(0)) / (yr.at(1) - yr.at(0)) * h
  box(width: w + 0.32in, height: h + 0.62in, inset: (left: 0.32in, top: 0.27in))[
    #set text(8pt)
    #place(dx: -0.32in, dy: -0.27in, text(9pt, title))
    #for (y, l) in yt {
      place(line(start: (0pt, fy(y)), end: (w, fy(y)), stroke: 0.4pt + rgb("#dedede")))
      place(dx: -0.32in, dy: fy(y) - 0.45em, box(width: 0.27in, align(right, l)))
    }
    #place(line(start: (0pt, h), end: (w, h), stroke: 0.6pt + ink))
    #for (x, l) in xt {
      place(line(start: (fx(x), h), end: (fx(x), h + 3pt), stroke: 0.6pt + ink))
      place(dx: fx(x) - 0.3in, dy: h + 5.5pt, box(width: 0.6in, align(center, l)))
    }
    #place(dy: h + 19pt, box(width: w, align(center, text(9pt, xlab))))
    #for (y, x0) in dashes { place(line(start: (fx(x0), fy(y)), end: (w, fy(y)), stroke: (paint: soft, thickness: 0.8pt, dash: "dashed"))) }
    #for (pts, col) in series {
      place(curve(stroke: (paint: col, thickness: 1.6pt, cap: "round", join: "round"), curve.move((fx(pts.at(0).at(0)), fy(pts.at(0).at(1)))),
        ..pts.slice(1).map(p => curve.line((fx(p.at(0)), fy(p.at(1)))))))
    }
    #for (x, y, l) in labels { place(dx: fx(x), dy: fy(y) - 0.5em, text(8.5pt, l)) }
  ]
}
#let rel(l) = em.filter(r => r.at(0) >= 0.01 and r.at(0) <= 2.0).map(r => (r.at(0), -1000 * r.at(10 + l) / r.at(2 + l)))

#figure(kind: image, placement: auto, caption: [Left: the local square of the field in the Unruh state, times $r^2$, in units $2M=1$. The dashed line is its limit $0.777 times 10^(-3)$ for $r->infinity$. Right: relative decrease of the grey-body factors per unit of $lambda$, against the frequency $k$ in units of $1\/2M$. Low frequencies are held back most. For $l=0$ the curve rises like $log(1\/k)$ as $k->0$.])[
  #grid(columns: 2, column-gutter: 0.3in,
    plot(2.3in, 1.75in, (1, 20), (0.6, 1.4), ((1, $1$), (2, $2$), (5, $5$), (10, $10$), (20, $20$)), ((0.6, $0.6$), (0.8, $0.8$), (1.0, $1.0$), (1.2, $1.2$), (1.4, $1.4$)),
      [radius $r$], [$10^3 thin r^2 chevron.l phi^2 chevron.r_U$], ((sq, blue),), (), dashes: ((0.7765, 1),)),
    plot(2.3in, 1.75in, (0.01, 2.0), (0, 6), ((0.01, $0.01$), (0.1, $0.1$), (1, $1$)), ((0, $0$), (2, $2$), (4, $4$), (6, $6$)),
      [frequency $k$], [$-10^3 thin delta Gamma_l\/Gamma_l$], ((rel(0), blue), (rel(1), orange), (rel(2), aqua)),
      ((0.05, 4.65, $l=0$), (0.0125, 2.65, $l=1$), (0.0125, 0.85, $l=2$))))
] <fig:size>

Formula @eq:dG gives the correction in terms of the local square $q_U$. The square in the Unruh state is that of the Hartle–Hawking state minus the thermal part of the incoming modes,
#eqn("eq:qU", $ q_U=q_H-sum_l (2l+1)/(8 pi^2 r^2) integral_0^infinity (dif k)/k nu(k) abs(psi_k^inn (x))^2 , $)
and $q_H$ is given by the Euclidean mode sum of Candelas and Howard @candelas @ch, which is derived again in @sec:proof. The result is shown in @fig:size. The function $q_U$ is positive in the figure, so for $lambda>0$ it acts as a repulsive potential. At its two ends it obeys the identity
#eqn("eq:sum", $ q_U|_(r=1)+c_infinity=1/(48 pi^2) , quad quad c_infinity=lim_(r->infinity) r^2 q_U=sum_l (2l+1)/(8 pi^2) integral_0^infinity (dif k)/k nu(k) Gamma_l (k) , $)
with $c_infinity=7.7653 times 10^(-4)$. The reason is that $q_H=1\/48 pi^2$ at the horizon @candelas, and that the incoming modes there carry the same factor $Gamma_l$ as the outgoing ones at infinity. (Here the limits are taken under the sum. The computed function agrees with both.)

@thm:size gives the sum of these changes over all frequencies and modes. The free value of $L$ agrees with the published $7.44 times 10^(-5) thin M^(-2)$ @tch. The sums over $l$ converge rapidly (@tab:deg).

#figure(kind: table, placement: auto, caption: [Contributions of the degrees $l$ and their relative change per unit of $lambda$. The number in parentheses is a proven bound for the error, in units of the last digit. The shares are correct to all digits given.])[
  #set text(9.5pt)
  #table(columns: 5, align: (center, right, right, right, right), stroke: none, inset: (x: 11pt, y: 3.6pt),
    table.hline(stroke: 0.8pt),
    table.header([$l$], [share of $L$], [$delta log L_l$], [share of $dot(N)$], [$delta log dot(N)_l$]),
    table.hline(stroke: 0.4pt),
    [0], [90.0755%], [$-1.428(3) times 10^(-3)$], [95.6898%], [$-2.064(6) times 10^(-3)$],
    [1], [9.6604%], [$-0.7863(4) times 10^(-3)$], [4.2416%], [$-0.9126(5) times 10^(-3)$],
    [2], [0.2595%], [$-0.5231(3) times 10^(-3)$], [0.0678%], [$-0.5722(4) times 10^(-3)$],
    [3], [0.0045%], [$-0.390(5) times 10^(-3)$], [0.0008%], [$-0.415(4) times 10^(-3)$],
    table.hline(stroke: 0.4pt),
    [all], [100%], [$-1.364(2) times 10^(-3)$], [100%], [$-2.014(6) times 10^(-3)$],
    table.hline(stroke: 0.8pt))
] <tab:deg>

Three features deserve a comment.

- _The spectrum hardens a little._ Low frequencies are held back most. So the number of quanta drops more than the energy, and the mean energy per quantum rises by the fraction $0.65 times 10^(-3) lambda$. This is an effect of the filter, not of the temperature.
- _First order is not uniform at low frequency._ Since $U approx c_infinity\/2r^2$ at large $r$, one expects $Gamma_0 tilde k^(2+lambda c_infinity)$ and hence $delta Gamma_0\/Gamma_0=c_infinity log k+O(1)$. The numbers confirm the slope to $0.3%$. The logarithm is harmless in @eq:two, but it shows that at fixed $lambda$ the expansion fails when $lambda c_infinity abs(log k)$ is of order one.
- _The four-point function is small._ For $l=0$ and $f(u)=e^(-u^2\/2 s^2)$, @eq:four gives $w_4^U=2.00 times 10^(-6)$ for $s=3$ and $1.31 times 10^(-5)$ for $s=6$. Relative to the square of the variance of $N(f)$ this is $3.0 times 10^(-5)$ and $1.9 times 10^(-4)$. (These $f$ do not have compact support, but the integrals converge in the same way.)

@tab:checks lists independent tests. The last two use a null shell in place of a star. This model is outside the hypotheses of @thm:conv, because the mass comes in from infinity, but it is easy to compute with. In it, the variance of a free reading settles like $T^(-4)$. This is also the power that @lem:rate gives for a star, when the gain from the time derivatives is kept. A recent preprint @wilson argues, without a complete proof, for the slower power $u^(-3)$ in the energy flux of a free field after the collapse of a null shell. We do not see this in degree 0. Our theorems use only the much weaker bounds @eq:DT.

#figure(kind: table, placement: auto, caption: [Tests of the formulas. In the last two rows a given potential, or none, replaces the interaction.])[
  #set text(9.2pt)
  #set par(justify: false)
  #table(columns: (2.45fr, 2.4fr), align: left, stroke: none, inset: (x: 5pt, y: 4pt),
    table.hline(stroke: 0.8pt),
    table.header([Test], [Outcome]),
    table.hline(stroke: 0.4pt),
    [@lem:bound: largest $|psi_k (x)|$ for $l<=4$ and $10^(-3)<=k<=3$], [at most 2.53],
    [@lem:low (i): largest ratio of $|psi_k^inn|$ to its bound, for seven degrees $l<=16$], [$0.7071$],
    [@eq:nong: ratio of the two sides, $k$ from $0.01$ to $0.0003$], [$1.0199$, $1.0074$, $1.0027$, $1.0007$],
    [@eq:dG against difference quotients of $Gamma_l$, four pairs $(k,l)$], [agree to $0.1%$],
    [@eq:w2 against the integral of $U hat(F) hat(F)$ over spacetime, $s=6$], [$-3.0768 times 10^(-5)$ and $-3.0767 times 10^(-5)$],
    [@eq:qU against the other formula for $q_U$ in @lem:squares, $1.47<r<2.29$], [agree to $3 times 10^(-4)$],
    [@thm:size against a separate program without error bounds], [$-1.3639 times 10^(-3)$ and $-2.0145 times 10^(-3)$],
    [First-order reading after the collapse of a null shell, $l=0$, potential $U=F\/r^2$, at $T=8, 20, 40, 160$], [$-0.0260$, $-0.0311$, $-0.0316$, $-0.0316$; @eq:w2 gives $-0.0316$],
    [The same collapse without potential: distance of the variance from its limit, $T=48$ to $64$], [local power $T^(-4.0)$],
    table.hline(stroke: 0.8pt))
] <tab:checks>

= Scope <sec:scope>

- _Order $lambda$ only._ Problem G2 asks for convergence at every order. That remains open. At second order new effects appear: graphs with three lines between two points, and for the undifferentiated field a logarithm of the radius. The estimates of this paper do not cover them.
- _Detectors._ The detector sits at $scr^+$ and measures $partial_u Phi$. The limit $r->infinity$ is taken before $g->1$ and $T->infinity$. For the energy flux at a sharp time the limit is taken in each angular mode, and the sum over the modes comes last. The remark in @sec:flux indicates that this order cannot be reversed. We have not studied a detector that stays at a finite radius.
- _The field and the collapse._ The field is massless. The collapse is smooth and spherically symmetric, and starts from a static star. Spherical symmetry is used for the modes and in @sec:app. The estimates of @sec:free and @sec:early should survive small deviations from it, but we have not checked this.
- _What is taken from the literature._ The proof relies on @thm:tataru, on the Hadamard property of ground states and of the Unruh state, on Gaussian bounds for heat kernels, on the calculus of wave front sets, and on the classification of local Wick powers. The rest is proved here, up to textbook analysis.
- _What rests on a computer._ Only @thm:size does, with @tab:deg. Its proof assumes that the programs in the folder `proof`, the library NumPy and the hardware work as specified (@sec:proof). The curves in @fig:size, the four-point values and @tab:checks are ordinary numerical results without error bounds. The theorems on convergence do not use any computation.

A reader who wants to check the proof should look first at the reduction of slowly decaying data to @thm:tataru in @lem:slow, at the use of @lem:slow in several variables at once in @lem:rate and @prop:early, at @lem:sharp, on which the energy flux rests, and at Step 3 of @sec:app. For @thm:size the points to check are @lem:mono, @lem:compare and @lem:near, and the programs.

#counter(heading).update(0)
#set heading(numbering: "A.1")
#heading(level: 1, supplement: [Appendix])[The late state is the Unruh state] <sec:app>

We prove the first claim of @prop:settle. The idea is that a stationary state is fixed by three properties: it is regular at the horizon, it is the vacuum for what comes in from infinity, and it has the right commutator. The argument uses only @lem:bound, @lem:low and @lem:rate. It is similar in spirit to @fh and @gms.

*The Unruh state.* We first check that @eq:WU is the state of @dmp. For a test function $h$ in the exterior let $hat(phi)_h$ be $r$ times the solution $E h$, where $E$ is the difference of the advanced and the retarded fundamental solution. Let $Phi_H (u,Omega)$ and $Phi_- (v,Omega)$ be the limits of $hat(phi)_h$ at the past horizon and at $scr^-$. With $s=-e^(-u\/2)$, the state of @dmp has the two-point function
$ hat(W)(overline(h),h)=-1/pi integral (overline(Phi_H (s)) Phi_H (s'))/(s-s'-i 0)^2 dif s dif s' dif Omega-1/pi integral (overline(Phi_- (v)) Phi_- (v'))/(v-v'-i 0)^2 dif v dif v' dif Omega . $
Fix a degree. Before the support of $h$, $hat(phi)_h$ is up to a sign the solution with source $h$ that vanishes in the future. Its Fourier transform in $t$ is given by the Green function $overline(psi_k^inn (x_<) psi_k^up (x_>))\/(2 i k overline(Tr))$. By @eq:inup its limits are
$ Phi_H (u)=integral_RR (dif k)/(2 pi) (e^(-i k u))/(2 i k) chevron.l psi_k^up,h chevron.r , quad Phi_- (v)=integral_RR (dif k)/(2 pi) (e^(-i k v))/(2 i k) chevron.l psi_k^inn,h chevron.r , quad chevron.l psi_k,h chevron.r=integral overline(psi_k (x)) e^(i k t) h dif t dif x . $
By @lem:low both brackets are $O(k)$. Moreover
$ -(dif s dif s')/(s-s'-i 0)^2=-(dif u dif u')/(16 sinh^2 ((u-u'-i 0)\/4))=integral_RR k thin n(k) e^(-i k(u-u')) dif k thin dif u dif u' , $
and $-(v-v'-i 0)^(-2)=integral_0^infinity k thin e^(-i k(v-v')) dif k$. So
$ hat(W)(overline(h),h)=integral_RR (dif k)/(4 pi k) [n(k) abs(chevron.l psi_k^up\,h chevron.r)^2+theta(k) abs(chevron.l psi_k^inn\,h chevron.r)^2] , $
which is @eq:WU. The state of @dmp is defined on the exterior and the black hole region, and it is Hadamard there, also across the future horizon (@dmp, Theorem 4.1).

*Spectral form.* Fix the degree $l$ and drop it from the notation. By @lem:rate, $W_infinity$ is a stationary solution in both variables, and it is of positive type as a limit of such functions. By the Bochner–Schwartz theorem in $t-t'$ and by @eq:mode,
$ hat(W)_infinity=integral_(k!=0) e^(-i k(t-t')) sum_(a,b in {up,inn}) psi_k^a (x) overline(psi_k^b (x')) dif M_(a b) (k)+sum_(i,j in {0,infinity}) C_(i j) phi_i (x) phi_j (x') , $
where $M$ is a measure with values in the positive matrices and $C$ is a positive matrix. For $W_U$ the matrix is $dif M^U="diag"(n(k),theta(k)) dif k\/4 pi k$ and $C^U=0$. Testing with functions of width $1\/|k|$ shows that $M$ grows at most like a power of $|k|$. Testing with two functions that separate $phi_0$ from $phi_infinity$ shows, by @lem:low, that
#eqn("eq:lowM", $ integral_(|k|<1) (k^2 dif M_(up up)+|Tr(k)|^2 dif M_(inn inn))<infinity . $)

*Far from the star.* Let $y,y'$ have $x,x' in (X,3/2 X)$ and $|v|,|v'|<=X\/8$, with $X$ large. Both have $t<0$, so $W$ is the vacuum $W_A$ of the static star there. Move both points forward in time. When one of them reaches the future of the collapse, both are after $S_0$, and before that $dot(W)=0$. So @lem:rate gives
#eqn("eq:far", $ |hat(W)_infinity-hat(W)_A|<=C integral_RR [jb(s)^(-2) jb(s+delta)^(-1)+jb(s)^(-1) jb(s+delta)^(-2)] dif s<=C (1+log jb(delta))/jb(delta) , $)
where $delta=u-u'$.

*Step 1: $C_(0 0)=C_(0 infinity)=0$.* Test with $h_X=X^(-2) a(v\/X) p(x\/X)$, where $a in C_c^infinity (-1/8,1/8)$, $p in C_c^infinity (1,3/2)$ are non-negative and not zero. By @lem:kernel, $K(X\/kappa;dot,dot)<=C kappa^2\/X^2$ for $kappa>=1$. So the spectral measure of $hat(W)_A$ at radius $x tilde X$ gives at most $C kappa^2$ to the energies below $kappa\/X$, and $hat(W)_A (overline(h)_X,h_X)<=C$. By @eq:far also $hat(W)_infinity (overline(h)_X,h_X)<=C$. This is a sum of non-negative terms, one of which is $C_(0 0) (integral h_X phi_0)^2+O(X)$, and $integral h_X phi_0$ grows like $X^(l+1)$. So $C_(0 0)=0$, and $C_(0 infinity)=0$ by positivity.

*Step 2: $M_(inn inn)=M_(inn inn)^U$.* Test with $h_X=a(v) X^(-1) p(x\/X)$, where $integral p=1$ and $a=a_0^((l+1))$ with $a_0 in C_c^infinity (RR)$. Then $tilde(a)(k)=O(|k|^(l+1))$, and this removes the static part. For fixed $k!=0$ and $x->infinity$, $e^(i k x) psi^inn=1+Rf e^(2 i k x)+o(1)$ and $e^(i k x) psi^up=Tr e^(2 i k x)+o(1)$. The average over $x$ removes the oscillating terms. By @lem:bound, @eq:lowM and dominated convergence, with $|Tr(k)|>=c|k|^(l+1)$ for small $k$,
$ hat(W)_infinity (overline(h)_X,h_X) -> integral abs(tilde(a))^2 dif M_(inn inn) . $
On the other hand $u-u'=v-v'-2(x-x')$, so averaging @eq:far over $x$ and $x'$ gives $O(X^(-1) log^2 X)$. So the limit is that of $hat(W)_A (overline(h)_X,h_X)$. In the static star
$ hat(W)_A=integral_0^infinity (dif k)/(4 pi k) e^(-i k(t-t')) e_k (x) overline(e_k (x')) , quad e_k (x) -> e^(-i k x)+e^(2 i delta_k) e^(i k x) , $
with real $delta_k$ and $e_k$ regular at the center. There are no bound states since $A>0$. The functions $e_k$ are bounded for $x>=x_2$, if $x_2$ is large, uniformly in $k$. Indeed, normalized at the center, the regular solution tends for $k->0$ to a static one, which must grow at infinity because $A>0$. So the end of the proof of @lem:low (i) gives $e_k (x_2)=O(k)$. The rest is the proof of @lem:bound, since for $x>=x_2$ the potential is that of Schwarzschild and decreasing. So the limit is $integral_0^infinity abs(tilde(a))^2 dif k\/4 pi k$. Since $a_0$ is arbitrary, $dif M_(inn inn)=theta(k) dif k\/4 pi k$.

The bound $|Tr(k)|>=c|k|^(l+1)$ is classical. It also follows from the flux: $e^(i k x)$ at infinity continues inward to $k x tilde 1$ with bounded amplitude and from there grows at most like $r^(-l)$, so $psi^up\/Tr=O(|k|^(-l))$ at $x_1$, while $|psi^up|>=c|k|$ there by @lem:low.

*Step 3: $M_(up up)=M_(up up)^U$ and $C_(infinity infinity)=0$.* Near the future horizon use $v$ and $z=r-1$. The function $hat(D)=hat(W)_infinity-hat(W)_U$ is continuous up to $z=z'=0$. Indeed $W_infinity-W$ is a uniformly convergent integral of continuous functions by @lem:rate, which holds for $r>=r_e$. And $W-W_U$ is smooth there, since both states are Hadamard across the future horizon @dmp with the same commutator @radzikowski. Test with
$ h_j=a(v) thin 2^j p(2^j z) , quad a in C_c^infinity (RR) , quad p in C_c^infinity ((0,infinity)) , quad integral p=0 . $
As $j->infinity$ these functions concentrate at the horizon. By continuity and since $integral p=0$, $hat(D)(overline(h)_j,h_j)->0$. In the spectral form, $e^(-i k t) psi=e^(-i k v) e^(i k x) psi$ with
$ e^(i k x) psi^inn=Tr eta_k (z) , quad e^(i k x) psi^up=e^(2 i k(1+z)) z^(2 i k) overline(eta_k (z))+Rf' eta_k (z) , quad eta_k (z)=1+O(z) , $
where $eta_k$ is smooth in $z$ and $k$, and real at $k=0$. Let $P(k)=integral p(zeta) zeta^(2 i k) dif zeta$, so that $P(0)=0$. Since $integral p=0$, for fixed $k!=0$ the pairing of $h_j$ with $psi^inn$ tends to zero, and that with $psi^up$ tends to $tilde(a) P$ up to a phase.

_Domination._ For $|k|>=1$ all pairings are at most $C_N abs(k)^(-N)$, by @lem:bound and the smoothness of $a$. For $|k|<=1$ the pairing with $psi^inn$ is at most $C|Tr(k)|$. The pairing with $psi^up$ is at most $C|k|$, uniformly in $j$: we have $P(k)=O(k)$, $overline(eta_k)-eta_k=O(k z)$, and $1+Rf'=O(k)$, because $psi^up=O(k)$ at $x_1$ by @lem:low while $phi_0 (x_1)!=0$. With @eq:lowM dominated convergence applies. Finally $phi_infinity=alpha_l log z+beta_l+O(z log z)$ with $alpha_l!=0$, and its pairing tends to $alpha_l tilde(a)(0) P'(0)\/2i$. Altogether
$ integral_(k!=0) abs(tilde(a)(k))^2 abs(P(k))^2 dif (M_(up up)-M_(up up)^U)+1/4 C_(infinity infinity) alpha_l^2 abs(tilde(a)(0))^2 abs(P'(0))^2=0 $
for all $a$ and $p$. For fixed $p$ this says that a finite signed measure, tested with all $|tilde(a)|^2$, is zero. So it vanishes. Since $p$ can be chosen with $P(k_0)!=0$ at any given $k_0!=0$, and with $P'(0)!=0$, both claims follow.

*Step 4: the off-diagonal terms.* For $k<0$ we have $M_(inn inn)=0$, so $M_(up inn)=0$ by positivity. The commutators of $W_infinity$ and $W_U$ agree, so $hat(D)(y,y')=hat(D)(y',y)$. Since $psi_(-k)=overline(psi_k)$, the difference $Delta=M-M^U$ obeys $Delta_(a b) (k)=Delta_(b a) (-k)$. So $M_(up inn)=0$ also for $k>0$.

Hence $hat(D)=0$ in every degree, and $W_infinity=W_U$. #h(0.6em)#h(1fr)$square$

#heading(level: 1, supplement: [Appendix])[The state before the collapse] <sec:vac>

Let the star be static at all times. We show that at first order the state obtained with $g->1$ is the ground state of the interacting field: it is stationary, and it contains only non-negative energies. Let $phi_lambda$ be the interacting field and $y_j=(t_j,bold(y)_j)$. Let $w_n (y_1,...,y_n)$, $n=2,4$, be the connected functions of order $lambda$ of $phi_lambda (y_1) dots.c phi_lambda (y_n)$ with the cutoffs $g_M$, and let $Q_2=q$, $Q_4=2$ as in @sec:early.

#prop("prop:vac", title: "the interacting vacuum")[
  As $M->infinity$ the functions $w_n$ converge as distributions. The limit depends only on the differences of the times. It is the boundary value of a function that is analytic for $"Im" t_1<"Im" t_2<dots.c<"Im" t_n$. At $t_j=-i tau_j$ with $tau_1>dots.c>tau_n$ this function is
  #eqn("eq:euclid", $ -1/2 integral dif tau integral Q_n (bold(z)) product_(j=1)^n K(|tau-tau_j|;bold(y)_j,bold(z)) dvol . $)
]
#proof[
  At first order $phi_lambda (y)=phi(y)-i integral_(z^0<t) [phi(y),v(z)] dvol$, where $v=g phi^4\/4!$. In a product of $n$ fields the terms in which $v(z)$ stands between two neighbors $phi(y_j)$ and $phi(y_(j+1))$ combine to an integral over $z^0$ from $t_(j+1)$ to $t_j$. So
  $ w_n=-i/2 integral_(cal(C)) dif z^0 integral g thin Q_n (bold(z)) product_(j=1)^n W_(cal(C)) (y_j,z) dvol , $
  where the path $cal(C)$ runs along the real axis from $-infinity$ to $t_n$, then to $t_(n-1)$ and so on to $t_1$, and back to $-infinity$. The factor $W_(cal(C)) (y_j,z)$ is $W(y_j,z)=K(i(t_j-z^0)+0)$ before the path has reached $t_j$, and $W(z,y_j)=K(i(z^0-t_j)+0)$ afterwards.

  On the first piece of $cal(C)$ all factors are analytic for $"Im" z^0>0$, and on the last piece for $"Im" z^0<0$. Extend the cutoff $g_M$ almost analytically in $z^0$. By Stokes' theorem the ends of $cal(C)$ can be turned to $+i infinity$ and to $-i infinity$, at the price of an integral that contains $overline(partial) tilde(g)_M$. This integral is the one that was estimated in the proof of @prop:early with $m=M$, and for $y_j$ in a compact set it is $O(M^(-n))$. On the turned path the arguments of $K$ have a positive real part. By @lem:kernel (ii) the integrand far out is $O((|z^0|+|bold(z)|)^(-2n))$ times $Q_n=O(|bold(z)|^(n-4))$. This is integrable in four dimensions, and the part beyond $M$ is $O(M^(-n))$. So the limit exists.

  Now let $"Im" t_1<dots.c<"Im" t_n$. Then the path can be taken to run downward from $+i infinity$ through $t_n,...,t_1$ to $-i infinity$, and all factors are analytic along it. The singularities at $z=y_j$ are of the form $(|z^0-t_j|+d)^(-2)$ and integrable. So the integral is an analytic function of the $t_j$. It does not change when all $t_j$ and the path are shifted. Its boundary values at real times are $w_n$, as for the free two-point function. For $t_j=-i tau_j$ put $z^0=-i tau$. Then $K(i(t_j-z^0))=K(tau_j-tau)$ for $tau<tau_j$, $K(i(z^0-t_j))=K(tau-tau_j)$ for $tau>tau_j$, and $-i dif z^0=-dif tau$. This is @eq:euclid.
]

Analyticity in this domain is the spectral condition: no negative energies occur. The functions @eq:euclid are those of Euclidean perturbation theory. In this sense the collapse starts from the interacting vacuum, as @g2 requires.

#heading(level: 1, supplement: [Appendix])[Proof of the numerical bounds] <sec:proof>

We prove @thm:size. The four numbers are first written as integrals over $r$ and $k$. Lemmas then bound everything that lies outside a finite range of $r$, $k$ and $l$. Inside this range the integrands are made of solutions of ordinary differential equations, and a program encloses them in intervals. In this appendix $k>0$, $s=1\/r$, $z=r-1$ and $lambda_l=l+1/2$, and $rho_k=sqrt(2 lambda_l^2+2)\/k$.

== The integrals

Since $F dif x=dif r$, @eq:dG and @eq:LN give, in units $2M=1$, $delta L=1/2 integral_1^infinity q_U K_1 dif r$ and $delta dot(N)=1/2 integral_1^infinity q_U K_0 dif r$ with
#eqn("eq:K", $ K_a (r)=sum_l (2l+1)/(2 pi) integral_0^infinity k^(a-1) nu(k) "Im"(overline(Tr_l) thin psi_k^inn psi_k^up) dif k . $)
By @lem:low everything converges absolutely. The square $q_U$ is needed in two forms, one that is accurate near the horizon and one that is accurate far away. Let $g_l (omega;r)$ be the Green function of $-partial_x^2+V_l+omega^2$ at coincident points, and
$ S(omega)=sum_(l=0)^infinity [(2l+1)/r^2 g_l (omega;r)-1/sqrt(r(r-1))] , quad quad Q^(inn,up)=sum_l (2l+1)/(8 pi^2 r^2) integral_0^infinity (dif k)/k nu(k) abs(psi_k^(inn,up))^2 . $

#lemma("lem:squares", title: "two formulas for the local square")[
  We have $q_U=q_H-Q^inn=q_B+Q^up$, where
  $ q_H&=(1+s+s^2+s^3)/(192 pi^2)+D/(16 pi^2) , quad quad D=2 sum_(n=1)^infinity (S(n/2)+n/(2F)) , \
    q_B&=-s^4/(192 pi^2 F)+1/(4 pi^2) integral_0^infinity (S(omega)+omega/F) dif omega . $
]
#proof[
  The functions $q_H$ and $q_B$ are the squares in the Hartle–Hawking state and in the static vacuum. The thermal parts of the incoming and of the outgoing modes make the difference to the Unruh state. For $q_H$ separate the points by a Euclidean time $epsilon$, which has period $4 pi$. The two-point function is $(16 pi^2)^(-1) sum_(n in ZZ) e^(i n epsilon\/2) S(|n|\/2)$; the subtraction in $S$ contributes only at $epsilon=0$. The singularity to be removed is $(4 pi^2 d^2)^(-1)$ with the squared distance $d^2=F epsilon^2 (1-F'(r)^2 epsilon^2\/48+...)$, that is, $(4 pi^2 F epsilon^2)^(-1)+s^4\/(192 pi^2 F)+o(1)$. Now $sum_n abs(n) e^(i n epsilon\/2)=-1/2 sin^(-2) (epsilon\/4)=-8\/epsilon^2-1/6+o(1)$. This gives the formula, with the additional term $S(0)$ in $D$. The proof of @lem:near shows that $S(0)=0$. The case of $q_B$ is the same with an integral in place of the sum, and $integral_0^infinity omega cos(omega epsilon) dif omega=-epsilon^(-2)$.
]

== High degrees, high and low frequencies

#lemma("lem:mono", title: "monotone amplitudes")[
  + $|psi_k^inn|$ does not decrease in $r<=r_-$, where $r_-=1.1$, and $r_-=1.135$ if $l>=3$. If $k^2<=V_l (r_-)$, this holds up to the outer point with $V_l=k^2$.
  + $|psi_k^up|$ does not increase in $r>=2.2$. If $k^2<=V_l (2.2)$, this holds from the inner point with $V_l=k^2$ on.
]
#proof[
  With $partial_x s=-s^2 F$ one finds
  $ V''_l=s^4 F [l(l+1)(6-20s+15s^2)+s(12-35s+24s^2)] . $
  This is positive for $r<=r_-$ and for $r>=2.2$. We prove (ii); (i) is its mirror image. Let $p=|psi^up|^2$. From @eq:mode, $p'''+4(k^2-V_l) p'=2V'_l p$. Let $H$ be the solution of $H''+4(k^2-V_l) H=0$ in $y>=x$ with $H(x)=0$ and $H'(x)=1$. This $H$ is bounded, and two partial integrations give
  $ -p'(x)=integral_x^infinity H(y) thin [-2V'_l p](y) dif y . $
  Between two zeros $H$ has a fixed sign. The coefficient $k^2-V_l$ increases with $y$. So if a lobe of $H$ is reflected about its right end, Sturm's comparison shows that the next lobe is shorter and nowhere higher than the reflected one. The function $f=-2V'_l p$ is positive. It decreases for large $y$, because $(log abs(V'_l))'<=-2\/y$ there while $p'\/p=O(y^(-3))$. And it decreases as long as $p'<=0$, because $V''_l>0$. So on $(x,infinity)$ the lobes contribute with alternating signs and decreasing size, the first one is positive, and $-p'(x)>0$. Going down from large $x$, $p'$ can therefore not reach zero before $r=2.2$. Where $V_l>=k^2$, we have $p''=2|psi'|^2+2(V_l-k^2) p>=0$, and $p'<=0$ persists to smaller $x$.
]

#lemma("lem:barrier", title: "waves in the barrier")[
  Let $V_l-k^2>=kappa_i^2$ on consecutive intervals of length $d_i$ that fill $[x_a,x_b]$, and $G=product_i cosh kappa_i d_i$. If $k^2<=V_l (r_-)$, then
  $ |Tr_l (k)|<=|psi_k^inn (x_a)|<=(2k (x_b-x_a))/(G-1) . $
  If $k^2<=V_l (2.2)$, then $|psi_k^up (x_b)|<=2k(x_b-x_a)\/(G-1)$. For all $k$, $l$ and $x$ we have
  $|psi_k (x)|<=sqrt(8)+2k(4+max(0,rho_k+log 3 rho_k))$.
]
#proof[
  Let $b=|psi^inn|$. It tends to $|Tr|$ at the horizon and does not decrease up to $x_a$. In the barrier $b''>=(V_l-k^2) b$, so $b(x_b)>=G thin b(x_a)$. There $b$ is convex, so $b'$ is at most its value at the outer end of the barrier, where $|psi'|^2=cal(E)<=4k^2$ with $cal(E)$ from the proof of @lem:bound. So $b(x_b)-b(x_a)<=2k(x_b-x_a)$. This proves the first claim, and the second is its mirror image.

  For the last one, recall that $|psi|<=sqrt(8)$ where $V_l<=k^2\/2$, and $|psi'|<=2k$ where $k^2\/2<V_l<k^2$. A point of the second set can be reached from an end with $V_l=k^2\/2$ on its own side of the maximum. On the left side $(log V_l)'$ decreases. So the way is longest if it ends at the maximum, which lies in $4\/3<=r<=3\/2$, and it is shorter than $x(3\/2)-x(1.06)<2.6$ since $V_l (1.06)<1/2 V_l (4\/3)$. On the right side $V_l<=(lambda_l^2+1)\/r^2$, so $r<=rho_k$, and the way from the maximum is at most $rho_k+log 3 rho_k$. Where $V_l>=k^2$, $|psi|$ is convex and not larger than at the ends.
]

With the explicit $nu(k)$ these lemmas bound the contributions to @eq:LN, to $Q^(inn,up)$ and to $K_a$ of all degrees $l>12$, of $k<10^(-10)$ and of $k>2.6$. They are tiny: below $10^(-12)$ for $l>12$, below $10^(-10)$ for $k>2.6$, and at most a few times $10^(-8)$ for $k<10^(-10)$.

== Euclidean modes

The sums over $l$ and $n$ in $q_H$ and $q_B$ converge slowly. We compare $g_l$ with an elementary function. Put
$ X=omega^2+F lambda_l^2 s^2 , quad quad t=(F lambda_l^2 s^2)/X in [0,1] , quad quad epsilon=s^2/X . $
There are unique polynomials $A_1$, $A_2$ in $s$ and $t$ with rational coefficients for which
$ gamma=(1+epsilon A_1+epsilon^2 A_2)/(2 sqrt(X)) $
solves the equation of the Green function, @eq:green below, up to terms of relative order $epsilon^3$. The first one is
$ A_1=1/8 (1-6t+5t^2)-5/8 s(1-4t+3t^2)+1/32 s^2 (16-60t+45t^2) . $

#lemma("lem:compare", title: "comparison function")[
  Let $omega>0$ be such that $epsilon<=1\/40$ for all $r>1$. Then $|g_l (omega;r)-gamma|<=epsilon^3 X^(-1\/2)$.
  Put $gamma_plus.minus=gamma plus.minus epsilon^3 X^(-1\/2)$. If $epsilon<=1\/40$ holds only for $r>=r_0$, then for $r>r_0$ an additional error of at most $3 gamma_+ exp(-integral_(x_0)^x dif x'\/gamma_+)$ is possible, where $x_0$ is the value of $x$ at $r_0$.
]
#proof[
  The Green function $g$ of $-partial_x^2+Q$ at coincident points obeys
  #eqn("eq:green", $ 2 g g''-g'^2+1=4Q g^2 . $)
  Conversely, let $gamma>0$ be a function with $integral dif x\/gamma=infinity$ at both ends. Then it is the Green function at coincident points for $Q[gamma]=(1+2 gamma gamma''-gamma'^2)\/4 gamma^2$, because $sqrt(gamma) exp(plus.minus integral dif x\/2 gamma)$ are the two decaying solutions. A Green function at coincident points decreases if $Q$ increases. So it suffices that $Q[gamma_+]<=V_l+omega^2<=Q[gamma_-]$.

  Derivatives with respect to $x$ do not lead out of the polynomials in $s,t,epsilon$: we have $s'=-s^2 F$, $t'=s t(1-t)(3s-2)$, $epsilon'=-s epsilon (2F+t(3s-2))$ and $X'=s t(3s-2) X$. Hence $gamma_plus.minus^2 (Q[gamma_plus.minus]-V_l-omega^2)=epsilon^3 P_plus.minus (s,t,epsilon)$ with polynomials $P_plus.minus$ whose coefficients are known rational numbers. We need $P_+<=0<=P_-$ for $0<=s,t<=1$ and $0<=epsilon<=1\/40$. A program divides this box into $9600$ cells and bounds the Taylor polynomial on each. It finds $P_+<=-0.18$ and $P_- >=0.28$.

  In the second case replace the line by the half-line $x>=x_0$. With Neumann conditions at $x_0$ the Green function becomes larger, and with Dirichlet conditions smaller. For a potential $Q[gamma]$ these two are $gamma (1+c thin exp(-integral_(x_0)^x dif x'\/gamma))$ with $c=(1+gamma'(x_0))\/(1-gamma'(x_0))$ and $c=-1$. We use the first with $gamma_+$ and the second with $gamma_-$. The bounds $|A_1|<=0.13$ and $|A_2|<=0.22$ on the box give $c<=3$.
]

Sums of $gamma$ over $l$ are evaluated with the Euler–Maclaurin formula, with three derivative terms and a bound for the remainder. As $omega->infinity$ the sum over all $l$ is an expansion in odd powers of $1\/omega$. Its first term is $-omega\/F$, and the coefficients of $omega^(-1)$ and $omega^(-3)$ vanish identically in $s$. So $S(omega)+omega\/F=O(omega^(-5))$, and the sums over $n$ and the integrals over $omega$ converge fast. This expansion is not uniform near the horizon, where $F->0$. There we use the following bound.

#lemma("lem:near", title: "near the horizon")[
  Let $z_0=(7\/9)^41 approx 3.35 times 10^(-5)$. Then $-1/3<=D<=1.6$ for $0<r-1<=z_0$.
]
#proof[
  _Lower bound._ The Euclidean Schwarzschild manifold is complete and Ricci-flat. By a theorem of Cheeger and Yau @cy its heat kernel is at least $(4 pi t)^(-2) e^(-d^2\/4t)$. Integration over $t$ shows that its Green function is at least $(4 pi^2 d^2)^(-1)$. This is just the singularity that is subtracted, up to terms that vanish as $d->0$. So $q_H>=0$, which is $D>=-(1+s+s^2+s^3)\/12$.

  _Upper bound, small $n$._ For $omega=n\/2$ the function $cal(G)=g_l\/r^2$ is the Green function at coincident points of
  $ H=-partial_r thin r(r-1) partial_r+l(l+1)+(n^2 r^3)/(4(r-1))=H_0+n^2 b , quad quad b=((r+1)(r^2+1))/(4r)>=1 , $
  where $H_0$ is the Legendre operator with $n^2\/4r(r-1)$ as the last term. Let $u=sqrt(F(r))$ and $v=sqrt(F(r'))$. For $H_0$ the addition theorem of the Legendre functions reads
  $ sum_l (2l+1) P_l (cos theta) thin cal(G)_0 (r,r')=e^(-n mu)/(2 N sinh mu) , quad quad cosh mu=((2r-1)(2r'-1)-cos theta)/(4N) , $
  with $N^2=r(r-1) r'(r'-1)$.
  For $r'=r$ and $theta->0$ it gives
  $ sum_l [(2l+1) cal(G)_0 (r,r)-1/sqrt(r(r-1))]=-n/(2r(r-1)) . $
  For $n=0$ we have $H=H_0$, and so $S(0)=0$. For $n>=1$ and any $r_c>r$ let $W=n^2 b$ for $r'<r_c$ and $W=0$ otherwise. Then $W<=(r_c^4-1) H_0$, because $n^2 b=(r^4-1) n^2\/4r(r-1)$. Since $(1+a)^(-1)<=1-a r_c^(-4)$ for $0<=a<=r_c^4-1$, we get
  $ H^(-1)<=(H_0+W)^(-1)<=H_0^(-1)-r_c^(-4) H_0^(-1) W H_0^(-1) . $
  The last term, at coincident points and summed over $l$ with the weight $2l+1$, contains $sum_l (2l+1) cal(G)_0 (r,r')^2=(2N)^(-1) integral e^(-2 n mu) (sinh mu)^(-1) dif mu$, by the orthogonality of the $P_l$. Here $e^(-mu)$ runs from $u v$ to $min(u\/v,v\/u)$. With $tau=e^(-mu)$, $dif r'\/sqrt(r'(r'-1))=2 dif v\/(1-v^2)$ and $b>=1$ we find
  $ integral_1^(r_c) n^2 b sum_l (2l+1) cal(G)_0^2 dif r'>=(2 n^2)/sqrt(r(r-1)) integral_(sqrt(F\/F_c))^1 (tau^(2n) dif tau)/(1-tau^2) integral_(u tau)^(u\/tau) dif v=n/r (1-(F/F_c)^n) , $
  where $F_c=F(r_c)$. Altogether
  #eqn("eq:smalln", $ S(n/2)+n/(2F)<=n/r [(r+1)/2-r_c^(-4) (1-(F/F_c)^n)] . $)

  _Upper bound, conclusion._ Take $r_c-1=6(r-1)$. Use @eq:smalln for $n<=N$ and @lem:compare for $n>N$, with $N>=28$ chosen such that $(28\/(N+1))^4<(r-1)\/z_0<=(28\/N)^4$. The error of the comparison, summed over $l$ and $n>N$, is at most $6.4\/(F N^4)$ up to smaller terms. For $28<=N<3000$ the sum of the two parts is evaluated by the program. It is at most $1.51$. For larger $N$ each term is smaller.
]

== The computation

_Arithmetic._ Every number is stored as a ball, a center and a radius, as in @arb. Each operation returns a ball that contains all exact results, including the rounding error of the floating-point operation. We assume that the processor rounds as the IEEE standard prescribes, and that the elementary functions of NumPy have a relative error of at most $10^(-14)$. The explicit bounds of the lemmas are evaluated in ordinary floating-point arithmetic and enlarged by a safety margin.

_Waves._ The function $phi=psi\/r$ solves
$ z^2 (1+z) phi''+z(1+2z) phi'+(k^2 (1+z)^3-l(l+1) z) phi=0 , $
where the prime is now the derivative in $z$. On an interval with center $c$ and half width $h<=c\/5$ we use its Taylor series about $c$. A Gronwall estimate on the complex disc of radius $4h$ bounds the omitted terms. At the horizon we use the power series of $z^(i k) phi$, and at large $r$ the asymptotic series in $1\/r$. For the latter it is essential to start at complex radii $r=r_1+i y$: the error is the integral of the residual along a ray on which $e^(2 i k x)$ decays. From there the solution is carried back to the real axis. The same code runs with $k^2<0$ for $g_l$ and with complex $k$.

_Integrals._ Let $f$ be analytic with $|f|<=M$ on the disc $|zeta|<=theta$, $theta>1$. The Gauss formula with $m>=2$ nodes on $[-1,1]$ has an error of at most
$ 64/15 (M rho^(-2m))/(1-rho^(-2)) , quad quad rho=theta+sqrt(theta^2-1) . $
This is Theorem 19.3 of @trefethen. Indeed, the Chebyshev coefficients of $f$ are at most $2M rho^(-j)$. The formula is exact for degrees below $2m$ and for odd functions, and for even $j>=4$ its error on $T_j$ is at most $2+2\/(j^2-1)<=32\/15$. We use $24$ nodes and $theta=2$ on each of 206 intervals in $z$, and $16$ nodes and $theta=1.6$ on 77 to 206 intervals in $k$. The bounds $M$ come from the Taylor series for the discs in $r$, and from a chain of small balls along the circle for the discs in $k$.

_No poles._ The bound on the circle holds inside if $Tr_l=2 i k\/W$ is analytic there, where $W$ is the Wronskian of $psi^inn\/Tr$ and $psi^up\/Tr$. On the real axis $|W|>=2k$, and for $"Im" k>0$ a zero of $W$ would be a square-integrable solution of @eq:mode with $k^2 in.not [0,infinity)$. Below the axis the program computes the winding number of $W$ along the boundaries of 62 boxes that cover all discs, for each $l<=12$. It is zero. (As a test, larger boxes were tried. The program then finds the known resonance at #box($k=0.221-0.210i$) for $l=0$.)

_The range._ For $r-1<=(7\/9)^62 approx 1.7 times 10^(-7)$ we use @lem:near and @lem:barrier. Up to $r=1+z_0$ the kernels $K_a$ are computed, and @lem:near bounds $q_H$. From there to $r=2$ we use $q_H-Q^inn$, with $l<22 F^(-1\/2)$ and $n<=40$ computed and @lem:compare for the rest. For $2<=r<=128$ we use $q_B+Q^up$, with $l<24$ computed. For $r>8$ only $l<=6$ and $k<=1.6$ are resolved. For $l>6$ the modes are bounded by their size at $r=8$, by @lem:mono, and for $k>1.6$ by $|psi_k|^2<=8$, since $V_l<=k^2\/2$ there.

_Large radius._ Let $R=128$. Beyond it we write $psi^up=Tr f$ with $f=|f| e^(i theta)$. Then $theta'=k\/|f|^2$, and $"Im"(overline(Tr) psi^inn psi^up)=Gamma abs(f)^2 "Im"(Rf e^(2 i theta))$ because $psi^inn=overline(f)+Rf f$. So
$ integral_R^infinity Q^up "Im"(overline(Tr) psi^inn psi^up) dif r=Gamma/k integral Q^up F abs(f)^4 "Im"(Rf e^(2 i theta)) dif theta . $
The factor $Q^up F abs(f)^4$ decreases, by @lem:mono and because $F r^(-2)$ does. By the second mean value theorem the integral is at most $(Q^up F abs(psi^up)^4)(R)\/(k Gamma)$. It is also at most $R thin (Q^up abs(psi^up)^2) (R)$. For each interval in $k$ the smaller bound is taken. The other part of $q_U$ is small: $integral_R^infinity abs(q_B) dif r<10^(-7)$, by an enclosure up to $r approx 1.2 times 10^10$ and the crude bound $r^2 abs(q_B)<100$ beyond.

_Result._ The program returns
$ L&=7.43868694 times 10^(-5) , quad quad & delta L\/L&=-1.36396 times 10^(-3) , \
  dot(N)&=6.64853869 times 10^(-4) , quad quad & delta dot(N)\/dot(N)&=-2.01443 times 10^(-3) , $
in the units of @eq:result, with errors of at most $5 times 10^(-14)$, $1.7 times 10^(-6)$, $7 times 10^(-13)$ and $5.3 times 10^(-6)$. This proves @thm:size. The same run gives @tab:deg and $c_infinity=(7.765316 plus.minus 0.000001) times 10^(-4)$. @tab:budget shows where the errors come from. #h(0.6em)#h(1fr)$square$

#figure(kind: table, placement: auto, caption: [Origin of the error bounds for $delta L$ and $delta dot(N)$, relative to these numbers, in units of $10^(-4)$.])[
  #set text(9.5pt)
  #table(columns: 5, align: (left, right, right, right, right), stroke: none, inset: (x: 11pt, y: 3.6pt),
    table.hline(stroke: 0.8pt),
    table.header([], [$r<2$], [$2<r<8$], [$8<r<128$], [$r>128$]),
    table.hline(stroke: 0.4pt),
    [$delta L$], [3.1], [0.8], [0.04], [8.2],
    [$delta dot(N)$], [4.9], [0.8], [0.03], [20.4],
    table.hline(stroke: 0.8pt))
] <tab:budget>

The computation takes about five minutes. It was tested in three ways that are not part of the proof: the two formulas of @lem:squares were compared where both are accurate, the resonance above was found, and all values were compared with those of a separate, simpler program.

#v(0.6em)
#show bibliography: set text(8.6pt)
#show bibliography: set par(first-line-indent: 0pt, leading: 0.46em, spacing: 0.5em)
#set heading(numbering: none)
#bibliography("refs.yml", title: "References", style: "springer-mathphys")
