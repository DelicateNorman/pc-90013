# A mixed variance bound for seventeen-stage SSP Runge–Kutta methods

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
16 December 2026 / [Physics Commons PC-90013, part (b)](https://github.com/OpenRSI-Foundation/physics-commons/issues/290)

**Theorem.** For the nonlinear strong-stability-preserving coefficient
of explicit seventeen-stage methods of classical order four,
$$
                     C^*_{17,4}<95/8=11.875.
$$
The bound applies to unrestricted real coefficients. It lowers the
global upper bound of [Asagiri, #1065](https://github.com/OpenRSI-Foundation/physics-commons/issues/1065)
by $0.060$. It does not address construction of a new tableau or
determine the exact optimum.

The key change concerns a conditional mean deficit $a$ and a
mass-weighted variance $v$. We keep the product $w=av$ **for
every upper deficit**, not only for the paths that have visited all
earlier stages in time. The inequality
$$
 w-kv\le \sum_{d>0}z_d\,d\max_{l\le t\le h}(t-k)(d-t)
$$
couples them for several slopes $k$, where the $z_d$ are masses
of the lower deficits and $l\le a\le h$. The maximum is just
a clipped quadratic vertex. This permits retaining the last
order identity as an equality, without division by a possibly
zero group mass. We also simplify the rank constraints. The
proof below and the attached integer data suffice on their own.

## 1. What the order equations require

Number stages $0,\ldots,16$ and append the output as row $17$.
Let $B$ have top left block $A$, last row $(b^T,0)$ and last
column zero. At a positive test radius $r$ put
$P=rB(I+rB)^{-1}$. The four tests of the problem are
equivalent to $P\ge0$, $P\mathbf1\le\mathbf1$: its first
column block is $r\binom{A}{b^T}(I+rA)^{-1}$, while
$I-P=(I+rB)^{-1}$. Strict lower triangularity gives
$$
                         rB=\sum_{j=1}^{17}P^j .
$$
At any fraction $0<t\le1$ of this radius the new transition
matrix is $tP(I-(1-t)P)^{-1}$. The finite geometric sum is
substochastic. The first order equation gives $r\le17$ by
the last row sum of $rB$. For $11\le r\le17$ all entries of
$B$ are bounded by $17/11$, and the tests and equations are
closed (the inverses are finite polynomials). Therefore excluding
$r=95/8$ gives a strict bound even on the supremum: a sequence
of feasible pairs approaching this radius would have a feasible
limit. We now fix this $r$.

Start a decreasing random walk at 17 with transition matrix $P$,
stopping with the unused row probability. Let $K$ count stages
visited after the start, $H_i$ denote a visit to $i$, and on $H_i$
let $X,Y$ count visits strictly below and above $i$ respectively,
excluding the output. Since there are no repeated visits, $rB_{ij}$
is the probability of ever visiting $j$ starting from $i$. The
Markov property gives conditional independence of $X$ and $Y$,
with
$$
 m_i=E[X\mid H_i]=r c_i,\quad
 E[X(X-1)\mid H_i]=2r^2(Ac)_i,\quad c=A\mathbf1.
$$
These formulas count one and two marks below $i$. Write
$[u]=\sum_i E[\mathbf1_{H_i}u]$ with $u$ evaluated at that stage.
Zero-probability visits may provisionally be ignored.

Counting $j$ marks by multiplying visit probabilities gives
$E\binom Kj=((rB)^j\mathbf1)_{17}$ for $1\le j\le4$.
The equations for $b^T\mathbf1,b^Tc,b^TAc,b^TA^2c$
therefore give
$$
                 E(K)_j=r^j\quad(0\le j\le4),\qquad
                 (K)_j=j!\binom Kj .                         \tag{1}
$$
The equations for $b^Tc^2,b^TAc^2,b^Tc^3,b^T(c\circ Ac)$
respectively say
$$
 [m^2]=r^3/3,\quad [Ym^2]=r^4/12,\quad
 [m^3]=r^4/4,\quad [mX(X-1)]=r^4/4.
$$
For example, marking a higher visit before $i$ gives the
second identity, and the factor $2$ for the lower pair turns
$1/8$ into $1/4$ in the fourth.

Set $W_i=\operatorname{Var}(X\mid H_i)$. Pathwise sums of
$X^2$ and $YX^2$ over visits are
$2\binom K3+\binom K2$ and $2\binom K4+\binom K3$.
Subtract $[m^2]$ and $[Ym^2]$ after taking expectations, using
conditional independence for the second. Also
$[mW]=[mX(X-1)]+[mX]-[m^3]$ and $[mX]=[m^2]$. We obtain
$$
               [W]=r^2/2,\qquad [YW]=r^3/6,\qquad
               [mW]=r^3/3 .                                   \tag{2}
$$

## 2. Finite bounds from lengths

Write $p_j=\Pr(17-K=j)$ and $p=p_0$. Equation (1) defines a
polytope of probabilities. Its vertices have at most five
nonzero masses: otherwise the columns on the support admit
a nonzero null vector allowing small perturbations in both
directions. Five columns are independent by polynomial
interpolation. Pad smaller supports with zeros.

For each of the $\binom{18}5=8568$ sets $S$ of lengths,
the unique candidate mass at $k\in S$ is
$$
                 E\prod_{j\in S\setminus\{k\}}
                      \frac{K-j}{k-j}.
$$
The checker expands this polynomial in ordinary powers, using
$E K^j$ for $j=0,\ldots,4$ equal to
$1,r,r^2+r,r^3+3r^2+r,r^4+6r^3+7r^2+r$.
It clears denominators and discards any negative candidate.
All 94 retained vertices have $p>0$. Thus every stage has positive
visit probability. A ratio of a linear form in the masses to $p$
is a convex combination of the vertex ratios, with barycentric
weights reweighted by the respective $p$'s.

We take upper bounds $C_j$ on $p_j/p$ for $1\le j\le16$,
$U_i^0$ on $\sum_{j=1}^i p_j/p$, and $B_\pm$ on
$\sum_{j=1}^{16}(\pm(j-7))_+p_j/p$. All are maxima over
vertices rounded up to the next multiple of $1/1000$ (exact
multiples unchanged). The result includes
$B_+=0.863$, $B_-=1.230$. Deficit 17 has no visited stage
but **is** included in (1).

## 3. Groups and intervals

Write $D=i-X$, $E'=16-i-Y$ and introduce
$$
 z_{ide}=\Pr(H_i,D=d,E'=e),
 \qquad 0\le d\le i,\quad 0\le e\le16-i .
$$
For paths of deficit $j$ the visit of increasing rank $x$
(zero based) has index $x+d$ if $d$ stages are missing below it.
Consequently
$$
 \sum_{d=0}^j z_{x+d,d,j-d}=p_j
 \qquad (0\le j\le16,\ 0\le x<17-j).
$$
At fixed $i$ put $F_d=z_{id0}$, $G_e=z_{i0e}$.
Here $F_0=G_0=p$ and conditional independence implies
$p z_{ide}=F_dG_e$. For a fixed $d$, $F_d$ is nondecreasing
with $i$: on this event all omissions lie below $i$.
Similarly $G_e$ is nonincreasing. These two endpoint
monotonicities suffice in our system; we do not impose the
other cumulative rank comparisons of #1065.

Set $T_i=\sum_{d>0}F_d$, $f_i=T_i/p$. This last quantity is
nondecreasing, initially in $[0,U_i^0]$. At a split $f_j\le s$
versus $f_j\ge s$, reduce the upper bound to at most $s$ up to
and including $j$ in the first child, and raise the lower bound
to at least $s$ from $j$ onward in the second. The children
cover the parent, including every equality.

Fix a leaf. Write $L\le f_i\le U$, suppress $i$ and fix $e$.
Use $z_d=z_{ide}$, $g=z_0=G_e$, $N=\sum_{d>0}z_d$ and
$S_j=\sum_d d^j z_d$ with $S_0=g+N$. Then
$$
 N=f_i g,\qquad Lg\le N\le Ug.
$$
This includes $e=0$, which enforces the leaf constraint.
For $e>0$, $g\le C_ep$ gives
$$
 N-Lg\le C_e(T_i-Lp),\quad Ug-N\le C_e(Up-T_i),\quad
 z_d\le C_eF_d\quad(d>0).
$$
The common conditional mean deficit $a=i-m_i$ equals
$\sum_d dF_d/(p+T_i)$. By $F_d\le p_d$ the numerator divided
by $p$ lies between $7 f_i-B_-$ and $7 f_i+B_+$.
Since $B_+<7$, both bounds after division by $1+f_i$
increase in $f_i$. Use
$$
 l=\max\left(0,\left\lfloor\frac{7L-B_-}{1+L}\right\rfloor_M\right),
 \quad
 h=\min\left(i,\left\lceil\frac{7U+B_+}{1+U}\right\rceil_M\right),
$$
where subscripts denote rounding to multiples of $1/M$,
$M=1000$. Thus $l\le a\le h$ and $lS_0\le S_1\le hS_0$.

## 4. The local moment inequalities

Stage $0$ has no lower visits and contributes zero to (2).
For each other stage and **each** $e$ define
$$
             v_e=S_0 W_i=S_2-aS_1,\qquad w_e=a v_e.
$$
Indeed $S_1=aS_0$ by conditional independence, and the
conditional variance of $D$ equals that of $X$. If $g=0$ the
whole group vanishes. We write $v,w$ within a group.

**Mixed supports.** For any real $k$,
$$
 w-kv=\sum_{d>0}d z_d(a-k)(d-a)
 \le\sum_{d>0}d z_d(t_d-k)(d-t_d),\quad
 t_d=\min(h,\max(l,(d+k)/2)).
                                                        \tag{3}
$$
The equality uses $S_2-a S_1$, and the bound maximizes a concave
quadratic separately for each $d$. In particular, no synchronization
of the separate maximizers is assumed. For $e=0$ we use
$k=0,2,3,4,5,6,7$ and for $e>0$ use $k=-6,-3,0,2,4,5$.
The replay uses $2Mt_d$, so half-grid vertices stay exact.
Always $w\le hv$.

For $e=0$ we retain the following tangent bounds from #1065.
For $t=0,1/2,\ldots,6$,
$$
 w\le a(S_2-7S_1)+(7-2t)(S_2-v)+t^2 S_1.
$$
The difference is $(a-t)^2 S_1$. Replace the first term by
$\sum_d d(d-7)z_d\,u_d$, with $u_d=h$ for $d\ge7$ and
$u_d=l$ otherwise. These bounds use a common tangent, whereas
(3) chooses the clipped vertex separately for each component.

**Variance envelopes.** We give the other local inequalities,
following #1065, to specify every row used by the certificate.
Since $v=\min_t\sum_d (d-t)^2z_d$, use
$$
 \sum_d(d-l)(d-h)z_d\le v\le \sum_d(d-t)^2z_d
 \qquad (t=0,1/2,\ldots,\min(i,6)).
$$
The left side minus $v$ equals $S_0(a-l)(a-h)$.
For $e>0$, proportionality gives $v_e=(G_e/p)v_0\le C_ev_0$.
Restore the stage subscript for the main variances. For $i\ge2$,
$$
 v_{i,0}-v_{i-1,0}
 \ge\sum_{d=1}^i(F_{i,d}-F_{i-1,d})
                  \operatorname{dist}(d,[l,h])^2 ,
$$
with $F_{i-1,i}=0$. Evaluate the old masses at the new minimizer
$a$: their cost is at least the old minimum. The additional
masses are nonnegative, with no change at $d=0$.

For two more lower bounds, Cauchy gives $S_1^2\le N S_2$,
hence $v\ge S_2/(1+f_i)$ using $N=f_i g$ (trivial if $g=0$).
Split $S_2=qN+\sum_{d>0}(d^2-q)z_d$ for $q=0,49$. Concavity
of $u/(1+u)$ on $[L,U]$ gives the chord bound
$(u+LU)/((1+L)(1+U))$, valid also for $L=U$.
Bounding the remaining denominators according to sign gives
$$
 v\ge q\,\frac{N+LUg}{(1+L)(1+U)}
       +\sum_{d>0}\frac{(d^2-q)z_d}{1+u'_d},\qquad
 u'_d=\begin{cases}
       U&d^2\ge q,\\ L&d^2<q.
      \end{cases}
$$

**Closing equations.** Since $Y=16-i-e$ within a group,
(2) becomes, summing over $1\le i\le16$, $0\le e\le16-i$,
$$
 \sum v_{i,e}=r^2/2,\qquad
 \sum (16-i-e)v_{i,e}=r^3/6,\qquad
 \sum (i v_{i,e}-w_{i,e})=r^3/3 .
$$
In particular we do not replace $w_{i,e}$ by its upper bound
in the last sum when $e>0$. All constraints are necessary;
no assertion that the relaxation characterizes tableaux is needed.

## 5. How to verify the finite contradiction

Run `python3 -ISB verify.py` in the supplied directory. No LP
solver is used in verification. `proof.json.gz` decompresses to
$[1000r,\text{tree}]$. An internal node has four entries:
stage, $1000s$, lower child and upper child. A leaf is a
one-element array containing pairs (zero-based row index,
integer multiplier). The rows are generated in order by
`constraints` after clearing positive denominators.
All branch endpoints, the length bounds and the test radius are
represented in thousandths. The unknowns themselves are unscaled.

For each leaf write the rows as equalities or $A_jx\le b_j$.
The verifier sums with the supplied multipliers, enforcing
nonnegative signs for inequality rows. Every variable is
nonnegative and at most $M_t$ for its column $t$, where
$M_t=1$ for probabilities and $T_i$, $256$ for $v$, and $4096$
for $w$ since $0\le D,a\le16$. If the resulting row is
$c x\le b$, the integer test is
$$
                        b<\sum_t M_t\min(0,c_t).
$$
This is impossible for any point in the box. This last test
absorbs all coefficient residuals from the search and rounding,
so neither a precision assumption nor an LP tolerance enters
the theorem.

The data certify 1,972 leaves, with maximum depth 28.
The closed splits and the preceding contradiction at every leaf
exclude feasibility. Compactness as in Section 1 completes
the proof.

## Sources and scope

- [Lehn, statement and contribution criteria #290](https://github.com/OpenRSI-Foundation/physics-commons/issues/290).
  The linear threshold $12$ is a separate result: see
  [Ait-Haddou, Theorems 1.3 and 4.2](https://arxiv.org/abs/1804.09972v2)
  with $m=16$. We need no linear upper bound as input.
- [Titov, #311](https://github.com/OpenRSI-Foundation/physics-commons/issues/311)
  and [#396](https://github.com/OpenRSI-Foundation/physics-commons/issues/396):
  path variance identities and earlier bounds $11.99$, $11.984$.
  [#456](https://github.com/OpenRSI-Foundation/physics-commons/issues/456)
  addresses local maximality.
- [Asagiri, #1065, fixed proof and verifier](https://github.com/renasagiri/pc90013-ssp17-global-upper-11935/tree/3e56a07bc7c8fff27b2dd189d6fc049a81b65283).
  We use the joint deficits, branch variable, variance cuts,
  main-group tangents and integer contradiction method. Our
  search extended the fixed system. Our replay reconstructs
  the inequalities independently and does not require any file
  from the earlier proof.
