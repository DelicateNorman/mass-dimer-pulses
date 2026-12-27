# Solitary pulses at three mass ratios

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal contributors. Literature question and partial results for review.

## 1. Can exact cancellation recur indefinitely?

A pulse in an alternating chain can excite an optical mode. A tiny periodic ripple extending to infinity is still incompatible with exponential localization. Faver and Hupkes [1, §1.4, Question 1; §5, item 2] discuss whether the ripple can vanish and the evidence for a sequence of special mass ratios approaching zero.

We ask for accumulation at **one common speed** in the chain with quadratic force. We make the speed quantifier explicit in §2. This is not a request to show that a particular family constructed with a nonzero ripple has zero ripple.

We supply a computer-assisted partial result. At the single speed $c=32$ there are at least three distinct mass ratios giving exponentially localized strains and velocities. The respective ratios, to within $10^{-12}$, are
$$
         0.330837331054,\qquad 0.119021973612,\qquad
         0.067987536619.
$$
All three persist locally if the mass ratio is allowed to vary with the speed. No stability or infinite-sequence result is claimed.

The proof uses evolution for just the time it takes to move one lattice spacing. Two reflections turn one unit of scaled time into a translating orbit. The nonlinear equations for matching the reflections have an inverse estimate on an infinite sequence space. This is also why a check on a finite chain is not the proof.

Sections 2–6 give the problem, the test and the main theorem. Sections 7–17 justify the interval certificate. Sections 18–21 give the computed bounds and independent checks. Sections 22–23 discuss the remaining question and sources.

\newpage

## 2. Precise question

Let $m_{2j}=1$, $m_{2j+1}=m\in(0,1)$ on the integer lattice. The same force $F(r)=r+r^2$ acts across every spring. There is no positive-part cutoff. With bond strain $r_j=q_{j+1}-q_j$, the equations are
$$
                 m_j\ddot q_j=F(r_j)-F(r_{j-1}).               \tag{1}
$$
Look for traveling strains $r_j(t)=f_{j\bmod 2}(j-ct)$ with real $C^2$ profiles. Equivalently impose, with the profile subscripts read modulo two,
$$
\begin{aligned}
 c^2 f_i''(x)&=m_{i+1}^{-1} F(f_{i+1}(x+1))\\
 &\quad -(1+m^{-1})F(f_i(x))+m_i^{-1}F(f_{i-1}(x-1)).
\end{aligned}                                                   \tag{2}
$$
Require a nonzero pair with $|f_i(x)|\le C e^{-\alpha |x|}$ for some $C,\alpha>0$. There is no imposed symmetry, positivity or single-peak assumption. The displacement need not vanish at both ends.

**Open question.** Is there a fixed finite speed $c>\sqrt2$ and a strictly decreasing sequence $m_k\downarrow0$ for which (2) has such a solution for every $m_k$? The profiles and the localization constants may vary with $k$.

This is an existence version of the accumulation question in [1–3]. We do not require an exhaustive discrete classification or prescribe the speed in advance. In particular $32$ is used for the partial result, not required in the question. With masses as in (1) the sound speed is $\sqrt{2/(1+m)}$, tending to $\sqrt2$ in the small-mass limit. Our labeling exchanges the two parities relative to [1, (1.2.4)].

\newpage

## 3. Strains, velocities and time scaling

Put $s=ct$, $\delta=c^{-2}$, $w=1/m$ and $w_j=1$ for even $j$ and $w$ for odd $j$. Write
$$
 R_j(s)=r_j(t)/c^2,\quad V_j(s)=\dot q_j(t)/c^3,\qquad
 G(R)=\delta R+R^2.
$$
The first-order equations, with primes now denoting $s$ derivatives, are
$$
 R_j'=V_{j+1}-V_j,\qquad
 V_j'=w_j\big(G(R_j)-G(R_{j-1})\big).                          \tag{3}
$$
In these variables a translating orbit obeys
$$
             (R_j,V_j)(s+2)=(R_{j-2},V_{j-2})(s).              \tag{4}
$$
In particular (4) has a single sign convention for both components.

For clarity, any pair in (2) with the required decay leads to an orbit of (3)–(4). Its second derivatives decay exponentially by (2), hence so do the first derivatives by integration and the vanishing profile limits. The sampled scaled strains and their first two derivatives are summable, uniformly on compact time intervals. Their sum has second derivative zero by telescoping the strain equation, and is periodic by the strain version of (4). Hence the sum is constant.

Set $V_j=\sum_{i<j}R_i'$. By constancy of the strain sum we can also use $-\sum_{i\ge j} R_i'$. This gives exponential decay at either end and (4). Summing the strain equation once in the index gives the second equation of (3). Conversely the certified orbits of (3) will give both strains and actual displacements by the construction in §5.

The large speed here permits a small linear coefficient while retaining a fully nonlinear center. The scaling does not remove $\delta$.

\newpage

## 4. Reflection matching

For integer $p$ let $\mathcal R_p$ act by
$$
       (\mathcal R_p R)_j=R_{2p-1-j},\qquad
       (\mathcal R_p V)_j=V_{2p-j}.
$$
If $U=(R,V)$ solves (3), then $\mathcal R_p U(-s)$ solves it as well. Each difference reverses order under reflection, and $w_j=w_{2p-j}$. Impose
$$
          U(0)=\mathcal R_0 U(0),\qquad U(1)=\mathcal R_1 U(1).
$$
The first condition reduces the initial data to the half-line $R_j(0),V_j(0)$, $j\ge0$. Include $w$ as an unknown. With $U$ evaluated at time one, define the matching map $\mathcal F$ by
$$
\begin{aligned}
 \mathcal F_{R,j}&=R_{j+2}(1)-R_{-1-j}(1),\\
 \mathcal F_{V,j}&=V_{j+2}(1)-V_{-j}(1) \qquad(j\ge0),\\
 \mathcal F_*&=R_1(1)-R_0(1).
\end{aligned}                                                   \tag{5}
$$
These equations enumerate the second reflection exactly: the site $1$ is fixed and the central pair of bonds gives the scalar equation. Setting the scalar aside without another argument would leave an unmatched bond.

At a zero of (5), reflect the segment across time one with $\mathcal R_1$ to extend it to $[1,2]$. Its value at two equals $\mathcal R_1\mathcal R_0 U(0)$, which shifts by two sites to the right. Extend by (4) in both directions. The extensions agree at their joins, and so do their derivatives since the vector field is the same on both sides. This gives an entire solution. The reflection ansatz is sufficient for our construction, not a necessary condition in the question.

\newpage

## 5. Recovering the traveling wave

Suppose a zero gives $|R_j|+|V_j|\le C2^{-|j|}$ throughout $[0,1]$. Reflection with a fixed shift gives the same bound with a changed constant on $[0,2]$. On all other intervals (4) then gives
$$
                  |R_j(s)|+|V_j(s)|\le C'2^{-|j-s|}.
$$
For each parity $i$ define $f_i(x)=c^2 R_j(j-x)$ for any $j$ of that parity. This does not depend on the choice by (4), and (3) gives (2). The profiles and their first two derivatives decay exponentially.

In fact set
$$
               q_j(t)=c^2\sum_{i<j}R_i(ct).
$$
Equations (3) and the decay allow termwise differentiation, giving $\dot q_j=c^3V_j(ct)$ and (1). These displacements also translate. They are bounded and may have different limits at the two ends. Positions that decay to zero at both ends would impose a further constraint not appropriate to this problem; see §20.

The sum of absolute kinetic and potential contributions converges, since in scaled units the energy divided by $c^6$ is
$$
  \sum_j\left(\tfrac12 m_j V_j^2+
                    \tfrac{\delta}{2}R_j^2+\tfrac13 R_j^3\right).
$$
Its derivative vanishes by (3) and summation by parts. Our result uses the quadratic force as an exact lattice model. It is not an approximation theorem for large strains in an actual material, and we do not identify this force with a unilateral Hertz contact.

The remaining task for each witness is to produce a zero in a space enforcing the assumed spatial bound. The sitewise matching equations are infinite in number, even though the time interval is finite.

\newpage

## 6. The result and the three data files

**Theorem for review.** At $\delta=1/1024$, for each of the three supplied centers $\bar z$, the matching map has a zero in the closed ball of radius $\rho=10^{-25}$ defined in §7. The derivative there is invertible. The resulting waves are nontrivial, and their mass ratios lie in the separate intervals
$$
\begin{array}{c|l}
 \text{data file}& \text{interval for }m\\ \hline
 \text{case3.json}&(0.3308373310539,\ 0.3308373310540)\\
 \text{case8.json}&(0.1190219736120,\ 0.1190219736121)\\
 \text{case14.json}&(0.0679875366190,\ 0.0679875366191)
\end{array}
$$
The index in a filename is just a label. The last entry in a file is the approximate **reciprocal** mass $w$, not $m$. At all three zeros $R_0(0)>0.45$. The same conclusions on existence in the three mass intervals hold for $c$ in an open interval about 32, with the data and masses allowed to vary.

Each input consists of 29 finite decimals interpreted as rationals: $R_0,\ldots,R_{13}$, then $V_0,\ldots,V_{13}$ at time zero, then $w$. For the center set the remaining nonnegative-index coordinates to zero, and reflect as in §4. There is no truncation condition on the **solution**. The intervals in the table are deliberately wider than the enclosures obtained by inverting the last coordinate plus or minus $\rho$.

The calculator **certify.py** uses real balls and the norm estimates below. The discovery procedure **seed.py** and **generate.py** is supplied separately for reproducibility. Only the decimal centers, not their accuracy as estimated during discovery or the success flags of nonlinear solvers, enter the proof.

\newpage

## 7. The spaces used in the certificate

Let $J=14$, $W=4$ and put $b_j=2^j$ for $0\le j<J$, $b_j=W2^j$ for $j\ge J$. Give the initial half-line data and $w$ the norm
$$
 \|z\|=\max\big\{|w|,\ \sup_{j\ge0} b_j |R_j|,\
                                 \sup_{j\ge0} b_j |V_j|\big\}.
$$
Use this same weighted supremum space for (5), with the scalar slot occupied by $\mathcal F_*$. Refer to $j<J$ and the scalar as the core. The tail starts at $J$.

For time integration use a different norm. On the whole lattice define
$$
 a(j)=\max(j,-1-j),\quad b(j)=|j|,\qquad
 X_j=2^{a(j)}R_j,\qquad Y_j=2^{b(j)}V_j.
$$
Include $w'=0$ and use
$$
             \|(X,Y,w)\|_t
              =\max\{\|X\|_\infty,\ \|Y\|_\infty/12,\ |w|\}.
$$
Reflection of the initial data about zero has norm at most one from the first space into the time space. Reading out (5) from the final state has norm at most $96=2\cdot12 W$, since the referenced sites carry at least the output's power of two. In fact the weights for the first summands exceed it by a factor four for each nonscalar equation.

Both spaces are Banach spaces, by their isometries to finite products of bounded-sequence spaces and the reals. In the time norm, (3) is a polynomial vector field made from bounded shifts, pointwise multiplication and the parameter $w$. Standard ODE existence and smooth dependence on a Banach space apply on bounded time segments on which the solution stays bounded. The following enclosures also prove the required continuation up to time one.

\newpage

## 8. Flow and variation estimates

Write $H_j=\delta X_j+2^{-a(j)}X_j^2$. The weighted equation for $X_j'$ takes the two adjacent $Y$ entries with absolute coefficients $1,1/2$. The equation for $Y_j'$ takes $H_j,H_{j-1}$ with opposite signs and absolute coefficients of sum at most $3$, then multiplies by $w_j$. This follows directly by comparing the powers of two in §7.

On the convex region
$$
       \sup_j |R_j|\le1.5,\quad \sup_j |X_j|\le8,\quad
                         1\le w\le16,                          \tag{6}
$$
the time vector field $f$ satisfies $\|Df\|\le18,\ \|D^2f\|\le20$ in the time norm. Indeed the first row costs at most $1.5\cdot12=18$. For the second row the first derivative costs at most
$$
        \tfrac3{12}[16(\delta+3)+8(\delta+1.5)]<18,
$$
including the variation of the inverse mass. The second derivative costs at most $3[32+2(\delta+3)]/12<20$.

The center orbit will satisfy strict bounds $1.30,7$ in place of $1.5,8$, and $1<w<15.5$ with distance from one exceeding one by the data. Therefore all initial data in the certificate ball reach time one inside (6): their differences from the center are at most $e^{18}\rho$ by Gronwall up to any first exit, precluding exit. The velocity remains bounded since its derivative is bounded in (6).

Writing $\Phi_s$ for the flow, $\|D\Phi_s\|\le e^{18s}$ for $0\le s\le1$. Variation of constants in the second variational equation gives
$$
 \|D^2\Phi_1\|\le\int_0^1 e^{18(1-t)}20 e^{36t}\,dt
                   \le20e^{36},\qquad
              \|D^2\mathcal F\|\le96\cdot20e^{36}.             \tag{7}
$$

\newpage

## 9. An inverse on the outer half-line

Let $S$ act on the tail by $(Su)_j=u_{j+1}$ for $j\ge J$, so $\|S\|\le1/2$ there. To construct a preconditioner only, replace (3) by constant velocities and $R_j'=V_{j+1}-V_j$. Under the initial reflection the tail part of (5) then has derivative
$$
 D_0=
 \begin{pmatrix}
 -(I-S^2)&-(I-S)(I+S^2)\\
 0&-(I-S^2)
 \end{pmatrix}.                                                \tag{8}
$$
For example, the velocity contribution to the first row is $V_{j+3}-V_{j+2}-V_j+V_{j+1}$. No initial core variable is used for the free tail equations.

The diagonal of $D_0^{-1}$ is $-(I-S^2)^{-1}$ of norm at most $4/3$ by its geometric series. The upper right block is
$$
 (I+S)^{-1}(I+S^2)(I-S^2)^{-1}
$$
of norm at most $2\cdot(5/4)\cdot(4/3)=10/3$. Thus the inverse has norm at most $14/3$. This is an exact inverse of the **free** tail block on the full infinite half-line. We will bound the difference from the true derivative.

On the core, work in coordinates multiplied by the initial weights and likewise on the output. Take the $29$ by $29$ derivative block at the center, denoted by $A$. The checker encloses $A$, takes the midpoint of an inverse of its midpoint matrix as a proposed matrix $P$ and checks the product $P A$ with enclosures. It proves
$$
              \|P\|_\infty<110,\qquad
               \|I-P A\|_\infty<10^{-11}.                     \tag{9}
$$
This proves $P$ invertible without assuming an accurate floating-point inverse. Use the block diagonal preconditioner $\mathcal P=\operatorname{diag}(P,D_0^{-1})$.

\newpage

## 10. The two quantities needed at a center

Define
$$
 y=\|\mathcal P\mathcal F(\bar z)\|,\qquad
 z_*=\|I-\mathcal P D\mathcal F(\bar z)\|.
$$
For the core part of $y$ use a direct interval multiplication by $P$. For the tail, let $U$ bound all final $|X_i|$ with $a(i)\ge J$ and $|Y_i|$ with $b(i)\ge J$. The tail residual before applying the inverse is at most $(1+1/4) W U$, hence the tail part of $y$ is at most $6 W U$ by §9.

For $z_*$, the core rows receive a contribution from (9) and from the response to unit tail inputs. To bound the latter it suffices to integrate a single interval column initialized with all core derivatives zero and all weighted tail $X,Y$ entries in $[-1/W,1/W]$. Each particular direction is propagated through the exact same linear variational equation. If $b$ is the resulting interval column after reading the core rows of (5), a core bound is
$$
       \max_i\left(\sum_j |(I-PA)_{ij}|+|(P b)_i|\right).
$$
Absolute values of intervals here and below stand for upper bounds on magnitudes. The last column already allows simultaneous changes in the entire tail. It is not an estimate for changing just one entry.

For the tail rows we use a bound $B$ on the **change** of any velocity variation in the outer region. In detail, for every input direction of norm at most one require
$$
 \sup_{0\le s\le1}\ \sup_{|i|\ge J}
             |\partial Y_i(s)-\partial Y_i(0)|\le B,           \tag{10}
$$
where $\partial$ denotes the derivative at the center in that direction. Initial data variations, including a change of $w$, may all be present at once. This is a bound over the entire time interval, not just its endpoint.

\newpage

## 11. Comparing the true and free derivatives

For each $a(i)\ge J$, both sites entering $X_i'$ have $b$ index at least $J$. Integrating (10), the final variation of $X_i$ differs from the free prediction by at most $1.5 B$. For $Y_i$ in the outer region the corresponding error is at most $B$. Thus in (5), before applying $D_0^{-1}$, the two groups of tail rows deviate from (8) by at most
$$
                     \tfrac54 W(1.5 B),\qquad \tfrac54 W B.
$$
Apply the separate block estimates of §9. The resulting tail contribution to $z_*$ is bounded by
$$
              \tfrac54 W\big(\tfrac43\cdot1.5+\tfrac{10}3\big) B
                             =\tfrac{20}3 W B .                \tag{11}
$$
In particular this accounts for the dependence of the tail on the core. Small final values of the tail at the center would not suffice for this derivative estimate.

The validations below give $y<10^{-35}$ and $z_*<0.52$. For a fixed input file use the map
$$
                        z\longmapsto z-\mathcal P\mathcal F(z).
$$
On the closed ball of §6, (7) and (9) give a Lipschitz bound
$$
           z_*+110\cdot96\cdot20e^{36}\rho<0.53.               \tag{12}
$$
Since $10^{-35}+0.53\rho<\rho$, the map sends the ball into itself. Contraction yields a unique fixed point in the ball and $\mathcal P$ is invertible, so (5) vanishes there. Also $\mathcal P D\mathcal F$ is invertible there by (12), proving the nondegeneracy assertion.

Finally (3) and (5) depend analytically on $\delta$ and the data near these finite orbit segments. The implicit function theorem gives the local branches in §6; the mass enclosures there have strict margins. This is not a uniqueness statement outside the certificate balls.

\newpage

## 12. How to reproduce the enclosures

The script **certify.py** uses python-flint real balls at 210 bits, with NumPy object arrays for indexing and arithmetic on the balls. An input decimal is read into a ball containing the exact rational. Bounds in the tests use upper endpoints and strict comparisons, not the rounded decimal displays. No input matrix inverse is trusted. The midpoint matrix $P$ used as a preconditioner is treated as fixed and tested by (9).

On the orbit from a center we propagate the weighted state from §7 and 30 first variations. For the core columns, perturb one weighted input component at a time by one, with the original reflection on the full lattice. The column for $w$ has zero initial state variation and $\partial w=1$. For all other columns $\partial w=0$. The last column encloses all unit tail directions as in §10. These variations are taken at the center, not throughout the ball; (7) handles the latter passage.

Use $K=19$. At any time the stored rows are:

- $X_i$ for $-K\le i\le K-1$, plus one interval row enclosing all remaining $X_i$ with $a(i)\ge K$;
- $Y_i$ for $-K\le i\le K$, plus one interval row enclosing all remaining $Y_i$ with $b(i)\ge K+1$.

The two extra rows each represent a whole collection of weighted values; the same convention holds separately for every variation. They are initialized to zero for the center and the individual core columns, and to symmetric balls of radius at least $1/W$ for the last column.

The step length is $h=1/16$. For a step starting at $s_0$ write $\tau=(s-s_0)/h\in[0,1]$. Use polynomials in $\tau$ through degree $p=42$ for the state and $q=22$ for the variations. The argument will use their differential defects, not a presumption that a truncated series approximates a solution with a specified accuracy.

\newpage

## 13. Local recurrence for the time polynomials

Use brackets for the polynomial coefficient of a given time degree, without factorials. The coefficients start with the exact values at the beginning of the step, enclosed by the incoming intervals. For $i$ any site, form
$$
 H_i[n]=\delta X_i[n]+2^{-a(i)}\sum_{k=0}^n X_i[k] X_i[n-k].
$$
In the next formulas let
$$
        p_i=2^{b(i)-a(i)},\qquad q_i=2^{b(i)-a(i-1)}.
$$
Both are either one or two and $p_i+q_i\le3$. From (3),
$$
\begin{aligned}
 X_i[n+1]&=\tfrac h{n+1}\big(Y_{i+1}[n]/q_{i+1}-Y_i[n]/p_i\big),\\
 Y_i[n+1]&=\tfrac h{n+1}w_i\big(p_i H_i[n]-q_i H_{i-1}[n]\big).
\end{aligned}                                                   \tag{13}
$$
The first variation has force coefficients
$$
 \partial H_i[n]=\delta\partial X_i[n]+
          2^{1-a(i)}\sum_{k=0}^n X_i[k]\,\partial X_i[n-k].
$$
Use these in the differentiated recurrence and add the contribution from differentiating $w_i$ for odd sites in the $w$ column. There is no derivative of $\delta$ for this fixed-speed calculation.

The arrays **pos** and **neg** are the two factors $p_i,q_i$ for the explicit velocity rows, in order. In taking the backwards difference of the force, the extra $H$ row is used at the left boundary and at the right boundary where the bond index $K$ is needed. The array roll implements this indexing, not periodic boundary conditions. The explicit $X$ rows have both adjacent velocities present.

These formulas cancel the defect of the exact polynomials through degree $p-1$ or $q-1$, respectively. The enclosure of their coefficients follows by induction, using the spatial bounds next.

\newpage

## 14. Propagating the exterior rows

For the omitted bonds, the magnitude of the quadratic coefficient $2^{-a(i)}$ is at most $2^{-K}$. All their coefficient rows, for both states and variations, enclose symmetric input ranges. Multiplying interval products by $2^{-K}$ encloses every smaller nonnegative factor: the product ranges contain zero and one may shrink them toward zero. The same holds in the variation formula with the extra factor two. This produces an interval enclosing $H_i[n]$ or its variation for every omitted bond.

For an omitted velocity $|i|\ge K+1$ both forces come from this exterior set. The magnitude inside the second line of (13), before multiplication by $h/(n+1)$, is bounded by $3w$ times the exterior force magnitude. For a variation use $3w$ times the exterior variation magnitude, and add three times the exterior force magnitude in the inverse-mass column. The use of $w$ rather than one here is justified by $w>1$.

For an omitted bond, the velocity with coefficient of magnitude one in the first line of (13) has index of absolute value at least $K$, and the one with coefficient $1/2$ has absolute index at least $K+1$. Thus use the maximum of the two explicit endpoint velocity magnitudes and the omitted velocity bound, plus one half the omitted velocity bound. Apply this to each column.

These estimates explain the different index ranges in §12. In particular an endpoint velocity may see an omitted bond, and an omitted bond may see an explicit velocity. The initial exterior bound zero for the center is not kept at zero during propagation.

After every step the calculated errors of §§15–16 are added also to the exterior rows. Thus the next step uses the same interpretation of each interval as the previous step, even when a solution no longer has finite support.

\newpage

## 15. The state defect on one step

For $0\le n\le p$ let $r_n,u_n$ bound $\sup_i |X_i[n]|,\sup_i |Y_i[n]|$. They include the exterior rows. For finite lists of nonnegative numbers put
$$
             C_\ell(a,b)=\sum_{i+j\ge\ell}a_i b_j ,
$$
summing over available indices. Outside the list the entries are zero. In particular the code's **over** function includes all pairs with the first index alone at least $\ell$.

Let $P_s$ temporarily denote the state polynomial on a step, including the constant parameter. In the scaled clock $\tau$, the residual $dP_s/d\tau-h f(P_s)$ is bounded in time norm by
$$
        h\{1.5 u_p+48(\delta r_p+C_p(r,r))\}=:e/4.              \tag{14}
$$
Indeed (13) cancels all lower coefficients. The remaining velocity polynomial in the first equation has only its last coefficient left. For the force, sum all quadratic products of total degree at least $p$, together with the last linear coefficient. We use $3\cdot16=48$, dropping the favorable velocity norm divisor of 12. All powers of $\tau$ have magnitude at most one.

The calculation checks at each step that
$$
  \sum_{n=0}^p\sup_i 2^{-a(i)} |X_i[n]| + e<1.30,\qquad
                  \sum_{n=0}^p r_n+e<7.                       \tag{15}
$$
The exact solution from the same initial value differs from the polynomial by at most $\exp(18h)e/4<e$ throughout the step while it stays in (6). This is the integral error inequality with Lipschitz constant $18h$ and zero initial error for the exact coefficients at that start value. By (15) these bounds preclude a first exit. Incoming errors have already been included in the intervals for the constant coefficients.

\newpage

## 16. Variation defects and restarting

For $0\le n\le q$ let $d_n$ bound the supremum of $|\partial X_i[n]|$ over sites and the individual columns of §12, and let $v_q$ be the analogous bound for $|\partial Y_i[q]|$. These are maxima, not sums over the columns. Use a single allowance $e_1$ for each variation, given by
$$
\begin{aligned}
 \frac{e_1}{4h}={}&1.5 v_q+48\big(\delta d_q+2C_q(r,d)\big)\\
 &+3\left(\delta\sum_{i=q}^p r_i+C_q(r,r)\right)
                    +20e\left(1+\sum_{i=0}^q d_i\right).
\end{aligned}                                                   \tag{16}
$$
The first line bounds the remaining variation-polynomial terms after cancellation through order $q-1$. The next parenthesis bounds the additional term with $\partial w=1$. The base polynomial still has coefficients through $p$, so the linear terms from $q$ through $p$ must all be included.

For the last term we must replace $Df$ on the polynomial base by $Df$ on the exact orbit. The difference acts only through the $X,w$ components of the variation, since the dependence on $Y$ in the field is linear with constant coefficients. By §8 and (14) this costs at most $20e(1+\sum d_i)$ in time norm. Gronwall with $\exp(18h)<4$ now proves the error bound $e_1$ for each individual variation throughout the step.

The endpoint intervals are the polynomial sums at one enlarged by symmetric balls of radii $e$ for the state $X$, $12e$ for $Y$, $e_1$ for each $\partial X$ and $12e_1$ for each $\partial Y$. The inverse mass and its variations are constant. Induction through 16 steps encloses the exact time-one output and the derivative in all the directions used in §10.

\newpage

## 17. Obtaining the norm checks from the arrays

For a step let $b_n$ for $1\le n\le q$ be the largest, over velocity rows $|i|\ge J$ including the exterior row, of the sum of the 30 absolute variation bounds at degree $n$ in that row. The script computes
$$
                B=\sum_{\text{steps}}\left(
                     \sum_{n=1}^q b_n+12\cdot30\, e_1\right).
$$
The constant coefficients are excluded because we are bounding changes from each step's start. On the unit input ball every core coefficient has magnitude at most one and the entire tail is enclosed by the last column. Thus summing the magnitudes gives an upper bound for every direction, for all intermediate times. Summing over steps proves (10).

In the output's core weight coordinates, the rows of (5) in terms of final arrays are
$$
 \tfrac14 X_{j+2}-X_{-1-j},\qquad
 \tfrac14 Y_{j+2}-Y_{-j},\qquad
 \tfrac12 X_1-X_0.
$$
Here the last expression is used only once. In the program the actual site index zero has array index $K$. The column for the center produces the core residual. All the columns except that one and the last supply the matrix enclosure, and the last gives the interval column in §10.

The tests are strict. Even the small computed residual alone would be inadequate if the finite block failed its inverse check or if the tail estimate (11) exceeded the allowed bound. For each of the three files the following inequalities are verified in addition to (9), (12) and (15):
$$
 \max_i |(P b)_i|<0.36,\quad B<0.0195,\quad
               y<10^{-35},\qquad z_*<0.52 .                   \tag{17}
$$
The $B$ test is consistent with this scale since $(20/3)W\cdot0.0195=0.52$. This completes the description of the proof algorithm.

\newpage

## 18. Certificate results

Run the following in the supplied directory with Python assertions enabled, NumPy and python-flint. See the README for versions.

~~~sh
python3 -I certify.py
~~~

The following values summarize the enclosure run. Each numeric entry in the two tables rounds an upper bound **up**. The exact tests use the balls before display rounding.

$$
\begin{array}{c|rrr}
\text{file label}&\|P\|_\infty&\|I-PA\|_\infty&\max |P b|\\ \hline
 3&25.00&6.0\cdot10^{-21}&0.346\\
 8&61.25&1.7\cdot10^{-18}&0.349\\
14&103.55&3.0\cdot10^{-16}&0.353
\end{array}
$$
$$
\begin{array}{c|rrr}
\text{file label}&B& y& z_*\\ \hline
 3&0.003881&1.66\cdot10^{-48}&0.346\\
 8&0.010822&1.85\cdot10^{-44}&0.349\\
14&0.019013&2.54\cdot10^{-42}&0.508
\end{array}
$$
Inverting each mass parameter interval and checking the central strain gives the enclosures and nontriviality asserted in §6. Together with §§4–17 this proves the theorem subject to the stated validated computations.

The script **negative.py** perturbs the last entry, the initial $R_0$ and the initial $V_0$ of case 8 separately by $10^{-20}$. Each altered file fails the required residual test. This failure means the specified small ball is not certified by this test; it does not exclude a wave farther away.

In particular the verifier does not demand a supplied match of rounded inverse masses to rounded wave speeds. The speed is exact and the mass parameter is an unknown solved simultaneously with the infinite initial data.

\newpage

## 19. A frequency-domain check independent of reflection

Use any exponentially localized traveling strain pair in the scaled variables of §3. For a quantity $A$ translating with period two define
$$
 \widehat A_i(k)=\int_0^2\sum_{j\bmod 2=i}
                        e^{-ik(j-s)}A_j(s)\,ds,\quad i=0,1 .
$$
This equals the Fourier transform of the corresponding traveling profile: the intervals $[j-2,j]$ tile the line at each parity. Boundary terms cancel in time by (4). Write $U=\widehat{R^2}$ for the transform of the squared strain, not the square of the transform.

Differentiating the first equation of (3) and transforming the second differences gives
$$
 k^2\widehat R=M(k)(\delta\widehat R+U),\qquad
 M(k)=
 \begin{pmatrix}
 1+w&-H\\ -\overline H&1+w
 \end{pmatrix},\quad H=w e^{ik}+e^{-ik}.                       \tag{18}
$$
For example the force on the next bond after an even bond carries the factor $w e^{ik}$. The eigenvalues are $\lambda_\pm=1+w\pm|H|$. At every positive solution of
$$
                            k^2=\delta\lambda_+(k)
$$
one must have
$$
                         U_0-(H/|H|)U_1=0.                     \tag{19}
$$
Indeed $(1,-H/|H|)$ is a left eigenvector for the upper branch and $|H|>0$ since $w>1$. At least one positive solution exists by continuity. For the parameters tested here it lies in $(0,1)$ and is unique there, since $|H|^2=(1+w)^2-4w\sin^2 k$ decreases on that interval and $\delta\,2(1+w)<1$.

Condition (19) is a necessary exact cancellation. By itself, it does not produce the nonlinear profile whose squared transform it tests.

\newpage

## 20. A jump in displacement is necessary

Use the lower eigenvalue of (18). Its expansion is
$$
 \lambda_-(k)=c_s^2 k^2+O(k^4),\qquad
 c_s^2=\frac{2w}{1+w}=\frac{2}{1+m}.
$$
This also gives the sound speed by the unscaled linear dispersion relation $\omega^2=\lambda_-(k)$. Multiply (18) by $(1,H/|H|)$ on the left, divide by $k^2$ and pass to the limit at zero. The transforms are continuous by localization. Thus
$$
 (1-\delta c_s^2)\int_0^2\sum_j R_j(s)\,ds
       = c_s^2\int_0^2\sum_j R_j(s)^2\,ds .                     \tag{20}
$$
In particular at supersonic speeds the sum of the strains, which is constant in time, is strictly positive for a nontrivial solution. There was no need to assume that each bond strain has one sign. By telescoping, the displacement at the right end minus that at the left end, if both limits exist, equals $c^2\sum_jR_j$. The two limits in the displacement construction in §5 therefore differ.

This is why the question asks for localization in relative displacement. Requiring a pulse in position tending to the same constant at both ends would exclude all these solutions, as well as any proposed nonzero sequence of solutions in §2 with that additional requirement.

For an independent numerical test, using (19) and (20) together checks contributions at two different frequency scales. A calculation that checks total energy and momentum alone need not detect a traveling-wave mismatch. Those two quantities are conserved by the chain even for data that do not translate. The next section compares these tests on the same data.

\newpage

## 21. Independent numerical comparisons

**audit.py** uses 96 sites with periodic boundary conditions, without exponential weights. It evolves (3) for two units of $s$ with a high-order Runge–Kutta method and evaluates (19)–(20) by 112-point Gauss–Legendre integration in time. The following are approximate errors: the maximum site error in (4) evaluated at $s=0$, the magnitude of the optical residual (19), and the absolute error in (20).

$$
\begin{array}{c|rrr}
 &\text{shift}&\text{optical}&\text{area}\\ \hline
3&6.01\cdot10^{-14}&6.99\cdot10^{-14}&1.77\cdot10^{-14}\\
8&5.51\cdot10^{-13}&8.23\cdot10^{-14}&3.34\cdot10^{-15}\\
14&9.90\cdot10^{-14}&8.56\cdot10^{-15}&2.15\cdot10^{-15}
\end{array}
$$
Increasing $w$ by $0.001$ while keeping the initial data fixed gave shift errors above $2\cdot10^{-5}$ and optical residuals above $7\cdot10^{-7}$ in all three cases. Sampled variations of the energy and mass-weighted momentum remained below $3\cdot10^{-13}$ in all six simulations. A smaller test change of $0.0001$ gave only about $7.8\cdot10^{-8}$ for the third optical residual; the larger perturbation makes the distinction more visible.

**variation.py** also checks the core block $A$ by a complex-step calculation: perturb each weighted core input separately by $10^{-7}i$ and divide the imaginary part of the output by $10^{-7}$. It uses an 82-site periodic chain with ordinary strain and velocity variables. The largest absolute row sum of the difference from the midpoint of $A$ was below $3\cdot10^{-13}$ for each case.

None of these floating-point comparisons enters the existence proof. In particular no finite periodic box is assumed to have the same traveling waves as the infinite system.

\newpage

## 22. What is and is not known here

This formulation takes the mass-dimer accumulation question of [1–3] with the quadratic spring force and a specified order of quantifiers. We require one common speed above the limiting acoustic speed, not a sequence of speeds selected separately for individual pulses. We found no proof settling this formulation in the work reviewed.

In [1] a construction with nonvanishing ripples does not give nonexistence of other, strictly localized solutions. See especially the paragraph after the main results on p. 11 and the explicit discussion on p. 68. In [2] the destructive interference calculation gives a formal prediction. In [3] solitary branches are traced numerically, and mass varies with speed along a branch. The small-mass theorem of [4] allows high-frequency periodic terms smaller than every power of the mass ratio. None of these conclusions substitutes for an exact zero. The more recent generalized construction [5] also allows periodic behavior at infinity.

Our three certificates concern high speed. They give no uniform inverse estimate as $m\downarrow0$; indeed (6) is restricted to $w\le16$. Increasing $w$ changes both the variational growth bound and the tail comparison to free flight. A solution by further validated continuation would need a theorem spanning infinitely many mass intervals, with one speed working throughout. A negative result must cover nonsymmetric waves too. The reflection constraint (5) is only used in the positive construction.

[PC-91093](https://github.com/OpenRSI-Foundation/physics-commons/issues/9617) concerns the Toda force with masses approaching equality and a simultaneous long-wave limit. Here the mass ratio tends to zero at fixed speed.

The related [Physics Commons PC-844](https://openrsi.foundation/openrsi-physics/commons/p/PC-000844/) uses uncompressed Hertz contacts, with a different force and an amplitude scaling that removes the wave speed. Its [one-ratio certificate proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/731) does not settle this problem. Here the linear term persists in the scaled equations, no contact opening rule is imposed and a single mass ratio would not suffice.

\newpage

## 23. References and pointers

1. T. E. Faver and H. J. Hupkes, [Mass and spring dimer Fermi–Pasta–Ulam–Tsingou nanopterons with exponentially small, nonvanishing ripples](https://arxiv.org/abs/2207.05121v1), in particular (1.1.4)–(1.1.6), (1.2.4), §1.4 Question 1, §5 item 2 and Appendix E. Their parameter $w$ is the reciprocal mass under the indicated parity exchange.

2. C. J. Lustri, [Nanoptera and Stokes Curves in the 2-Periodic Fermi-Pasta-Ulam-Tsingou Equation](https://arxiv.org/abs/1905.07092v2), (1)–(2), §6, (58), and the qualification about formal asymptotics on p. 20. The small parameter used for the mass contrast in that work is not our $\delta$.

3. T. E. Faver and H. J. Hupkes, [Micropterons, Nanopterons and Solitary Wave Solutions to the Diatomic Fermi–Pasta–Ulam–Tsingou Problem](https://arxiv.org/abs/2010.02107v1), §§1.3.4, 1.5 and 4.4. A published [erratum](https://doi.org/10.1016/j.padiff.2022.100479) is indexed. We checked its bibliographic record but could not retrieve the correction text. We cite the preprint as historical context only; the question is also explicit in [1]. We use no numerical data, conclusions or formulas from [3] in the certificate.

4. A. Hoffman and J. D. Wright, [Nanopteron solutions of diatomic Fermi–Pasta–Ulam–Tsingou lattices with small mass-ratio](https://arxiv.org/abs/1703.00026), Theorem 1.2 and Remark 3.2. The theorem uses fixed speeds just above $\sqrt2$.

5. S. Deng and S.-M. Sun, [Existence of generalized solitary waves for a diatomic Fermi–Pasta–Ulam–Tsingou lattice](https://arxiv.org/abs/2408.02017), abstract and introduction. This concerns generalized waves with ripples, rather than an accumulation theorem for their exact absence.

