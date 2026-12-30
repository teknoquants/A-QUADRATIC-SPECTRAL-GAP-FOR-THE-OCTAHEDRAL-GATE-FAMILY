# A Quadratic Spectral Gap for the Octahedral Gate Family up to Super-Polynomially Large Spin

*Low spins, resonance and commutator amplification in SU(2)*

Roger Cooperman (ORCID 0009-0009-5011-2135) and A.E. Petrunina V.V. (ORCID 0009-0002-4595-736X)

**XISOSIS · Institutional research paper**

**Version 1.4.1 · 30 December 2026**

**GitHub:** <https://github.com/teknoquants/A-QUADRATIC-SPECTRAL-GAP-FOR-THE-OCTAHEDRAL-GATE-FAMILY>  
**DOI:** <https://doi.org/10.5281/zenodo.25795907>  
**alphaXiv:** <https://www.alphaxiv.org/abs/2612.octahedral-gate-spectral-gap>  
**License:** MIT (see LICENSE)

## Abstract

Let $\Gamma=2O\subset SU(2)$ be the binary octahedral group, which is the single-qubit Clifford group up to phases, and adjoin a rotation of angle $\theta$ about a cube axis and its inverse. We obtain explicit lower bounds for the spectral gap $\delta_j(\theta)$ on spin $j$, uniformly in real angles in the stated ranges. A refined commutator descent gives word length cubic in the logarithmic representation scale. Consequently a quadratic lower bound holds up to $J_\theta=(1/\theta)^{\theta^{-1/3}}$, and a linear lower bound holds from $\pi/\theta$ up to $K_\theta=(1/\theta)^{\theta^{-1/6}}$. Both cutoffs grow faster than every power of $1/\theta$. For sufficiently small angles, spin 4 is the unique minimizer up to $H_\theta=(1/\theta)^{0.1\theta^{-1/3}}$, and exact radical formulas at spins 4 and 6 give strict separation between them. Coherent states give resonant upper bounds of linear order, including at every fixed positive resonance index. A separate $k$-fold commutator estimate holds for every integer $k\ge2$ and yields explicit polynomial-range bounds of order $\theta^{2/k}$ on successive spin bands. Cubic descent and balanced fixed-order amplification extend the estimates to super-polynomial ranges. The global uniform quadratic gap remains conjectural.

## 1. Notation and main results

Let $\Gamma=2O$, $|\Gamma|=48$, $O=\Gamma/\{\pm1\}\cong S_4$, and

$$g_\theta=e^{-i\theta\sigma_x/2},\quad S_\theta=\Gamma\sqcup\{g_\theta,g_\theta^{-1}\},\quad 0<\theta<\pi/2.$$

Write $\pi_j$ for the spin-$j$ irreducible representation, $j\in\frac12\mathbb Z_{\ge1}$, $\dim V_j=2j+1$, and $J_m=m_xJ_x+m_yJ_y+m_zJ_z$ for unit $m$. The Casimir is $\sum_aJ_a^2=j(j+1)I$. Put

$$P_j=\frac1{48}\sum_{\gamma\in\Gamma}\pi_j(\gamma),\quad T_{\theta,j}=\frac{24}{25}P_j+\frac1{25}\cos(\theta J_x),$$
$$\delta_j=1-\|T_{\theta,j}\|,\quad \gamma(S_\theta)=\inf_{j\ge1/2}\delta_j,$$
$$\eta_j=\min_{v\in V_j^\Gamma,\|v\|=1}\|\pi_j(g_\theta)v-v\|,\quad \mathcal J=\{j\in\mathbb Z_{\ge4}:V_j^\Gamma\ne0\}.$$

For $0<\theta\le1/3$, define $B_\theta=\theta^{-1}$, $\Lambda=\log j/\log B_\theta$ and

$$J_\theta=B_\theta^{\theta^{-1/3}},\quad K_\theta=B_\theta^{\theta^{-1/6}},\quad H_\theta=B_\theta^{0.1\theta^{-1/3}}.$$

Use $\angle h\in[0,\pi]$ for the principal SO(3) rotation angle and $[a,b]=aba^{-1}b^{-1}$.

### Theorem 1.1 (displacement)

For $j\in\mathcal J$ and $0<\theta\le1/3$:

(i) If $j\le3/\theta^2$, then $\eta_j\ge0.073\theta\sqrt j$.
(ii) If $j>\pi/\theta$, then $\eta_j\ge0.3/(6\Lambda^3+2\theta^{-1})$.
(iii) If $\pi/\theta<j\le J_\theta$, then $\eta_j\ge3\theta/80$.
(iv) If $j>3/\theta^2$, then $\eta_j\ge0.1/(12\Lambda^3+6\theta^{-1/2})$.
(v) If $\pi/\theta<j\le K_\theta$, then $\eta_j\ge\sqrt\theta/180$.

### Theorem 1.2 (spectral gap)

For invariant spins, the following bounds hold:

(i) For $0<\theta<\pi/2$ and $j\theta\le\pi$, $\delta_j\ge4j(j+1)\theta^2/(175\pi^2)$.
(ii) For $0<\theta\le1/3$ and $j\le3/\theta^2$, $\delta_j\ge (3/175)(0.073)^2j\theta^2$.
(iii) For $0<\theta\le1/3$ and $\pi/\theta<j\le J_\theta$, $\delta_j\ge27\theta^2/1120000$.
(iv) For $0<\theta\le1/3$ and $\pi/\theta<j\le K_\theta$, $\delta_j\ge\theta/1890000$.
(v) For $0<\theta\le10^{-6}$ (in particular, for sufficiently small positive $\theta$), the minimum over all nonzero spins $j\le H_\theta$ is uniquely attained at $j=4$. With $c=\cos(4\theta)$,

$$\delta_4=\frac{25-c-\sqrt{(5-c)^2+560}}{50}=\frac2{15}\theta^2-\frac{11}{54}\theta^4+\frac{4019}{24300}\theta^6+O(\theta^8).$$

(vi) For each fixed integer $q\ge1$, choose $j_{q,\theta}$ nearest to $2\pi q/\theta$ in $4\mathbb Z$. For sufficiently small $\theta$, this is an invariant spin and

$$\delta_{j_{q,\theta}}\le\frac{q\pi}{75}\theta+O_q(\theta^2),\qquad \delta_{j_{q,\theta}}=\Theta_q(\theta).$$

The exact spin-4 formula holds throughout $0<\theta<\pi/2$. In the same range, writing $x=1-\cos(4\theta)$, one has

$$\delta_6=\frac{24+x-\sqrt{(24+x)^2-84x}}{50}>\delta_4.$$

All cutoffs grow super-polynomially because $\log B_\theta=\log(1/\theta)$. The resonance asymptotics do not assert explicit remainder thresholds.

### Theorem 1.3 (polynomial-range hierarchy)

For every integer $k\ge2$, $0<\theta\le1/3$, and $j\in\mathcal J$ with $4\le j\le\theta^{-k}$, define

$$c_k=\frac{0.367(3/8)^{k-1}}{3\cdot2^{k-1}-2},\qquad d_k=\frac3{175}c_k^2.$$

Then

$$\eta_j\ge c_k\theta j^{1/k},\qquad \delta_j\ge d_k\theta^2j^{2/k}.$$

In particular, on $\theta^{-(k-1)}\le j\le\theta^{-k}$, one has $\delta_j\ge d_k\theta^{2/k}$. There is no upper restriction on $k$; the constants depend on $k$. These bounds complement rather than replace Theorems 1.1 and 1.2 and the fixed-order amplification in Section 5.5.

## 2. The averaging operator

### Lemma 2.1

$T=T^*$, $-I/25\le T\le I$. If $P_j=0$, then $\delta_j\ge24/25$. Half-integer noninteger spins and spins 1, 2, 3 have no invariants; $\dim V_4^\Gamma=1$.

**Proof.** The average over the finite group is the orthogonal projection onto invariants. The cosine has spectrum in $[-1,1]$. If $P=0$, its scaled norm is at most $1/25$. The central element $-1$ acts as $(-1)^{2j}$, excluding noninteger spins. For integer spins the rotation character is $\chi_j(\alpha)=1+2\sum_{m=1}^j\cos(m\alpha)$, so

$$\sum_{j\ge0}\chi_j(\alpha)t^j=\frac{1+t}{1-2t\cos\alpha+t^2}.$$

The octahedral rotations have multiplicities 1, 6, 9, 8 at angles $0,\pi/2,\pi,2\pi/3$. Thus

$$\sum_{j\ge0}\dim V_j^\Gamma t^j=\frac1{24}\left(\frac{1+t}{(1-t)^2}+\frac{6(1+t)}{1+t^2}+\frac9{1+t}+\frac{8(1+t)}{1+t+t^2}\right).$$

Combining fractions gives numerator $1-t^3+t^6$ over $(1-t^4)(1-t^3)$; multiplying by $1+t^3$ gives $(1+t^9)/((1-t^4)(1-t^6))$. Its initial terms are $1+t^4+t^6+t^8+t^9+\cdots$. In particular, spin 6 also has exactly one invariant, and spins 5 and 7 have none. This proves the claims. $\square$

### Lemma 2.2 (isotropy)

For invariant $v$ and unit $m$, $\|J_mv\|^2=j(j+1)\|v\|^2/3$.

**Proof.** The quadratic form $m\mapsto\|J_mv\|^2$ is invariant under $O$ by covariance of angular momentum. Its real symmetric matrix is scalar: coordinate half-turns eliminate off-diagonal entries and quarter-turns equate diagonal entries. The trace is $j(j+1)\|v\|^2$. $\square$

### Lemma 2.3 (comparison)

For $j\in\mathcal J$,

$$\frac3{175}\eta_j^2\le\delta_j\le\frac1{50}\eta_j^2.$$

**Proof.** Testing a minimizing invariant vector gives the upper bound. The top eigenvalue is at least $23/25$ and dominates the negative spectrum. Let $u=p+q$ be a normalized top eigenvector, $p=Pu$, $q=(I-P)u$, and $U=\pi_j(g_\theta)$. Then

$$\delta=\frac{24}{25}\|q\|^2+\frac1{50}\|(U-I)u\|^2.$$

By triangle inequality and weighted Cauchy–Schwarz,

$$\eta\|p\|\le\|(U-I)u\|+2\|q\|\le\sqrt{50+100/24}\sqrt\delta.$$

Since $\|p\|^2\ge1-25\delta/24$ and $\eta\le2$,

$$\eta^2\le(325/6+(25/24)\eta^2)\delta\le(175/3)\delta.$$

This proves the lower bound. $\square$

## 3. Low spins

### Proposition 3.1 (Theorem 1.2(i))

If $j\in\mathcal J$ and $j\theta\le\pi$, spectral decomposition of $J_x$ and $2(1-\cos x)\ge4x^2/\pi^2$ for $|x|\le\pi$ give, for every invariant unit vector,

$$\|(U-I)v\|^2\ge\frac4{\pi^2}\theta^2\|J_xv\|^2=\frac4{3\pi^2}j(j+1)\theta^2.$$

Apply Lemma 2.3. The coefficient is $4/(175\pi^2)\approx0.00231591$. $\square$

## 4. Three tools

### Lemma 4.1

For $j\in\mathcal J$, invariant unit $v$ and $0<j\angle h\le\pi$,

$$\|\pi_j(h)v-v\|\ge\frac2{\pi\sqrt3}j\angle h.$$

**Proof.** Integer spins ignore the sign of the SU(2) lift. Decompose $v$ into eigenspaces of $J_m$, where $m$ is the rotation axis. With $\varphi=\angle h$,

$$\|\pi_j(h)v-v\|^2=\sum_\mu2(1-\cos(\mu\varphi))\|v_\mu\|^2\ge\frac4{\pi^2}\varphi^2\|J_mv\|^2\ge\frac4{3\pi^2}j^2\varphi^2.$$

### Lemma 4.2

For $j\in\mathcal J$, let $\mathcal G=\{\gamma g_\theta^{\pm1}\gamma^{-1}:\gamma\in\Gamma\}$. If $w$ has a word of length $L$ in $\mathcal G$ and $0<j\angle w\le\pi$, then $\eta_j\ge0.367j\angle w/L$.

**Proof.** For a minimizing invariant unit vector, every letter displaces it by exactly $\eta_j$ (unitarity also gives equality for inverses). Telescope the product, using unitarity of prefixes, to bound its displacement by $L\eta_j$. Apply Lemma 4.1 and $2/(\pi\sqrt3)>0.367$. $\square$

### Lemma 4.3 (sharp upper commutator coefficient)

(i) For rotations $a,b$ of principal angles $\alpha,\beta\in(0,1]$ with axes making angle $\psi$,

$$\sin(\angle[a,b]/4)=\sin(\alpha/2)\sin(\beta/2)\sin\psi,\qquad \angle[a,b]\le\alpha\beta.$$

(ii) There is $\gamma\in\Gamma$ such that $0.75\alpha\beta\le\angle[a,\gamma b\gamma^{-1}]\le\alpha\beta$. For perpendicular axes the lower constant can be replaced by $0.919$.

**Proof.** Choose positive-trace lifts and set $s=\sin(\alpha/2)$, $t=\sin(\beta/2)$. Quaternion multiplication (or the trace identity $\operatorname{tr}[a,b]=X^2+Y^2+Z^2-XYZ-2$, with $X=\operatorname{tr}a$, $Y=\operatorname{tr}b$, $Z=\operatorname{tr}ab$) gives trace $2-4s^2t^2\sin^2\psi$. It is positive since $st\le\alpha\beta/4\le1/4$. The scalar part is therefore the positive cosine of half the principal angle, giving the displayed sine formula.

To prove the exact upper coefficient, use concavity of sine on $[0,\pi/2]$. Since $0<\alpha/2\le1/2$ and $0<\beta/2\le1/2$,

$$\sin(\angle[a,b]/4)\le\frac\alpha2\sin(\beta/2)\le\sin(\alpha\beta/4).$$

Both angle arguments lie in $[0,\pi/2]$, where sine is strictly increasing. Thus $\angle[a,b]\le\alpha\beta$ for every pair of axes, including parallel axes. For perpendicular axes and both angles tending to zero the ratio tends to 1, so the upper coefficient cannot be decreased uniformly.

The average of $(m\cdot\gamma m')^2$ over $O$ is $1/3$ by the same quadratic-form symmetry as Lemma 2.2. Some conjugate therefore has $\sin\psi\ge\sqrt{2/3}$. On $[0,1/2]$, $\sin x/x$ is decreasing (with its limiting value at zero); the alternating Taylor bound at $1/2$ gives $\sin(1/2)/(1/2)\ge1-1/24+1/1920-1/322560=0.958851\ldots>0.9588$. Also $\arcsin y\ge y$ for $0\le y\le1/4$. Hence

$$\angle[a,\gamma b\gamma^{-1}]\ge 0.9588^2\sqrt{2/3}\,\alpha\beta>0.75\alpha\beta,$$

because $0.9588^2=0.91929744$ and $0.91929744\sqrt{2/3}=0.750603\ldots$. For perpendicular axes, use $\sin\psi=1$ and $0.91929744>0.919$. $\square$

## 5. Displacement estimates

### 5.1. One commutator

For $j\in\mathcal J$, $0<\theta\le1/3$ and $j\le3/\theta^2$, take $n=\lfloor\sqrt3/(\theta\sqrt j)\rfloor$. Then $n\ge1$, $n\ge\sqrt3/(2\theta\sqrt j)$ and $n\theta\le\sqrt{3/j}<1$. Let $w=[g_x^n,g_y^n]$, where $g_y$ is an octahedral conjugate of $g_x=g_\theta$ about the perpendicular axis. Its length is $4n$, and

$$0.919n^2\theta^2\le\angle w\le n^2\theta^2\le3/j<\pi/j.$$

Lemma 4.2 gives $\eta_j\ge(0.367)(0.919)jn\theta^2/4\ge0.073\theta\sqrt j$, since $0.367\cdot0.919\sqrt3/8>0.073$. This proves Theorem 1.1(i).

### 5.2. Refined angle-targeting descent

For a target $0<s<\theta\le1/3$, define $h_0=g_\theta$, $h_{t+1}=[h_t,\gamma_th_t\gamma_t^{-1}]$ with Lemma 4.3 conjugates. Write $\varphi_t=\angle h_t$. Then

$$0.75\varphi_t^2\le\varphi_{t+1}\le\varphi_t^2,\qquad L(h_t)\le4^t.$$

All angles are positive and decrease to zero; $\varphi_t\le\theta^{2^t}$. Let $T=\max\{t:\varphi_t\ge s\}$. Then $2^T\le\log(1/s)/\log B_\theta$. In applications below $s\ge1/j$, so $2^T\le\Lambda$.

Start with $w=h_T$. For $t=T-1,\ldots,0$, replace $w$ by $[w,\gamma h_t\gamma^{-1}]$ while $0.75\angle w\,\varphi_t\ge s$. Every replacement preserves $\angle w\ge s$ and decreases the angle by a factor at most $\theta\le1/3$, so each while-loop terminates. At entry to stage $t$, with $a=\angle w$, we have $0.75a\varphi_{t+1}<s$: initially this follows from $\varphi_{T+1}<s$, and subsequently from the preceding failed condition.

**Improved counting.** If two replacements occur at one stage, the resulting angle $a''$ satisfies

$$a''\le a\varphi_t^2\le\frac1{0.75}a\varphi_{t+1}<\frac1{0.75^2}s=\frac{16}{9}s.$$

For every subsequent stage $u\le t$, $0.75a''\varphi_u\le0.75(16/9)s/3=4s/9<s$. Thus there is no third replacement at that stage and no later replacement. At most one stage has two replacements, and the total $N\le T+1$.

**Improved length.** For $T\ge1$, each replacement doubles the current length and adds at most $2\cdot4^{T-1}=4^T/2$. Therefore

$$L(w)\le2^N4^T+\tfrac12 4^T(2^N-1)\le3\cdot8^T\le3\Lambda^3.$$

For $T=0$, $L(w)=1\le3\cdot8^0$, and $0.75\theta^2<s$ follows from the stopping rule. In all cases the output satisfies

$$s\le a=\angle w\le\theta,\qquad0.75a\theta<s.$$

This establishes termination and the cubic length bound without increasing the original prefactor.

### 5.3. Single final adjustment

For $j\in\mathcal J$, $0<\theta\le1/3$ and $j>\pi/\theta$, set $s=2.3/j<\theta$; also $s\ge1/j$. Apply the descent and let $n=\max(1,\lfloor s/(a\theta)\rfloor)\le1/\theta$. Set $w_*=[w,\gamma g_\theta^n\gamma^{-1}]$. All input angles are at most 1. If the floor is positive, it is at least half its argument, giving

$$\frac{0.75}{2}s\le\angle w_*\le s.$$

Otherwise $n=1$, and $s<a\theta$, $0.75a\theta<s$ give

$$0.75s\le\angle w_*\le\frac1{0.75}s.$$

Hence $0.8625\le j\angle w_*\le 46/15<\pi$, and $L(w_*)\le6\Lambda^3+2/\theta$. Lemma 4.2 and $0.367\cdot0.8625=0.3165375>0.3$ prove Theorem 1.1(ii). If $j\le J_\theta$, then $\Lambda^3\le\theta^{-1}$, giving $\eta_j\ge0.3\theta/8=3\theta/80$, proving (iii).

### 5.4. Two balanced final adjustments

For $j\in\mathcal J$, $0<\theta\le1/3$ and $j>3/\theta^2$, take $\tau=2.2/j$, $s=\tau/\theta<\theta$; also $s\ge1/j$. The descent yields $\rho=\tau/a\in(0.75\theta^2,\theta]$. Put $n=\max(1,\lfloor\sqrt\rho/\theta\rfloor)\le\theta^{-1/2}$. Apply two successive commutators with conjugates of $g_\theta^n$, calling the results $w_1,w_2$. Since $n\theta\le\sqrt\theta$ and $\sqrt\theta<1$, all intermediate angles decrease and remain within Lemma 4.3. Then

$$(0.75n\theta)^2a\le\angle w_2\le(n\theta)^2a.$$

If the floor is positive, the resulting angle is between $(3/8)^2\tau$ and $\tau$. Otherwise it is between $(0.75)^2\tau$ and $(1/0.75)\tau$. Consequently $0.309375\le j\angle w_2\le44/15<\pi$ and $L(w_2)\le4L(w)+6n\le12\Lambda^3+6\theta^{-1/2}$. Lemma 4.2 proves (iv), using $0.367\cdot0.309375=0.113540625>0.1$.

If $\pi/\theta<j\le K_\theta$ and $j\le3/\theta^2$, part (i) gives $\eta_j\ge0.073\sqrt\pi\sqrt\theta>\sqrt\theta/180$. Otherwise $\Lambda^3\le\theta^{-1/2}$ and part (iv) gives $\eta_j\ge0.1\sqrt\theta/18=\sqrt\theta/180$. This proves (v). Empty ranges require no assertion.

### 5.5. Fixed-order amplification

For every integer $r\ge1$, $0<\theta\le1/3$, and $j\in\mathcal J$ with $j>3\theta^{-r}$, put $A_r=0.367(3/8)^r$. Then

$$\eta_j\ge\frac{A_r}{3\cdot2^r\Lambda^3+2(2^r-1)\theta^{-1/r}}.$$

**Proof.** Let $\tau=1/j$, $s=\tau/\theta^{r-1}<\theta/3$. Since $s\ge1/j$ (including equality for $r=1$), the descent applies with the same $\Lambda$. Its output gives $\rho=\tau/a\in(0.75\theta^r,\theta^{r-1}]$. Choose $n=\max(1,\lfloor\rho^{1/r}/\theta\rfloor)\le\theta^{-1/r}$; the inequality follows from the upper bound on $\rho$ and $\theta^{-1/r}\ge1$. Form $r$ successive commutators with octahedral conjugates of $g_\theta^n$. The power angle is $n\theta\le\theta^{1-1/r}\le1$, and the current angle starts at $a\le\theta$ and remains positive and non-increasing. Even when $r=1$, the angle bound includes the endpoint 1. The final angle $b$ obeys

$$a(0.75n\theta)^r\le b\le a(n\theta)^r.$$

For positive floor, $(3/8)^r\tau\le b\le\tau$. For zero floor, $\rho<\theta^r$, so $(0.75)^r\tau<b<\tau/0.75$ using also $\rho>0.75\theta^r$. Thus $0<(3/8)^r\le jb\le4/3<\pi$. The length recurrence $L_{i+1}\le2L_i+2n$ gives $L_r\le2^rL(w)+2(2^r-1)n$. Lemma 4.2 proves the estimate. $\square$

In particular, for $3\theta^{-r}<j\le B_\theta^{\theta^{-1/(3r)}}$,

$$\delta_j\ge E_r\theta^{2/r},\qquad E_r=\frac3{175}\left(\frac{A_r}{3\cdot2^r+2(2^r-1)}\right)^2>0.$$

No uniformity in $r$ is claimed. Empty ranges are vacuous.

### 5.6. Proof of Theorem 1.3: $k$-fold commutators

Fix any integer $k\ge2$. Set

$$u=j^{-1/k}/\theta,\qquad n=\lfloor u\rfloor,\qquad b=n\theta.$$

The upper spin bound implies $u\ge1$ and thus $n\ge1$. For every real $u\ge1$, $\lfloor u\rfloor\ge u/2$: for $1\le u<2$ this follows from $\lfloor u\rfloor=1$, and for $u\ge2$ from $\lfloor u\rfloor>u-1\ge u/2$ (with the integer case immediate). Consequently

$$\frac12j^{-1/k}\le b\le j^{-1/k}<1.$$

Here $b$ is the principal rotation angle of $g_\theta^n$ because $0<b<1<\pi$. Define $w_1=g_\theta^n$ and, for $1\le i<k$, use Lemma 4.3(ii) to choose $\gamma_i$ and put $w_{i+1}=[w_i,\gamma_i g_\theta^n\gamma_i^{-1}]$. Induction from $\angle w_1=b$ gives

$$0< (3/4)^{i-1}b^i\le\angle w_i\le b^i\le b<1\qquad(1\le i\le k).$$

All inputs to the lemma are therefore in $(0,1]$, including in the case $n=1$. The upper coefficient 1 is essential to this argument, which places no upper limit on $k$. The iteration is finite and involves exactly $k-1$ commutators. Count letters in $\mathcal G$, not separate occurrences of the conjugating elements of $\Gamma$. Starting with $L_1=n$, the displayed words have unreduced lengths $L_{i+1}=2L_i+2n$, because conjugates of powers use $n$ letters and inverse words have the same length. Solving,

$$L_i=(3\cdot2^{i-1}-2)n.$$

Any cancellations only shorten the words. Since $0<j\angle w_k\le jb^k\le1<\pi$, Lemma 4.2 applies and yields

$$\begin{aligned}
\eta_j &\ge\frac{0.367j(3/4)^{k-1}(n\theta)^k}{(3\cdot2^{k-1}-2)n}\\
&=\frac{0.367(3/4)^{k-1}}{3\cdot2^{k-1}-2}\,j\theta(n\theta)^{k-1}\\
&\ge\frac{0.367(3/8)^{k-1}}{3\cdot2^{k-1}-2}\,\theta j^{1/k}.
\end{aligned}$$

Squaring and applying Lemma 2.3 proves the first spectral estimate. If also $j\ge\theta^{-(k-1)}$, then $\theta^2 j^{2/k}\ge\theta^{2/k}$, proving the band bound. Both endpoint inequalities are inclusive, and an empty band is vacuous. $\square$

### 5.7. Comparison and scope of the hierarchies

The bounds may all be combined by taking the maximum over the estimates whose hypotheses hold. In the low-angle range $j\theta\le\pi$, Proposition 3.1 is stronger than the polynomial estimates: $c_k\le c_2=0.03440625<0.073$ and $j^{1/k}\le\sqrt j$ for $j\ge4$, whereas $4(j+1)/(175\pi^2)>(3/175)(0.073)^2$. For $j\le3\theta^{-2}$, Theorem 1.1(i) also dominates Theorem 1.3, whenever the latter applies. Beyond this range the polynomial bound is a useful addition. Among the polynomial bounds alone, the smallest admissible order

$$k_*=\max\left(2,\left\lceil\frac{\log j}{\log(1/\theta)}\right\rceil\right)$$

is strongest, since both $c_k$ and $j^{1/k}$ decrease with $k$. For instance on each fixed band $\theta^{-(k-1)}\le j\le\theta^{-k}$, $k\ge3$, the bound $d_k\theta^{2/k}$ eventually exceeds the linear and quadratic plateaus, as well as the fixed-order plateaus $E_r\theta^{2/r}$ with $r<k$. The precise crossover depends on the constants, so no numerical dominance at all $\theta\le1/3$ is claimed. Orders $r\ge k$ in Section 5.5 are inapplicable on this band, since they require $j>3\theta^{-r}$.

Theorem 1.3 is not a substitute for cubic descent or balanced amplification: $c_k$ decays exponentially in $k$ (as a constant times $(3/16)^{k-1}$). For super-polynomial spins the necessary $k$ diverges as $\theta\to0$. In particular, for fixed $\theta$ and $j\to\infty$, the bound at $k_*$ decays as a negative power of $j$, while the cubic-descent estimate decays only as an inverse power of $\log j$. No global positive lower bound follows from Theorem 1.3 alone.

There is no conflict with the resonance estimate of Theorem 1.2(vi). For each fixed $q$, $j_{q,\theta}=2\pi q/\theta+O(1)$ is eventually in the $k=2$ band, and the pointwise lower bound there has order $\theta$. The higher-band estimates with exponent $2/k<1$ require $j\ge\theta^{-(k-1)}$, which fails at these fixed-index resonances for $k\ge3$. The pointwise bound itself, for any $k>2$, remains compatible with an upper bound of order $\theta$.

## 6. Spectral estimates and resonances

### 6.1. Lower bounds

Theorem 1.2(i) is Proposition 3.1. Squaring Theorem 1.1(i), (iii), (v) and multiplying by $3/175$ gives (ii), (iii), (iv), respectively. In particular $(3/175)(3/80)^2=27/1120000$ and $(3/175)/180^2=1/1890000$.

### 6.2. Exact spin-4 and spin-6 gaps

Let $j=4$ or $6$. Lemma 2.1 and the generating function in its proof give a one-dimensional invariant space in both cases. Let $v$ be its unit vector. The quarter-turn about $x$ belongs to the group, so $v$ has $J_x$ spectral support in $m=0,\pm4$. Let $p$ be the squared norm of the component at $\pm4$. Isotropy gives

$$16p=j(j+1)/3,\qquad p_4=20/48=5/12,\quad p_6=42/48=7/8.$$

Both $p$ and $1-p$ are positive. The two normalized components span a cosine-invariant subspace containing $v$, and, with phases chosen to make the components positive, $25T$ on this subspace is

$$\begin{pmatrix}24(1-p)+1&24\sqrt{p(1-p)}\\24\sqrt{p(1-p)}&24p+c\end{pmatrix},\qquad c=\cos(4\theta).$$

Indeed the rank-one term is $24vv^*$ and the cosine term is $\operatorname{diag}(1,c)$. The orthogonal complement has norm at most $1/25$, while the top eigenvalue of $T$ is at least $23/25$ by testing $v$. Thus the gap is the smaller eigenvalue of $I-T$ in the two-dimensional block. Put $x=1-c=2\sin^2(2\theta)$; then $25(I-T)$ in this block is

$$\begin{pmatrix}24p&-24\sqrt{p(1-p)}\\-24\sqrt{p(1-p)}&24(1-p)+x\end{pmatrix}.$$

Its trace is $24+x$ and its determinant is $24px$. The quadratic formula yields

$$\delta(p)=\frac{24+x-\sqrt{(24+x)^2-96px}}{50}
=\frac{(96p/50)x}{24+x+\sqrt{(24+x)^2-96px}}.$$

All radicals are real by symmetry of the matrix; explicitly the discriminant is $(24+x-48p)^2+2304p(1-p)>0$. For spin 4 this gives

$$\boxed{\delta_4=\frac{25-c-\sqrt{c^2-10c+585}}{50}=\frac{0.8x}{24+x+\sqrt{(24+x)^2-40x}}.}$$

For spin 6, similarly,

$$\boxed{\delta_6=\frac{25-c-\sqrt{c^2+34c+541}}{50}=\frac{1.68x}{24+x+\sqrt{(24+x)^2-84x}}.}$$

Here $96(5/12)=40$ and $96(7/8)=84$, and $(25-c)^2-84(1-c)=c^2+34c+541$. The rationalized expressions give stable numerical evaluation.

For every $0<\theta<\pi/2$, $x>0$. Hence $p\mapsto\delta(p)$ is strictly increasing on $0<p<1$ (the radicand is strictly decreasing). Since $7/8>5/12$, **$\delta_6>\delta_4$ throughout the entire stated angle domain**. In particular spin 6 cannot minimize the gap in any spin set containing spin 4. At the excluded endpoints $\theta=0,\pi/2$ both formulas give zero, and the strict comparison would fail.

For spin 4 the gap solves $\delta_4^2-(24+x)\delta_4/25+2x/125=0$. Expanding the small root gives

$$\delta_4=\frac{x}{60}-\frac{7x^2}{17280}+\frac{7x^3}{2488320}+O(x^4).$$

Using $x=8\theta^2-(32/3)\theta^4+(256/45)\theta^6+O(\theta^8)$ yields $2\theta^2/15-11\theta^4/54+4019\theta^6/24300+O(\theta^8)$. The coefficients follow by substituting the series into the quadratic equation. Also the invariant-vector Rayleigh quotient and $1-\cos y\le y^2/2$ give $\delta_4\le2\theta^2/15$ throughout the domain. The leading term for spin 6 is $p_6x/25=7\theta^2/25$.

### 6.3. Unique minimum over a super-polynomial range

We first record a fixed-spin expansion. For each fixed invariant spin, with $Q=I-P$, write $T$ in blocks $A=PTP$, $C=QTP$, $D=QTQ$. Isotropy and polarization give $PJ_x^2P=j(j+1)P/3$. Taylor expansion therefore yields

$$A=(1-j(j+1)\theta^2/150)P+O_j(\theta^4),\qquad C=O_j(\theta^2).$$

The top eigenvalue $\lambda\ge23/25$ has a nonzero invariant component $p$ since $\|D\|\le1/25$. Eliminating the other component gives $\lambda p=(A+C^*(\lambda I-D)^{-1}C)p$. The inverse has norm at most $25/22$, so $\delta_j=j(j+1)\theta^2/150+O_j(\theta^4)$. The following proof uses the exact spin-6 inequality rather than a fixed-spin asymptotic threshold.

For spin 6 the strict inequality is already proved in Section 6.2. All other invariant spins except spin 4 have $j\ge8$. If $j\theta\le\pi$, Proposition 3.1 gives $\delta_j/\theta^2\ge288/(175\pi^2)>2/15$. For $\pi/\theta<j\le3/\theta^2$, Theorem 1.2(ii) gives

$$\frac{\delta_j}{\theta^2}\ge\frac3{175}(0.073)^2\frac\pi\theta.$$

For $3/\theta^2<j\le H_\theta$, the defining bound on $\Lambda$ and Theorem 1.1(iv) give

$$\frac{\delta_j}{\theta^2}\ge\frac3{175}\left(\frac{0.1}{0.012+6\sqrt\theta}\right)^2\longrightarrow\frac{25}{21}>\frac2{15}.$$

All estimates are uniform on their respective ranges. For example $0<\theta\le10^{-6}$ is sufficient: the middle bound is at least $286.9>2/15$ and the last bound is at least $(3/175)(0.1/0.018)^2=1000/1890>2/15$. Non-invariant spins have gap at least $24/25$, which also exceeds $2\theta^2/15$. Moreover $H_\theta\ge4$ and $H_\theta\ge K_\theta$ at this threshold, since $0.1\theta^{-1/3}\ge\theta^{-1/6}$ for $\theta\le10^{-6}$. The strict separation shows that spin 4 uniquely minimizes the gap over all nonzero spins $j\le H_\theta$, proving Theorem 1.2(v), and also over $j\le K_\theta$.

### 6.4. Fixed-index resonances

Fix $q\ge1$ and choose $j\in4\mathbb Z$ nearest to $2\pi q/\theta$. Then $|j\theta-2\pi q|\le2\theta$ and $j\to\infty$. Let $A=\{\pm x,\pm y,\pm z\}$ and let $e_z$ be a normalized highest-weight vector. Define $e_{\gamma z}=\pi_j(\gamma)e_z$. This is well-defined because the stabilizer acts by $e^{-ijk\pi/2}=1$ and the central sign is trivial. Thus $s=\sum_{n\in A}e_n$ is invariant.

The spin-$j$ representation is the symmetric tensor power of $2j$ spinors. For normalized spinors of Bloch vectors $n,n'$, their squared overlap is $(1+n\cdot n')/2$; taking tensor powers gives

$$|\langle e_n,\pi_j(h)e_{n'}\rangle|=((1+n\cdot hn')/2)^j.$$

Distinct initial axes give overlaps at most $2^{-j}$, so $\|s\|^2=6+O(2^{-j})$ and $s\ne0$ eventually. Distinct axes after rotation about $x$ give overlaps at most $((1+\sin\theta)/2)^j=O_q(\theta^2)$, indeed exponentially small. For the two axial states the diagonal deficit is $1-\cos(j\theta)\le2\theta^2$. For the four perpendicular states the spinor diagonal amplitude is $\cos(\theta/2)$, giving real amplitude $\cos^{2j}(\theta/2)$ and deficit at most $j\theta^2/4\le q\pi\theta/2+\theta^2/2$. Consequently for $v=s/\|s\|$,

$$1-\operatorname{Re}\langle v,\pi_j(g_\theta)v\rangle\le q\pi\theta/3+O_q(\theta^2).$$

The invariant-vector Rayleigh quotient yields $\delta_j\le q\pi\theta/75+O_q(\theta^2)$. Theorem 1.2(ii) applies eventually since $j=2\pi q/\theta+O(1)$ and gives a positive constant times $\theta$. This proves (vi). The leading coefficient of the upper bound is not asserted to be the exact leading coefficient of the true gap.

## 7. Density, algebraic angles and the open problem

### Proposition 7.1

For every $0<\theta<\pi/2$, the closure of the generated subgroup is $SU(2)$. If $\cos(\theta/2)$ is algebraic, then $\gamma(S_\theta)>0$, by the spectral-gap theorem of Bourgain and Gamburd [2, Theorem 1].

**Proof.** Let $G$ be the closure. A finite rotation subgroup containing $O$ must equal $O$: cyclic and dihedral groups cannot contain $O$ (a cyclic subgroup of index at most two would force a cyclic subgroup of $O$ of order at least 12, whereas its maximum element order is 4); tetrahedral groups are too small and 24 does not divide 60. The image of $g_\theta$ is not in $O$ since its nonzero angle is below $\pi/2$. Hence $G$ is infinite. Its identity component has positive dimension. A proper positive-dimensional connected subgroup of $SU(2)$ is a torus, since the Lie bracket on its three-dimensional Lie algebra is proportional to the cross product and no two-dimensional subalgebra exists. Normality would imply $\Gamma\subset N(\mathbb T)$, whose quotient by $\mathbb T$ has order 2. Then $\Gamma\cap\mathbb T$ would be cyclic of order at least 24, contradicting maximum element order 8. Thus $G=SU(2)$.

The binary octahedral group has algebraic quaternion coordinates; algebraicity of the cosine also gives algebraicity of the sine of the half-angle. The dense algebraic generating set therefore meets the hypotheses of [2]. Positive symmetric weights preserve positivity of the top spectral gap by comparison of Dirichlet forms. Lemma 2.1 excludes spectrum near $-1$. $\square$

### Conjecture 7.2 (uniform quadratic gap)

There exist $c,\theta_0>0$ such that for every $0<\theta\le\theta_0$,

$$c\theta^2\le\gamma(S_\theta)\le2\theta^2/15.$$

Only the upper bound is established here.

### Corollary 7.3 (reduction)

The conjecture is equivalent to existence of $a,\theta_0>0$ such that $\eta_j\ge a\theta$ for every $0<\theta\le\theta_0$ and invariant $j>J_\theta$.

**Proof.** The conjecture implies $\eta_j^2\ge50\delta_j\ge50c\theta^2$. Conversely restrict $\theta_0\le1/3$. Non-invariant spins have gap at least $24/25$; invariant spins with $j\theta\le\pi$ obey Proposition 3.1; the remaining spins up to $J_\theta$ obey Theorem 1.2(iii); and those above it obey Lemma 2.3 and the assumed displacement bound. Taking the minimum of the four positive quadratic coefficients proves the claim. $\square$

Each $\delta_j$ is continuous in $\theta$, so the infimum is upper semicontinuous. A uniform quadratic lower bound on the dense set of algebraic half-angle cosines would extend to all angles. A bound on the isolated sequence $\theta_k=4\arctan(1/k)$, integers $k\ge3$, would not suffice; these angles have rational half-angle cosine $(k^2-1)/(k^2+1)$ and accumulate only at zero.

More strongly, for every fixed $M>0$, Theorem 1.1(ii) gives a positive quadratic coefficient up to $B_\theta^{M\theta^{-1/3}}$, since $6\Lambda^3+2\theta^{-1}\le(6M^3+2)\theta^{-1}$. Thus any sequence witnessing failure of the conjecture with $\theta\to0$ and $\delta_j/\theta^2\to0$ must have $\Lambda\theta^{1/3}\to\infty$. This is not a proof of the conjecture.

## 8. Numerical check and reproducibility

The script `verify_gap_v140.py` treats six finite-spin cases, the last two of which reach the balanced-amplification regime. It constructs the invariant subspace from the two quarter-turns, checks its dimension against the generating function, and independently diagonalizes the averaging operator on the quarter-turn-invariant coordinate subspace. The complementary block cannot dominate when there are invariants, by Lemma 2.3. Noninteger spins are excluded analytically by Lemma 2.1. All results below are floating-point diagnostics rather than certified bounds.

| $\theta$ | Maximum spin | min $\delta_j/\theta^2$ (spin) | min $\delta_j/(j\theta)^2$, $j\theta\le\pi$ | min $\delta_j/(j\theta^2)$ | min $\delta_j/\theta$, $j\theta>\pi$ (spin) |
|---|---:|---:|---:|---:|---:|
| 0.3 | 33 | 0.107686 (20) | 0.004555 | 0.004613 | 0.032306 (20) |
| 0.2 | 75 | 0.125443 (4) | 0.004366 | 0.004354 | 0.035791 (32) |
| 0.1 | 300 | 0.131313 (4) | 0.003370 | 0.004060 | 0.039744 (64) |
| 0.05 | 200 | 0.132825 (4) | 0.002904 | 0.006351 | 0.040406 (124) |
| 1/3 | 300 | 0.067943 (296) | 0.004057 | 0.000230 | 0.022648 (296) |
| 0.2 | 300 | 0.125443 (4) | 0.004366 | 0.000844 | 0.035382 (160) |

Columns involving $j$ in the denominator restrict to invariant spins; the first and last ratio columns use all tested positive integer spins in their specified ranges. Entries are rounded to six decimal places; the complete diagnostic output is in `verification_v140.txt`. The last two cases include spins $j>3/\theta^2$ (the thresholds are 27 and 75, respectively). In particular, the numerical minima at $\theta=1/3$ and $0.3$ need not be at spin 4; the exact-minimum theorem concerns sufficiently small angles and the specified cutoff.

The script tests the commutator-angle coefficients on 10,000 pairs of angles, performs 71 scalar iteration checks through $k=100$ including $k=51$, and checks both radical formulas against independent diagonalization at 202 angles. The maximum absolute discrepancies are approximately $9.5\times10^{-16}$ for spin 4 and $3.7\times10^{-16}$ for spin 6. It also checks the applicable low-spin, comparison, one-commutator, cubic-descent, balanced, and fixed-order bounds and performs 5,515 polynomial-order comparisons. All diagnostic assertions passed in the recorded run. Near zero, absolute errors are used because subtracting a numerically computed eigenvalue from one may lose relative accuracy. The rationalized formulas in Section 6.2 avoid that cancellation.

These finite numerical ranges are not the super-polynomial theoretical cutoffs. The scalar angle iteration checks do not construct actual rotation-word axes, and neither numerical sampling nor floating-point tolerance proves an inequality at infinitely many spins or orders. The analytical proofs do not depend on these diagnostics.

## 9. Origins, related work and applications

This paper grew out of Section 4 of an unpublished note by the authors dated 1 November 2026. Nothing here depends on that note.

| Result | Origin and status |
|:-----------------------------|:---------------------------------------------|
| Lemmas 2.1–2.3 and 4.1–4.3 | Standard methods, proved here |
| Theorems 1.1 and 1.3, Section 5.5 | Proved here; the commutator method follows the Solovay–Kitaev idea [6] and has a precursor in Dolgopyat [9] |
| Theorem 1.2 | Proved here |
| Order $\theta^2/\log^2j$ at every spin | Consequence of Varjú [5, Theorem 6], Proposition 3.1 and Lemma 2.1 |
| Proposition 7.1, algebraic angles | Consequence of Bourgain–Gamburd [2, Theorem 1] |
| Conjecture 7.2 | Open |

**Gaps up to a given scale.** Varjú [5, Theorem 6] compares the gap up to scale $R$ with the gap up to a fixed scale $R_0$, for every probability measure on a compact connected semisimple Lie group. The constants depend only on the group, and the loss is $(\log R)^{-2}$ for type $A_1$. With Proposition 3.1 and Lemma 2.1 this gives $\delta_j\ge C\theta^2/[\log(2+j)]^2$ for sufficiently small angles. The explicit estimates here remove that loss on the stated ranges. For fixed $\theta$ and arbitrarily large $j$, Varjú's estimate is stronger than the cubic-descent estimate after squaring.

**Commutator methods.** Dolgopyat [9, Theorems A.2 and A.3] used commutators of short words to bound from below how far a dense generating set moves eigenfunctions on a compact semisimple group, without explicit constants. The commutator method is therefore not new. The contribution here is specific to the family $S_\theta$: explicit constants, uniform control of angle and spin, the hierarchy of Theorem 1.3, the cubic descent, the exact minimum and the resonances. We have not made a comprehensive priority search.

**Computable bounds.** Słowik and Sawicki [7] give computable lower bounds on the gap up to a given scale. Their Theorem 1 assumes that, for any two distinct generators $U_i,U_j$ in the symmetric set, the squares $U_i^{\pm2},U_j^{\pm2}$ already generate a dense group. This fails for $S_\theta$, since the squares of two elements of $\Gamma$ generate a finite group, so that theorem does not apply directly to $S_\theta$. Gaps for generators with algebraic entries are treated in [1–4].

**Clifford circuits and unitary designs.** Modulo phases, $O\cong S_4$ is the single-qubit Clifford group and $\Gamma$ is its lift to $SU(2)$. Thus $S_\theta$ is the Clifford group together with one small non-Clifford rotation and its inverse. Haferkamp et al. [10] study $n$-qubit Clifford unitaries alternated with a fixed non-Clifford gate and bound the number of such gates needed for an approximate design, independently of $n$. The settings are complementary: here there is one qubit, and the gate tends to the identity. Relations between gaps, $\epsilon$-nets and designs are studied in [8].

For integer $t\ge1$, the balanced moment representation $V_{1/2}^{\otimes t}\otimes\overline{V_{1/2}}^{\otimes t}$ decomposes into spins $0,1,\ldots,t$, using self-duality and the Clebsch–Gordan rule. By Lemma 2.1, $\Gamma$ is therefore a unitary 3-design but not a 4-design, as is known; Zhu [11] proves the 3-design property for every number of qubits. If $M_t$ is the moment averaging operator and $P_{\rm Haar}$ its Haar projection, then

$$\|M_t^n-P_{\rm Haar}\|=(1-\min_{1\le j\le t}\delta_j)^n\le e^{-n\min_{1\le j\le t}\delta_j}.$$

For $t\le J_\theta$ the quadratic lower bounds imply that $n\ge C^{-1}\theta^{-2}\log(1/\varepsilon)$ suffices for moment-operator norm error at most $\varepsilon$, for a fixed positive $C$ and small angles. This does not assert the same complexity in stronger design metrics without additional norm comparisons.

## References


[1] J. Bourgain and A. Gamburd, “On the spectral gap for finitely-generated subgroups of SU(2),”
Invent. Math. 171 (2008), 83–121.

[2] J. Bourgain and A. Gamburd, “A spectral gap theorem in SU(d),” J. Eur. Math. Soc. 14 (2012),
1455–1511.

[3] Y. Benoist and N. de Saxcé, “A spectral gap theorem in simple Lie groups,” Invent. Math. 205
(2016), 337–361.

[4] W. He and N. de Saxcé, “Sum-product for real Lie groups,” arXiv:1806.06375, Theorem 1.4.

[5] P. P. Varjú, “Random walks in compact groups,” Documenta Math. 18 (2013), 1137–1175; arXiv:1209.1745.

[6] C. M. Dawson and M. A. Nielsen, “The Solovay–Kitaev algorithm,” Quantum Inf. Comput. 6
(2006), 81–95.

[7] O. Słowik and A. Sawicki, “Calculable lower bounds on the efficiency of universal sets of quantum
gates,” J. Phys. A: Math. Theor. 56 (2023), 115304; arXiv:2201.11774.

[8] M. Oszmaniec, A. Sawicki and M. Horodecki, “Epsilon-nets, unitary designs and random quantum circuits,” arXiv:2007.10885.


[9] D. Dolgopyat, “On mixing properties of compact group extensions of hyperbolic systems,” Israel
J. Math. 130 (2002), 157–205, Appendix A.

[10] J. Haferkamp, F. Montealegre-Mora, M. Heinrich, J. Eisert, D. Gross and I. Roth, “Efficient
unitary designs with a system-size independent number of non-Clifford gates,” Commun. Math.
Phys. 397 (2023), 995–1041.

[11] H. Zhu, “Multiqubit Clifford groups are unitary 3-designs,” Phys. Rev. A 96 (2017), 062336.

## How to cite

Roger Cooperman and A.E. Petrunina V.V., “A Quadratic Spectral Gap for the Octahedral Gate Family up to Super-Polynomially Large Spin,” version 1.4.1, 30 December 2026.  
alphaXiv: <https://www.alphaxiv.org/abs/2612.octahedral-gate-spectral-gap>  
DOI: <https://doi.org/10.5281/zenodo.25795907>

## MIT License

Copyright (c) 2026 Roger Cooperman; A.E. Petrunina V.V.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
