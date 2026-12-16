# Sharp penalized Migdal–Eliashberg pairing ceilings and reciprocal multiband rigidity

## §1. Full-line equations, folding and the scalar deficit

Use energy units for temperature. Take the even-frequency, isotropic, flat-density, infinite-electronic-bandwidth linearized Migdal–Eliashberg model, pairing-only symmetric Coulomb cutoff. Write the positive glue measure as $G=\alpha^2F$ on $(0,∞)$ and prescribe

$$A=2\int\omega\,dG>0,\qquad 0<\lambda=2\int\omega^{-1}dG\le L<∞.$$

Assume finite $A$. Put $q=A/(2\pi T)^2$, $b=q/L$, and let $s=\omega^2/(2\pi T)^2$ have probability law induced by $2\omega\,dG/A$. Thus $E(1/s)=\lambda/q\le1/b$. For $j\ge1$ set $h_j=qE[1/(j^2+s)]$, and **set $h_0=0$ after cancellation**. To derive the cancellation, let $\omega_n=(2n+1)\pi T$ and $t_j=2\int\omega\,dG/(\omega^2+(2\pi Tj)^2)$, including $t_0=\lambda$. Extend $c$ and $\Delta$ by reflection about $-1/2$, without complex conjugation. The full-line equations defining our linearization are

$$Z_n=1+\frac{\pi T}{\omega_n}\sum_{m\in\mathbb Z}t_{|n-m|}\operatorname{sgn}(\omega_m),\qquad Z_n\Delta_n=\pi T\sum_{m\in\mathbb Z}(t_{|n-m|}-\mu^*c_nc_m)\frac{\Delta_m}{|\omega_m|}.$$

Put $u_n=\Delta_n/|2n+1|$. For $n\ge0$ the signed normal sum is

$$t_0+\sum_{j=1}^n t_j+\sum_{j=1}^{∞}t_j-\sum_{j=n+1}^{∞}t_j=t_0+2\sum_{j=1}^n t_j.$$

Thus $(2n+1)Z_n$ is $2n+1$ plus this sum. In the pairing sum the reflected indices instead add, giving $t_{|n-m|}+t_{n+m+1}-2\mu^*c_nc_m$ acting on $u_m$ for $m\ge0$. Moving this to the left cancels the Toeplitz static term but retains $t_{2n+1}$ on the Hankel diagonal. Since $t_j=h_j$ for positive lags, the equation is $Fu=0$. For $n,m\ge0$ define

$$D_{nn}=2n+1,\quad B(h)_{nm}=h_{|n-m|}+h_{n+m+1}-2\delta_{nm}\sum_{j=1}^n h_j,\quad F=D+P-B(h).$$

Here $P=2\mu^*cc^t$, $0\le c_n\le1$ of finite support, common to all competitors at a given temperature. In particular $c_n=1_{(2n+1)\pi T<\omega_c}$ for a common finite energy cutoff. This is the folded form: reflection $m\mapsto-1-m$ gives the Hankel term, the diagonal zero-transfer attraction cancels its normal self-energy counterpart, and the two signs double the Coulomb term. Equivalently these formulas define the model without any microscopic approximation claim. Finite versions are leading principal compressions **after** folding, not finite electronic bandwidth.

Define $T_{\rm lin}$ as the supremum of temperatures where $D^{-1/2}FD^{-1/2}$ has bottom ≤ 0 (empty supremum zero). All inequalities are form inequalities on $\sum D_{nn}|u_n|^2<∞$. The transfers are summable, so absolute row sums of $B$ are bounded by $4\sum h_j$; conjugation by the compact $D^{-1/2}$ gives identity plus compact. Complex vectors reduce to real and imaginary parts. On a fixed mask the normalized form is norm continuous by summable domination on compact q intervals. There is strict stability near q zero since $4\sum h_j\le 8q$.

**Theorem.** For $L\ge3/2$, $0\le\mu^*\le3/20$, in the infinite model or any compression of size ≥ 3,

$$\boxed{T_{\rm lin}(G)\le T_{\rm lin}(G_E),\quad G_E=(L\Omega/2)\delta_\Omega,\quad \Omega=\sqrt{A/L}.}$$

For size two the same holds up to $\mu^*=7/50$. The bound is attained, and the optimizer is unique for a temperature-independent mask. For moving masks no uniqueness is asserted. Equivalently the sharp coefficient multiplying $\sqrt A$ is $1/(2\pi\sqrt{q_E})$, where $q_E$ is the infimum of unstable q for $h_j^E=q/(j^2+b)$ with the prescribed mask. For an energy cutoff the coefficient depends also on $\omega_c/\sqrt A$. The range endpoints are sufficient, not claimed optimal.

### First-transfer deficit

For $a=j^2$ put $g_a=1/(a+b)-E[1/(a+s)]$. Exact tangent subtraction in $1/s$ gives

$$g_a=\frac{b^2}{(a+b)^2}(1/b-E[1/s])+E\frac{a(s-b)^2}{s(a+b)^2(a+s)}.$$

Hence $d=(1+b)g_1\in[0,1)$, zero exactly for the displayed Einstein line. For $d>0$, write $h=(1-d)h^E+dq r$. Then $r_j=1/(a+b)-g_a/d$. Divide the two nonnegative contributions to $g_a$ by the corresponding contributions to $(1+b)g_1$, weighting by their shares of the latter (ignore zero masses). Subtracting from $1/(a+b)$ gives a convex average of

$$\frac{a-1}{(a+b)^2},\qquad \frac{(a-1)(a-bs)}{(a+b)^2(a+s)}.$$

The integrated slack gives the **upper** endpoint: its ratio before subtraction is $(1+b)/(a+b)^2$. The second expression lies between $-b(a-1)/(a+b)^2$ and the first. Thus $r_1=0$; for $0<b\le2$, since $b/(a+b)^2$ increases up to $b=a$ and $j\ge2$ gives $a\ge4$,

$$|r_j|\le e_j=(j^2-1)\max\{j^{-4},2/(j^2+2)^2\}.$$

## §2. Uniform infinite-dimensional certificate

Let $e_0=0$. Majorize $B(r)$ entrywise in absolute value by $C$ obtained from $B(e)$ by changing the diagonal subtraction to addition. For positive weights $w_n$ use the first 24 integers in `weights` in `certify_tc_bound.py`, then 20 forever; reflect $w_{-1-n}=w_n$. The exact finite rational certificate proves

$$\rho=\sup_{n\ge0}\frac{\sum_{j\ge1} e_j(w_{n-j}+w_{n+j})+2w_n\sum_{j=1}^n e_j}{(2n+1)w_n}<1/3.$$

For rows 0–63 the script sums through 256 and adds $4(20)/256$ to the numerator, using $e_j\le2/j^2$ and the integral tail bound. For $n\ge64$ the constant background contributes at most $8/(2n+1)$ since $\sum e_j\le2\sum_{j\ge2}j^{-2}\le2$. Each exceptional weight occurs at most twice at distances ≥ 41. The remaining ratio is at most $4\sum_{i<24}w_i/(20\cdot41^2\cdot129)$. The largest near bound occurs at row 14 and is strictly below $325302/10^6<1/3$ by rational arithmetic; the far bound is below $0.087$. Independently one may sum columns 0 through 511 for rows 0 through 95, adding $40/(511-n)+40/(512+n)$ before division by $(2n+1)w_n$ by the same integral test. In the far estimate replace 41 and 129 by 73 and 193. This too gives $\rho<0.325302$. Applying $2|u_nu_m|\le u_n^2w_m/w_n+u_m^2w_n/w_m$ proves $|u^tB(r)u|\le\rho u^tDu$, first for finite support, then by continuity. Compression cannot worsen it.

Consequently for **any common positive semidefinite penalty** bounded in normalized form, when $q\le3$ and $b\le2$,

$$F(G)=(1-d)F(G_E)+d[D+P-qB(r)]\ \ge\ (1-d)F(G_E)+d(1-3\rho)D.$$

This quantitative stability comparison is the main result. It needs no smoothness of the cutoff or positivity of a gap vector. It is not a claim that $B(h^E)-B(h)$ is positive semidefinite.

## §3. Crossing, sharpness and strictness

At q = 3 the Einstein transfers are at least $3/(j^2+2)$. For $u=(1,1/4,2/25,0,\ldots)$ the coefficients of $h_1,\ldots,h_5$ in $u^tB(h)u$ are respectively $1+2u_1-2u_1^2+2u_1u_2-2u_2^2$, $2u_1+2u_2-2u_2^2$, $u_1^2+2u_2$, $2u_1u_2$, $u_2^2$, all positive. Using $u^tPu\le(3/10)(\sum u_i)^2$ gives $-u^tF_Eu\ge432527/9900000>0$. With $u_2=0$ and penalty coefficient $7/25$ the margin is $3/176$. Thus $0<q_E\le3$. Every q below $q_E$ is covered by the comparison, including at mask jumps. The line has the required moments and attains the bound by definition.

**Strict-negative onset corollary.** For either convention write $q_c$ for the infimum over qualifying $q>0$ (empty infimum $+∞$); then $T_{\rm lin}/\sqrt A=1/(2\pi\sqrt{q_c})$. For bottom $\le0$, strict normalized positivity of the reference implies strict normalized positivity of the competitor by §2. For a strictly negative direction, even $F_E\succeq0$ implies $F(G)\succeq0$, strictly positive relative to $D$ if $d>0$. Thus on $(0,3]$ the competitor's strictly negative set is contained in Einstein's. The rational witness at 3 is strictly negative, so points above 3 cannot lower Einstein's infimum. Both conventions therefore give exactly the same Einstein-optimality theorem, without equating their sets or assuming continuity across cutoff jumps.

For a fixed mask the normalized Einstein bottom is zero at $q_E$ by continuity. Every different spectrum has a positive margin there and hence on a neighborhood, proving strictness. Also the first crossing is unambiguous in the certified window: for $0<q_1<q_2\le3$ take $d=1-h^E_1(q_1)/h^E_1(q_2)$. Direct subtraction writes $h^E(q_1)=(1-d)h^E(q_2)+dq_2 r$ with $r_j=-(a-1)b_1/[(a+b_1)(a+b_2)]$, $b_i=q_i/L$. This satisfies the same envelope. Stability or marginality at $q_2$ implies strict stability at $q_1$. Hence the Einstein bottom is strictly negative immediately above its zero and up to 3: otherwise that zero would be strictly stable. The two Einstein onset values thus coincide for fixed masks. No global monotonicity assumption enters.

For a nonempty fixed nonnegative mask and positive μ* this improves strictly on dropping the repulsion: at the zero-repulsion first crossing a normalized null vector must have one sign, since taking absolute values strictly reduces the form for mixed signs (all off-diagonal attractions are positive). Its eigen-equation excludes zeros. Thus no null vector annihilates the penalty. Compactness separates the new bottom from zero, and continuity gives a strict onset reduction.

## §4. Removing both the moment equality and the coupling cap

First allow $2\int\omega\,dG\le A$ everywhere. Complete the probability law by putting the missing mass at $s=∞$, with $1/s=1/(a+s)=0$. This represents unused budget, not a phonon. All scalar formulas extend by limits, including the variance integrand (limit $a/(a+b)^2$). Now $d\le1$; $d=1$ is the empty spectrum and gives strict stability directly. Equality in the capped comparison at marginality still requires the full Einstein line.

Remove the cap altogether, retaining finite $\lambda$ for each competitor. Put $k_j=1/j^2$ for $j\ge1$, $k_0=0$, and $F_{∞}=D+P-qB(k)$. For **fixed** mask define

$$\eta=\sup_{u\ne0}\frac{u^*B(k)u}{u^*(D+P)u},\qquad q_*=1/\eta,\qquad C_*=\sqrt\eta/(2\pi).$$

This is a compact generalized eigenproblem by conjugation with $D^{-1/2}$ and then the inverse square root of the normalized positive denominator. The first basis vector gives $\eta\ge1/(1+2\mu^*c_0^2)\ge1/3$ for $0\le\mu^*\le1$. Thus $q_*\le3$. In fact the inequality versus $1/3$ is strict even in the extremal case: at $q=3$ the 00 entry then vanishes but the 01 entry is at most $2-3(1+1/4)<0$, excluding positivity. The quotient is finite by the summable row estimate. In particular $F_{∞}\succeq(1-q\eta)(D+P)$ for $q\le q_*$.

Set $d=E[s/(1+s)]>0$. Direct subtraction gives $h=(1-d)qk+dq r$ where $r_j$ is the average of $(a-1)/[a(a+s)]$ under the probability with density $s/[(1+s)d]$ relative to the completed law. This is bounded by the same $e_j$. Consequently for $q\le q_*$,

$$F(G)\succeq[(1-d)(1-q\eta)+d(1-3\rho)]D.$$

Each fixed spectrum has strictly smaller onset by continuity. Conversely take $G_\epsilon=A\delta_\epsilon/(2\epsilon)$, with $\lambda=A/\epsilon^2$. At any fixed $q>q_*$ the transfers converge in $\ell^1$ to $qk$ by domination. A negative direction therefore persists for sufficiently small $\epsilon$. This proves the exact **supremum** $C_*\sqrt A$ without asserting physical stability of softened phonons. For moving masks the pointwise exclusion still holds wherever $q\le3$ and $F_{∞}\succeq0$; the fixed-mask sharpness argument is not asserted across jumps. For a nonempty fixed mask and positive repulsion, the same strict-sign argument as in §3 applied to $B(k)$ strictly lowers this ceiling relative to ignoring repulsion.

## §5. Reciprocal anisotropic bands: exact reduction and rigidity

Take finitely many patches indexed by $i$, weights $p_i>0$, and positive measures $G_{ij}$ satisfying detailed balance $p_i G_{ij}=p_j G_{ji}$ as measures. Each row $G_i=\sum_jG_{ij}$ has moment at most A and finite coupling, capped by L only in the capped theorem. Use the same $P$ on each patch; optionally add a common nonnegative normalized bounded form $R$ on the whole space. Define the physical transfer **including zero** by

$$t^{ij}_l=2\int\frac{\omega\,dG_{ij}(\omega)}{(2\pi T l)^2+\omega^2},\quad K^{ij}_{nm}=t^{ij}_{|n-m|}+t^{ij}_{n+m+1},\quad N^{ij}_{nn}=t^{ij}_0+2\sum_{l=1}^n t^{ij}_l.$$

The even folded multiband stability form is

$$Q=R+\sum_i p_i\langle u_i,(D+P)u_i\rangle+\sum_{ij}p_i[\langle u_i,N^{ij}u_i\rangle-\Re\langle u_i,K^{ij}u_j\rangle].$$

Here N is diagonal. This convention includes the static interpatch scattering; cancelling it before comparing different gaps would be incorrect. Define onset using the infimum of $Q/\sum_i p_i\langle u_i,Du_i\rangle$ as in the scalar case. For each nonempty edge $K^{ij}$ is strictly positive as a quadratic form: extend a vector by even reflection about $-1/2$ to the integer line. Its full convolution form is twice the folded one. For $s>0$ the Fourier multiplier of $1/(l^2+s)$ on $[-\pi,\pi]$ is

$$\frac{\pi\cosh(\sqrt s(\pi-|\theta|))}{\sqrt s\sinh(\pi\sqrt s)}>0.$$

Indeed integrating the cosine coefficients twice by parts gives $1/(l^2+s)$ (derivative jump $-2\pi$ at zero). Explicitly for $x=\sqrt s$ the integral of $\cosh(x(\pi-\theta))\cos(l\theta)$ from zero to $\pi$ equals $x\sinh(\pi x)/(x^2+l^2)$, including $l=0$. Integrate against $2\omega\,dG_{ij}/(2\pi T)^2$. Interchange follows from finite static coupling and the summable nonzero-transfer bound. Thus the claim also holds for signed or complex gaps, by Parseval. Detailed balance and expansion of squares now give exactly

$$Q=R+\sum_i p_i\langle u_i,F(G_i)u_i\rangle+\tfrac12\sum_{ij}p_i\langle u_i-u_j,K^{ij}(u_i-u_j)\rangle.$$

Indeed $\sum_j(N^{ij}-K^{ij})=-B(h_i)$ with $h_i$ the row transfers after static cancellation. The two self-terms of the half-sum agree by swapping indices and using balance, leaving the negative real cross term. In particular the static part contributes $\tfrac12\sum_{ij}p_i t^{ij}_0\|u_i-u_j\|^2$, not zero in general.

This proves both scalar ceilings for the whole class: below the reference q threshold all row margins are positive and there are finitely many rows. For sharpness take $R=0$, $G_{ij}=p_j G/\sum_k p_k$ and identical gaps. The edge term vanishes and the scalar witness applies, using the exact line or the soft sequence respectively. This construction works for any prescribed positive patch weights. Extra R need not preserve sharpness for an individually specified sample.

For $R=0$ and fixed mask in the capped problem, equality holds **iff** some connected component has every row equal to $G_E$. Sufficiency follows by using the scalar null vector on that component and zero elsewhere. For necessity, continuity forces marginality at $q_E$; the normalized operator is identity plus compact by finite patch count and bounded kernels, hence has a nonzero null vector there. Every edge forces equal vectors, while any deficient row forces its vector to vanish by §2. In the uncapped case all rows are strictly stable at $q_*$, so no finite-coupling system attains the supremum. For the strict convention use the same supported common gap construction with a negative scalar witness at each q just above the crossing. The row budget is not the spectral radius of the moment matrix: e.g. the symmetric three-vertex path with unit edges has maximum row sum 2 and spectral radius $\sqrt2$. This does **not** resolve the sharper spectral-radius problem.

## Numerical certification of the examples

Use the fixed mask on indices 0 and 1 only, with $2\mu^*=1/5$. For two modes and $L=3/2$, the diagonal entries are $1-h_1+1/5$ and $3+2h_1-h_3+1/5$, and the off-diagonal is $1/5-h_1-h_2$. Test strict positivity by the first entry and determinant. Section 3 justifies 260 rational bisections on $[0,3]$; map the resulting interval using 100-decimal-digit Arb arithmetic. This precision is not an infinite-dimensional error estimate.

For the upper q endpoint a negative pivot on the 128-mode compression supplies a witness. For the lower endpoint bound every cross term by its absolute coefficient times $u_{head}^2/16+16u_{tail}^2$. The head charge in row n is bounded by $q[S(128-n)+S(129+n)]/16$, $S(k)=k^{-2}+k^{-1}$. Tail internal and cross charges together are at most $17\cdot4q$ per row since the reflected off-diagonal plus Hankel sum is ≤ $2\sum h_j\le4q$; discard the favorable normal diagonal. This is less than 257. The penalty is confined to the head. Arb Cholesky certifies the charged head positive; undecidable pivots abort. The crossing comparison justifies both endpoints. The code's high working precision must not be confused with control of the infinite tail.

A separate computation builds all entries, adding $1/5$ only when both indices are below two. At each lower endpoint NumPy proposes a square inverse-square-root basis $X$ from the charged matrix $H$. Arb at 192 bits verifies that every absolute row sum of $X^t H X-I$ is below $10^{-8}$. Symmetry then gives positive definiteness, hence invertibility of $X$ and positivity of $H$. At each upper endpoint Arb verifies $v^tFv<0$ directly for a proposed finite vector extended by zeros. Neither proof trusts the floating eigenvalues. The lower sign is strict relative to $D$ by the finite head margin and the uniform tail margin. Continuity and §3 or §4 turn these signs into open brackets. Outward mapping by $q\mapsto 1/(2\pi\sqrt q)$ gives the closed enclosures in the README.
