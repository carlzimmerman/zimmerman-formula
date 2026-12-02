# How far can a tilted stationary halo support a flat circular speed?

An exactly constant positive circular speed on the tilted clock branch requires

$$
\frac{R}{a} < (1+s)^{1/(2s)} < \exp(1/2),\qquad s=v^2/c^2 .
$$

Here $[a,R]$ is a horizon-free, static, spherically symmetric annulus outside the ordinary matter. A compact source can lie inside $a$. The clock has positive energy density $\rho$ and nonzero radial tilt throughout the annulus, including positive outer energy. The clocks and circular timelike test orbits are measured in the local static frame, with $0<s<1$. The source-free stationary branch gives $p_r=-\rho$ and $(r^4\rho)'\le0$. A distributed ordinary mass or stress in the annulus requires its own Einstein equations. [Stress and slope derivation](RESULT.md)

## Exact speed and cosmological constant

Use $c=1$, areal radius $r$, lapse $N$, $f=B^{-2}=1-2Gm/r-\Lambda r^2/3$, and $m'=4\pi r^2\rho$. The radial Einstein equation with $p_r=-\rho$ gives $N^2=\mathrm{const}\, f$. Thus $s=d\log N/d\log r=rf'/(2f)$. In particular at $\Lambda=0$, $f'/2=G(m-rm')/r^2$, whereas the circular quantity $s/r$ includes the extra factor $1/f$.

Writing a dot for $d/d\log r$, substitution into the density and its slope gives

$$
8\pi G r^2\rho=1-(1+2s)f-\Lambda r^2>0,
\qquad f[(1+s)(1+2s)+\dot s]\ge1-2\Lambda r^2 .
$$

For constant $s$ and $\Lambda=0$, apply the second inequality at $a$ and the strict first inequality at $R$, using $f(R)=f(a)(R/a)^{2s}$. This gives $(R/a)^{2s}<1+s$. The last bound in the headline follows from $\log(1+s)<s$.

The same necessary ceiling holds for every $\Lambda\ge0$. A putative violation would have $R/a\ge (1+s)^{1/(2s)}\ge\sqrt{2}$, since concavity gives $\log(1+s)\ge s\log2$ for $0<s<1$. Outer positivity gives $1-\Lambda R^2>0$, hence $1-2\Lambda a^2>0$. Combining the two inequalities now requires

$$
(R/a)^{2s}<(1+s)\frac{1-\Lambda R^2}{1-2\Lambda a^2}\le 1+s,
$$

contradicting the proposed span.

## A test using the integrated speed curve

For a varying speed define $F(t)=\exp[2\int_a^t s(u)\,d\log u]$, $K(t)=(1+2s(t))F(t)$ and $f_a=f(a)>0$. Then $f(t)=f_aF(t)$. Testing positivity and nonincrease of $r^4\rho$ is equivalent to finding a single $f_a$ satisfying

$$
 f_a<\min_{t\in[a,R]}\frac{1-\Lambda t^2}{K(t)},\qquad
 f_a[y^2K(y)-x^2K(x)]\ge (y^2-x^2)-\Lambda(y^4-x^4)
 \quad(a\le x<y\le R).
$$

For $\Lambda=0$, a nonpositive coefficient on the left rules out the curve immediately. Otherwise the supremum of the pairwise lower bounds must lie strictly below the stated upper bound. This criterion avoids differentiation of observed circular speeds. Infeasibility for even one subset of the inequalities suffices for exclusion. Feasibility for all radii tests these two stress conditions only; a physical clock must also solve its constitutive and matching equations.

## A conservative flatness-band test

Set $\Lambda=0$ in this numerical test. Suppose $0<m\le s(t)\le M$ **throughout** a logarithmic radial span $L=\log(R/a)$. Pick $0<h<L$, and use the three radii $a$, $y=ae^h$, and $R$. Eliminate $f_a$ between the bound for the pair $(a,y)$ and positivity at $R$. With $I(u,v)=\int_u^v s(t)\,d\log t$, the result is

$$
(1+2s(R))(1-e^{-2h})e^{2I(y,R)}
<1+2s(y)-e^{-2h}(1+2s(a))e^{-2I(a,y)} .
$$

The left side is bounded below using $I(y,R)\ge m(L-h)$. The right side is bounded above using $I(a,y)\le Mh$. Consequently

$$
 L < h+\frac{1}{2m}\log\!\left[
 \frac{(1+2M)/(1+2m)-e^{-2(1+M)h}}{1-e^{-2h}}\right].
$$

Take $v_0=0.001c$ and $v/v_0\in[1-\delta,1+\delta]$. The bounds on the **squared** speed are $m=10^{-6}(1-\delta)^2$, $M=10^{-6}(1+\delta)^2$. Each listed witness $h$ yields a sufficient exclusion on its own; no extremization is needed. The last column rounds the radius factor upward.

| Speed tolerance | Witness $h$ | Calculated upper radius factor | Ruled out if $R/a$ is at least |
|---:|---:|---:|---:|
| ±1% | 0.192 | 2.1103569634 | 2.111 |
| ±2% | 0.271 | 2.4064138875 | 2.407 |
| ±5% | 0.431 | 3.3185210488 | 3.319 |
| ±10% | 0.628 | 5.4304221761 | 5.431 |

For $m=M=s$, sending $h\downarrow0$ in the bracketed quotient gives $1+s$, recovering the exact flat-speed ceiling. At $s=10^{-6}$ the exact factor is 1.6487208585. The band result presumes the stated envelope between measurement radii. Discrete speeds alone leave those intermediate values unconstrained. The reproduction uses 65-digit decimal arithmetic and checks each rounded exclusion directly against the preceding three-radius inequality. Run `python3 -B closure_2026_12_02/CODEX_rule6_dynamics/mixed_stationary/flat_curves.py` from the repository root. [Reproduction script](flat_curves.py)
