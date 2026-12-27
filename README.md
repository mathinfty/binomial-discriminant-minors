# The order of total positivity of the reduced binomial discriminant

[Read the preprint](minors.pdf) · [LaTeX source](minors.tex) · [Finite computations](CHECKS.md) · [Prior work and scope](LITERATURE.md)

This AI-assisted research preprint contains an analytic proof. It has not undergone peer review or formal verification. The [companion positivity paper](https://github.com/mathinfty/binomial-discriminant/tree/c79191b747511775dcb8e4ac553193c75d0ec406) includes a Lean proof of the coefficient positivity theorem. Its Section 5 gives the array formula used here.

## Result

Put $N=\binom n2$, $L=\binom n3$, and define

$$
F_n(x,q)=\sum_{k=0}^n\binom nk q^{\binom k2}x^k,\qquad
P(q)=\frac{\operatorname{disc}_x F_n(x,q)}{n^n q^{2L}(1-q)^N}
     =\sum_{j=0}^L p_j q^j.
$$

Extend $p_j$ by zero. Write $R_n$ for the largest $r$ for which all minors through order $r$ of the two-sided Toeplitz matrix $(p_{b-a})_{a,b\in\mathbb Z}$ are nonnegative, allowing $R_n=\infty$.

**Theorem 1.1.** There exist absolute constants $c,C>0$ such that

$$
                     cn\le R_n\le Cn
$$

for all sufficiently large $n$. Through the lower bound, a minor with increasing rows $a_i$ and increasing columns $b_i$ is strictly positive exactly when $0\le b_i-a_i\le L$ for every $i$. All other minors in this range vanish.

Taking order two gives $p_j^2>p_{j-1}p_{j+1}$ simultaneously at all interior indices, for all sufficiently large $n$. This is the large-degree case of [Sokal's 2014 Conjecture 2](https://semflajolet.math.cnrs.fr/wp-content/uploads/2022/03/Sokal-slides-IHP.pdf#page=34). We do not have an explicit threshold. The companion finite checks through $n=64$ leave a gap to that threshold. The full all-degree conjecture and Sokal's Hankel problems remain separate questions.

## Relative estimates

Set $\Delta_r(j)=\det(p_{j+b-a})_{0\le a,b<r}$, $k=\min(j,L-j)$ and $T(s)=\log P(e^s)$. For $0<j<L$ take $T'(s_j)=j$ and $v_j=k/T''(s_j)$. Set $v_0=v_L=1$. Theorem 1.2 gives

$$
1-\frac{\Delta_r(j-1)\Delta_r(j+1)}{\Delta_r(j)^2}
      =(1+o(1))\frac{r v_j}{k+r}
$$

uniformly in the entire band and for $1\le r\le cn$. The paper also gives a relative equivalent for $\Delta_r(j)$ itself. The simplest expression

$$
\Delta_r(j)\sim p_j^r v_j^{\binom r2}
                \prod_{\ell=0}^{r-1}\frac{\ell!\,k!}{(k+\ell)!}
$$

holds uniformly through $n^\beta$ for every fixed $\beta<2/3$. A correction to its logarithm is necessary at order $n^{2/3}$. Sections 10 and 12 give the correction through the full linear range.

## Reading the proof

| Sections | Main step |
| --- | --- |
| 2–3 | Local changes of arrays and a connected-graph expansion bound the Fourier transform away from the saddle. |
| 4–7 | Real root flows, velocity estimates at the closing of the circular gap, and a local Laplacian estimate control complex motion of the zeros. |
| 8–9 | Endpoint bounds and a zero-free disk of radius proportional to $\sqrt n$ in standardized coordinates give uniform saddle estimates. |
| 10 | A finite tridiagonal representation compares the two ends with a negative binomial generating function. |
| 11–12 | A complex contour based on free transport controls the determinant integral, including its exponential correction. |
| 13 | A Plücker identity extends positivity to arbitrary admissible minors. |
| 14 | A bound involving exponential moments at a Fourier zero and a critical Curie–Weiss zero give the upper bound. |
| 15 | Independent arithmetic checks give the first finite orders. |

## Files

* [CHECKS.md](CHECKS.md) explains the computations, assumptions and commands. They require no material from a separate checkout.
* [results.txt](results.txt) records the exact log-concavity and low-order tests from [verify.py](verify.py) and [residues.cpp](residues.cpp).
* [orders.txt](orders.txt) gives the maximal orders for $4\le n\le64$ from [order.py](order.py), including the first negative index at the next order. At $n=64$ the last fully positive order is 20 and the first failing order is 21.
* [SHA256SUMS](SHA256SUMS) lists file digests. Run `sha256sum -c SHA256SUMS` from the checkout to check them on Linux.

The PDF builds with `tectonic minors.tex`. A standard LaTeX installation with the packages listed at the top of the source is also sufficient. Run twice for references.
