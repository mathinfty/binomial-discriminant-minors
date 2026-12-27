# Reproducing the finite computations

The analytic theorems in [the paper](minors.pdf) are independent of these computations. The programs use no network access. The only inputs are the displayed range and a requested order.

## Running the programs

Use GCC with a 64-bit target and unsigned 128-bit arithmetic, and Python 3.11 or later. Build with assertions enabled. In the repository directory on Linux, run

```sh
g++ -std=c++17 -O3 residues.cpp -o residues
python3 -B verify.py 3 4 7 10 14
python3 -B verify.py > new-results.txt
diff -u results.txt new-results.txt
```

The full run uses many large integers. Installing `gmpy2` in the Python environment speeds it up. The second computation requires `python-flint` and was tested with version 0.9.0, which includes Arb real ball arithmetic.

```sh
python3 -B order.py 4 7 10 14
python3 -B order.py > new-orders.txt
diff -u orders.txt new-orders.txt
```

For Windows use the executable name `residues.exe` in the build and `py -3.11` to launch Python. Both programs print the data to standard output. Timings go to standard error. Compare text by lines to allow for Windows line endings. Run without `-DNDEBUG`, Python `-O` or `PYTHONOPTIMIZE`.

## Reducing the degree of a resultant

Write $n=2m+e$ with $e\in\{0,1\}$, $N=\binom n2$, $L=\binom n3$, and $z=u^2$. For the ordinary binomial deformation in Section 1, set

$$
Q(X)=\sum_{j=0}^n \binom n j u^{j(n-j)}X^j
     =X^m(1+X)^e R(X+X^{-1}).
$$

The polynomial $R$ is monic of degree $m$. For $e=0$, express the paired monomials $X^j+X^{-j}$ in $t=X+X^{-1}$ using initial values $2,t$ and recursion $V_{j+1}=tV_j-V_{j-1}$. Count the middle term only once. For $e=1$, use the initial values $1,t-1$ for $(X^{j+1}+X^{-j})/(X+1)$ and the same recursion.

If $R(t)=\prod_i(t-a_i)$, the quadratic factors $X^2-a_iX+1$ have discriminants $a_i^2-4$ and pairwise resultants $(a_i-a_j)^2$. The extra factor at $-1$ contributes $R(-2)^2$ in odd degree. Thus

$$
\operatorname{disc}_X Q=R(2) R(-2)^{1+2e}\operatorname{Res}(R,R')^2.
$$

Scaling $X$ as in Section 3 gives

$$
z^L P(1/z)=\frac{(-1)^N\operatorname{disc}_X Q}{n^n(1-z)^N}.
$$

The signs of the Euclidean resultant steps disappear on squaring. In the generic step with degrees $k+1,k$ and remainder degree $k-1$, take out the square of the leading coefficient of the divisor before continuing. When a leading coefficient vanishes, the code redoes that point with a general Euclidean algorithm using the actual degrees.

## Modular evaluation and reconstruction

* `residues.cpp` chooses the least power of two $B>L$ and distinct trial-division primes $2^{30}<p<2^{31}$ congruent to $1$ modulo $2B$. At a quadratic nonresidue $g$ it sets $h=g^{(p-1)/(2B)}$. The points $u_i=gh^i$ for $0\le i<B$ give $z_i=g^2(h^2)^i$. The program checks that $h^2$ has order $B$ and that $g^{2B}\ne1$, so no denominator vanishes.
* An inverse number-theoretic transform in $h^2$ followed by division by $g^{2j}$ recovers coefficient $j$ modulo $p$. All entries above degree $L$ must vanish. The constant term of this reciprocal polynomial must be one, and its value at one must be $H=\prod_{a=1}^{n-1}a^a$.
* For modular multiplication the reciprocal is $\lfloor(2^{64}-1)/p\rfloor=\lfloor2^{64}/p\rfloor$. The high half of the unsigned 128-bit product gives a quotient at most one too small. A single subtraction suffices since $2p<2^{32}$.
* The [positivity theorem](https://github.com/mathinfty/binomial-discriminant/blob/c79191b747511775dcb8e4ac553193c75d0ec406/positivity.pdf) and $P(1)=H$ bound each integer coefficient between zero and $H$. `verify.py` uses a product of primes strictly greater than $H$ and takes the canonical nonnegative representatives. It checks positivity, the sum, and both endpoints, then reverses the list to increasing powers of $q$. It checks the empirical identities for the mean $L/4$ and variance $L(n+6)/48$ at $q=1$. The computations do not use these two identities for reconstruction.
* At $q=-1$ for every $n$ in `results.txt`, a separate fraction-free Sylvester determinant checks the original discriminant without the reciprocal transformation. Through $n=10$ the same check also runs at all integers from $2$ through $L+2$, enough to determine the entire polynomial.
* In both files the SHA-256 digest is for the concatenation of all coefficients in **ascending** degree, each in lowercase hexadecimal without a prefix, followed by one ASCII line feed, including the last.

## Checking the minors

For $\Delta_r(j)$ in Section 1 we use $\Delta_0=1$, $\Delta_1(j)=p_j$ and

$$
\Delta_{r+1}(j)\Delta_{r-1}(j)=
\Delta_r(j)^2-\Delta_r(j-1)\Delta_r(j+1).
$$

At the endpoints use $\Delta_r(j)=p_j^r$. The recursion is used only while the divisor is strictly positive. At every order a positive sign at every $0\le j\le L$ certifies positivity of all admissible consecutive minors at that order. Section 13 extends these checks to arbitrary admissible minors.

1. [results.txt](results.txt) uses exact integer arithmetic, with exact division checked on each interior step. The default limit is order 8. At each $n$ the run stops at the first order with a nonpositive minor or the requested limit. The columns record $n$, $L+1$, the number of primes, the digest, the first index minimizing $1-p_{j-1}p_{j+1}/p_j^2$ over interior indices, the last fully positive order tested, and the first failing index in the next tested order. A dash denotes an empty set or no failure through the limit. The minimum is compared by cross multiplication. Several determinants in each order are rechecked by Bareiss elimination. The log-concavity check includes all 676,978 interior positions for $3\le n\le64$.
2. [orders.txt](orders.txt) uses the same integer coefficients with outward-rounded real balls. It increases precision and restarts whenever a sign cannot be certified. All signs through the first order containing a negative minor were decided, including **all** indices at that order. The columns give $n$, $R_n$, the first negative index at order $R_n+1$, the number of negative indices at that order and the coefficient digest. Each first negative minor was rechecked by exact Bareiss elimination. For $4\le n\le64$ this checks 11,734,979 positions of orders at least two, of which 2,058 were negative. At $n=3$ the polynomial is $3+q$, giving a bidiagonal totally nonnegative matrix and $R_3=\infty$.

The gap between the explicit finite range and the unspecified large-degree threshold remains open.
