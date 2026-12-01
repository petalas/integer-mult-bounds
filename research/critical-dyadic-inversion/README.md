# Critical-width inversion modulo a power of two

A linear-time fixed-tape algorithm for the promise below exists if and only
if exact integer multiplication has worst-case time
$O(n\sqrt{1+\log_2 n})$ on one fixed multitape machine. The two reductions
each use one call. The proof also gives a sharp threshold on either side of
the critical logarithmic width and a state lower bound for one particular
carry-stream implementation. This is a scoped time-equivalence theorem.
The critical linear-time algorithm and a new multiplication bound remain open.

## Promise and reduction to a short square

Write $L(m)=\lfloor\log_2 m\rfloor+1$ for $m\ge1$. For a fixed positive
rational $\alpha$, define
$$
D_\alpha(m)=\left\lfloor m/L(m)^\alpha\right\rfloor,\qquad
s=\left\lceil(m-D_\alpha(m))/2\right\rceil,\qquad d=m-2s.
$$
Use the widths for which $D_\alpha(m)\ge2$ and $3s\ge m$.
These conditions hold eventually. At the finitely many other widths the
problem accepts every odd input. The input is an $m$-bit integer
$A\equiv1\bmod 2^s$ with leading zeros allowed and the answer is the
$m$-bit representative $U=A^{-1}\bmod 2^m$. Use contiguous high-bit-first
words in the fixed multitape model of the November 24 manuscript. The length
determines the modulus and the promise, with $\alpha$ fixed in the program.

Put $b=A-1=2^s z$. Since $b^3=0\bmod 2^m$,
$$
U=1-b+2^{2s}(z\bmod 2^d)^2\pmod{2^m}.
$$
This follows by multiplying by $1+b$ and by observing that the quadratic
term only needs its bottom $d$ bits. Equivalently,
$U+b-1\bmod 2^m=2^{2s}(z^2\bmod 2^d)$. Thus the inverse and the truncated
square convert into each other with $O(m)$ tape work, including the scans
that extract and place the $d$-bit window. Given a fixed multiplier taking
$T(d)$ time on $d$-bit operands, the inversion takes $O(m+T(d))$ time.
The finitely many exceptional widths can use a finite table. A multiplier
visiting $O(d)$ cells gives an inverter visiting $O(m)$ cells.

For the tape charge, copy or reverse a word by a forward scan followed by a
backward scan. Shifts and truncation are copies between marked intervals. The
signed terms use a constant number of low-to-high carry or borrow scans,
dropping any overflow at bit $m$. Count lengths by incrementing a binary
counter with its head at the low end. The total number of carries and head
returns over $m$ increments is $O(m)$. If $\alpha=a/c$, compute $D$
by finding the greatest integer $D$ with $D^c L(m)^a\le m^c$. Binary
search and schoolbook arithmetic on $O_\alpha(\log m)$-bit counters cost
a fixed polynomial in $\log m$, hence $O_\alpha(m)$. An interval of
specified length can be marked with one monotone count or countdown. The
calls use a fixed collection of named tapes. Put a marked origin on a
separate track of each tape used by a subroutine, so its initial alignment
and any final head return cost at most a constant times its running time.

## Attempt 1. Finish with a single carry scan

After the linear term $1-b$, one Newton update with $2-A(1-b)=1+b^2$
gives the right answer modulo $2^m$. It requires the quadratic window
above. Dropping the quadratic update fails already on $A=1+2^s$ whenever
$d>0$.

A synchronized scan from the low end cannot replace the update with a
bounded-state carry rule. In this model the scanner reads one input bit and
commits one output bit per position. Its future depends only on its state
and the remaining input, with no readable output or revisitable work tape.
Fix a width with $s\ge d-1$, $3s\ge m$, and $d\ge3$, as holds at all
sufficiently large widths in the stated promise. Set $t=d-1$ and take
inputs $1+2^s z$ with $0<z<2^t$ and $z\equiv1\bmod4$.
At the cut after $s+t$ bits, the remaining input is all zeros. The output
suffix, interpreted as an integer, is
$$
(-1+2^{s-t}z^2)\bmod 2^{m-s-t}.
$$
Indeed, $1-2^s z$ is strictly between $-2^{s+t}$ and $0$.
Equality of two such suffixes forces $z^2=w^2\bmod 2^d$. For both
$z,w\equiv1\bmod4$, their sum has exactly one factor of two, so
$z=w\bmod 2^{d-1}$, and the chosen range gives equality. There are
$2^{d-3}$ different suffixes. The scan therefore needs at least $d-3$
bits of state at this cut. This bound applies to the stated streaming
model, which excludes work-tape revisits available to general multitape
machines.

## Attempt 2. Try to simplify the short square by restricting its inputs

The promised inverse accepts a packed operand whose quadratic term
contains an arbitrary multiplication. On two $n$-bit inputs $x,y$,
choose a width $m$ with $d\ge4n+2$ and $3s\ge m$. Put
$$
j=2n+1,\qquad z=x+2^j y,\qquad A=1+2^s z.
$$
Here $z<2^{3n+1}\le2^d\le2^{m-s}$, so $A$ fits.
From the inverse, extract
$$
Q=\frac{(U+(A-1)-1)\bmod 2^m}{2^{2s}},
\qquad
xy=\left\lfloor Q/2^{2n+2}\right\rfloor\bmod 2^{2n}.
$$
The first expression is $z^2\bmod 2^d$. In
$z^2=x^2+2^{2n+2}xy+2^{4n+2}y^2$, the first term lies strictly below
the requested bit interval and the last starts above it. The modular
truncation keeps the full interval. One-bit-shorter spacing without a
correction is insufficient. For example, $x=0,\ y=1,\ j=2n$ puts a bit
of $y^2$ inside the requested $2n$ low product bits after extraction
at $j+1$.

For $\alpha=1/2$, let $t_0=\lceil\sqrt{L(n)}\rceil$ and use $m=512nt_0$.
$L(m)\ge10$, which gives $D_{1/2}(m)\le m/3$ and $3s\ge m$.
Moreover $L(m)\le9+t_0^2+t_0\le11t_0^2\le16t_0^2$, so
$d\ge128n-1\ge4n+2$. The preparation and extraction are the same
fixed-tape operations as in the forward reduction, costing $O(m)$.
The inversion's clock contributes $I(m)$, for total $O(m+I(m))$.
All length computations are effective and $m=\Theta(n\sqrt{1+\log n})$.

## Consequences for the endpoint

At $\alpha=1/2$, $d=\Theta(m/\sqrt{1+\log m})$. An endpoint multiplier
gives $T(d)=O(d\sqrt{1+\log d})=O(m)$. A linear-time inverter at this
width gives an endpoint multiplier by the explicit padded reduction. This
reverse reduction visits $O(m)=O(n\sqrt{1+\log n})$ cells. Obtaining a
reverse reduction with $O(n)$ visited cells is a separate question.

- For fixed rational $\alpha>1/2$, the November 24 multiplication theorem
  supplies a linear-time inverter with linear visited space. Choose any fixed
  $0<\varepsilon<\alpha-1/2$ and apply its multiplier to the short window.
- For $0<\alpha<1/2$, the short square gives
  $O_\varepsilon(m(1+\log m)^{1/2-\alpha+\varepsilon})$ for each fixed
  $\varepsilon>0$. Under variable-count Weak ETH the manuscript's
  multiplication lower bound gives a matching fixed-exponent barrier. Use
  $m=Cn\lceil L(n)^\alpha\rceil$ for a sufficiently large fixed integer
  $C$. The ratio $L(m)/L(n)$ tends to one, hence eventually $d\ge4n+2$
  and $3s\ge m$. Pad directly and handle finitely many small inputs in
  the program. Its cost on the reduction widths is $O(m+I(m))$, while
  the multiplication lower bound is
  $\Omega(n\sqrt{1+\log n})$. Since $m=o(n\sqrt{1+\log n})$,
  the inverter has worst-case cost
  $\Omega(m(1+\log m)^{1/2-\alpha})$ along these widths.
  This excludes a uniform linear-time inverter in the wider promise.
- At the critical width the November theorem gives a single inverter in
  $O_\eta(m(1+\log m)^\eta)$ for every fixed $\eta>0$.
  Its linear-time status is exactly the time endpoint described above.

## Reproduce

From the repository root, run:

~~~sh
python3.12 -W error -B scripts/research_package.py --package research/critical-dyadic-inversion
python3.12 -B scripts/check_research_commit.py --package research/critical-dyadic-inversion --check-source-history
~~~

The finite replay compares the formula and the packed extraction with an
independent modular-inverse oracle. It checks the distinguishable suffix
count, the width inequalities, and failure when the quadratic term or one
guard bit is removed. The proof above supplies the all-width assertions.
The tape costs follow from the written reductions.

## Open next questions

- Can the critical inverter be implemented with an $O(d)$-cell writable
  work region and virtual read-only padding? A first step is to show how a
  particular fixed-tape caller crosses the padded gaps in amortized linear
  time without storing every padded cell. This matters for transferring
  linear visited space to the multiplier.
- Can a near-critical multiplier improve the inverter's excess beyond
  $m$ quantitatively? Start with a concrete all-width running-time envelope
  on the $d$-bit square and pass it through $O(m+T(d))$.
  An upper bound for each fixed epsilon alone gives no rate.

## Credit and source

Produced by Nick Petalas. Apache-2.0.
The neighboring exact arithmetic applications and near-endpoint bounds come
from the November 24 manuscript. [Upper and lower theorem statements](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/intro.tex)
and [uniformity and exact arithmetic](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/uniformity.tex).
[HansBrende's #8100](https://github.com/CrocSwap/integer-mult-bounds/issues/8100)
and [zxv's #8102](https://github.com/CrocSwap/integer-mult-bounds/pull/8102)
identify the exact arithmetic context and the open multiplication endpoint.
The nearby one-call results recover a product from a square-root window or
from a fixed-dividend remainder. The inverse here is a modular reciprocal of
a variable residue with a fixed power-of-two modulus. [#8112](https://github.com/CrocSwap/integer-mult-bounds/pull/8112)
and [#8123](https://github.com/CrocSwap/integer-mult-bounds/pull/8123).
The use of the Newton update for modular reciprocals is classical. See
[Brent and Zimmermann, Modern Computer Arithmetic, §2.5](https://maths-people.anu.edu.au/~brent/pd/mca-0.5.pdf).
