# Toom chunking inside the uniform multiplier's tape fences

The November 24 uniform multiplier uses a quadratic grid of digit products to
fit a candidate inside shared linear-space tape fences. For $r$ chunks, the
same stage can use $2r-1$ full products. The replacement uses $O(n)$ visited
cells and $O(nr\log(2r))$ preparation, reconstruction and tape reset time
when $r^2\lceil\log_2(2r)\rceil\le n$. At fixed $r$, the leading
multiplication work normalized to the unchunked width has factor $2-1/r$ in
place of $r$. This is a scoped fixed-tape construction with a finite
arithmetic replay. It applies at the caller described in [zxv's #8102][pr]
and its [upstream uniformity section][uniformity].

A separate timeout schedule charges a polynomial in the candidate index and
chunk exponent. The fixed-exponent time and linear-space interface alone
cannot establish the square-root endpoint for either chunking method. An
explicit delay wrapper gives a counterexample even with free choice of a
successful attempt.

## Source and scope

The archived candidate was read at
`a739963c682d47b07e949861da58d2a1bcdbc4c6`. Its
`research/nov24-direct-multiplication/source/uniformity.tex` has Git blob ID
`5ea562044e8830c8402f2a61caf8729dd2feb086` and SHA-256
`01abe9c06b665cc3dab92ed7c26851eac9695e7cabe7ff6c3a39757b4d3a871b`.
The source section is published upstream at
`92b516ef8e2abf66c3db7aa31438d3010bc7956f`. Its scheduler supplies the fixed
tape count, candidate generator, shared fences and correct-output test. The
replay needs only the new arithmetic and budget identities. The upstream
source is cited for provenance and is outside its live inputs. The
November 29 [maintainer checkpoint][checkpoint] identifies #8102 as the
outstanding frontier review. Card `uniform-transfer-audit` is used with
a changed scope because its five assumptions concern the older selected
supplier.

## Attempt 1. Replace the quadratic grid

Let $n\ge1$ be the width of both unsigned operands, which may contain
arbitrary leading zeros. Put $r=2^k$, $u=\lceil n/r\rceil$,
$L=\lceil\log_2(2r)\rceil=k+1$ and $B=2^u$. The case $r=1$ is a direct
call at width $n$. For $r\ge2$, require $r^2L\le n$ and set $w=u+rL$.
Thus $u\ge rL$, $w\le2u$, and $B>2r-2$. Pad each operand to $ru$ bits.
Its unsigned base-$B$ digits define $X(t),Y(t)\in\mathbb Z[t]$ of degree at
most $r-1$. The requested answer is $F(B)$ for $F=XY$.

Take $d=2r-2$. At each $t=0,1,\dots,d$, compute $X(t),Y(t)$ by Horner
evaluation and call the candidate on those two unsigned values. Each
fits within $w$ bits since

$$
X(t),Y(t)<2^u r(2r)^{r-1}\le 2^{u+rL}.
$$

The intermediate values at $t\ge1$ are also within this cap. At zero every
intermediate is one digit. The $d+1$ replies are the exact $2w$-bit samples
$F(t)$. Each leaf uses the candidate's ordinary multiplication format.

Let $\Delta f(t)=f(t+1)-f(t)$. Build the triangle of forward differences,
keeping two adjacent rows at a time. Every entry $\Delta^i F(t)$ is nonnegative
since $\Delta$ preserves nonnegative monomial coefficients. It is at most
$F(t+i)$ by induction using the subtraction rule, so $2w$ bits per record
suffice. For $0\le i\le d$, compute $a_i=\Delta^i F(0)/i!$.

The falling factorials $(t)_i=t(t-1)\cdots(t-i+1)$ are monic integer
polynomials with distinct degrees. Changing basis by descending degree
gives integer coefficients. On this basis $\Delta(t)_i=i(t)_{i-1}$ for
$i\ge1$. At zero $(0)_i=0$ for $i>0$ and $(0)_0=1$. Thus the coefficient
of $(t)_i$ is exactly $a_i$, each division is exact and all $a_i\ge0$.

Start at $v=a_d$, then set $v=a_i+(B-i)v$ for $i=d-1,\ldots,0$.
Expanding the product gives $F(B)$. Every factor is positive and all
partial values are at most $F(B)<2^{2n}$. The shifts and products used to
compute $(B-i)v=Bv-iv$ separately use $O(n)$ bits. Write exactly $2n$
bits, including leading zeros.

### Tape and time accounting

A fixed number of tapes holds the padded digit banks, two difference
rows, the $a_i$ bank, the factorial, counters and the arithmetic work.
Records use fixed-width fields or end markers. The candidate's fixed tapes
and program tape stay within the original fences. All bank access below
uses sequential scans with unit head moves.

- **Evaluate and call.** Visit each operand's digit bank from its high end.
  Multiplication by a point of at most $L$ bits uses at most $L$
  shift-and-add sweeps across a $w$-bit field, with the point on a separate
  short tape. The two Horner walks take $O(rwL)$ per point, including
  rewinds. Copy the evaluated words into the call format and append each
  returned sample to its bank in $O(w)$ per call. Clearing visited
  candidate cells and returning heads can be charged $O(n)$ per call
  under the common fences. Keep the generated transition list on its own
  tape for later calls.
- **Take differences and divide.** Stream from the current row into the
  second bank. Keep one old record and subtract it from the next in a
  carry sweep. Rewind both row heads after each row. The $O(r^2)$
  differences and rewinds cost $O(r^2w)$. Advance the factorial by
  multiplying by $i+1$, an $L$-bit integer. The factorial takes $O(rL)$
  bits. In binary long division, maintain the running remainder on its
  own tape. Each of the $2w$ quotient steps scans the remainder and
  divisor and returns those heads home, while the input and output heads
  advance by one bit. This costs $O(wrL)$ per factorial division. The
  $O(r)$ divisions and factorial updates cost $O(r^2wL)$ altogether.
- **Return the result.** Read the $a_i$ bank backwards in order into an
  accumulator. Each update writes one $u$-bit shift, multiplies the
  accumulator by the $L$-bit integer $i$ in shift-and-add sweeps and
  scans for subtraction and addition. A unary $u$-bit ruler controls the
  shift. Allow $O(nL)$ per update including the rewinds. Write the
  $2n$-bit result in one scan.

Counting $n$ uses a binary counter with amortized constant carry cost
per input symbol. Once $n$ is known, the split widths, shift rulers
and padding can be prepared in $O(n)$ time for power-of-two $r$. The
arithmetic counters and row setup fit the sweep bounds. The two row
banks, coefficient bank and scratch take $O(n+rw+rL)=O(n)$ visited cells.
The row tapes always reuse the same prefixes. All other banks have common
absolute intervals of size $O(n)$. The full noncandidate cost is
$O(r^2wL+nrL)=O(nrL)$ since $w\le2\lceil n/r\rceil$.
Cleanup after a timeout can use the visited frontier marks of the
source scheduler, clearing only intervals already entered.

Let $M_j(w)$ bound the instrumented interpreted candidate's time at
width $w$, with constant-time fence and frontier tracking. Let $G_j$
include generation and decoding of $j$ once per attempt. A successful
attempt takes at most

$$
G_j+(2r-1)M_j(w)+O(nrL).
$$

For fixed $j$, choose a fixed power of two $r>2c_j$ where $c_j(w+1)$
bounds the cells visited by the candidate including setup. Eventually the
shape test passes and $c_j(w+1)<n$, so the candidate fits the original
fences. For any fixed $\theta>0$, the oracle term
$(2r-1)w(1+\log w)^\theta$ divided by $n(1+\log n)^\theta$ tends to
$2-1/r$. The grid term $r^2u(1+\log u)^\theta$ divided by the same
quantity tends to $r$. Reset and interpolation are lower order for
fixed $r$. With moving $r$, the explicit $O(nrL)$ term is at most
$O(n\sqrt{\log n})$ when $rL=O(\sqrt{\log n})$.

## Attempt 2. Change the timeout schedule

The source restarts attempts under allowances exponential in the difference
between round number and diagonal index. Keep the restarts and common
fences. For $x\ge1$ let $b(x)=\lfloor\log_2 x\rfloor+1$ and set $b(0)=0$.
In round $s\ge0$, give each pair with $q(j,k)=2(b(j)+b(k))\le s$ at
most $2^{s-q(j,k)}$ steps. Run the schoolbook reserve with allowance $2^s$.
Eligibility checks, generation, preparation and output are part of a
pair's timed attempt. Test the bound on $k$ before constructing $2^k$,
using the shared $n$ counter. Only completed attempts emit an answer.

There are $2^{a-1}$ positive indices of bit length $a$. Thus
$\sum_{j\ge1}2^{-2b(j)}=1/2$ and $\sum_{k\ge0}2^{-2b(k)}=3/2$.
Ordinary clocks in one round total at most $3\cdot2^s/4$.
Enumerate pairs by bit-length shells. At most $(s+1)^2 2^{s/2}$
pairs are eligible, and decoding each, advancing the shell counters
and starting its clock take $\operatorname{poly}(s+1)$ steps per pair.
That extra enumeration and clock setup cost is $O(2^s)$. Once running,
the low-end binary countdown and frontier cleanup add amortized
constant overhead per executed step. All rounds through completion
therefore cost $O(2^s)$ plus the one-time $O(n)$ setup. The schoolbook
reserve gives $s=O(1+\log n)$, and the clocks and indices occupy
$O(s+1)$ cells on absolute intervals shared across rounds.

If an admissible pair completes in $t\ge1$ timed steps, round
$q(j,k)+\lceil\log_2 t\rceil$ allows it to finish. Since
$2^{q(j,k)}\le16(j+1)^2(k+1)^2$, the fixed machine can use that
pair at total cost $O(n+(j+1)^2(k+1)^2t)$, uniformly in the pair.
For fixed $j$ and fixed $r=2^k>2c_j$, a bound
$M_j(w)\le C_jw(1+\log w)^{\theta_j}$ transfers with leading oracle work
bounded by $(2-1/r)C_j$ before timeout and clock costs. The
candidate's exponent $\theta_j$ still appears in its bound.

### Why the stated interface does not give the endpoint

Take any correct generated family with the source's fixed tape count,
$O_j(w)$ space and $O_j(w(1+\log w)^{\theta_j})$ time for
$\theta_j>1/2$. Prefix each candidate by a deterministic delay on its
own call width $w$. For $h(w)=b(b(w))$ and
$a(w)=2^{\lfloor(h(w)-1)/2\rfloor}$, make $a(w)h(w)$ complete scans
of an operand, restoring the head each time. Use a fixed number of extra
tapes, a binary loop counter and the same width count. This takes
$\Theta(w a(w)h(w))$ time and $O(w)$ additional visited space.
Since $a(w)=\Theta(\sqrt{1+\log w})$ and
$h(w)=\Theta(1+\log(1+\log w))$, the delay fits the same per-candidate
upper bound for every fixed $\theta_j>1/2$. It preserves the result and
the existence of a fixed admissible power-of-two chunk count.

If $z\ge\sqrt n$, then $b(n)\le2b(z)$, $h(n)\le h(z)+1$ and
$a(n)\le2a(z)$. Thus $a(z)h(z)\ge a(n)h(n)/4$.
In every admissible Toom split, $r\le\sqrt n$, $w\ge u\ge\sqrt n$
and $(2r-1)w\ge n$, so the scans alone cost
$\Omega(n a(n)h(n))$. In the original grid, for $r\le\sqrt n$
use $u\ge\sqrt n$ and $r^2u\ge n$. For $r>\sqrt n$,
$r^2u\ge nr>n^{3/2}$ already gives the required order from the scans.
A schoolbook reserve that scans one operand for each digit of the other
takes quadratic time on two all-ones inputs. The lower charge therefore
holds for any successful route of these callers with the delayed family,
even if a successful pair is selected without running any other attempt.
This is a counterexample to the abstract interface implication. The
actual costs of the candidate templates in #8102 remain open.

### A sufficient quantitative target for direct selection

One way to avoid a moving pair's timeout charge is to choose it directly.
For example, suppose one could certify constants $A\in\mathbb Z_{\ge1}$
and $C>0$ with $c_j,G_j\le2^{Aj}$ and

$$
M_j(z)\le Cz(1+\log z)^{1/2+1/(j+2)}
$$

at the call widths used below, with the same $C$ for every $j$.
Let $t=b(b(n))$, take $j=\max(1,\lfloor t/(4A)\rfloor)$ and choose
$r=2^{Aj+2}$. Eventually $r=O((1+\log n)^{1/4})$, so the shape
test holds and $rL=o(\sqrt{\log n})$. Also
$c_j(w+1)\le n/4+o(n)$, and $\log_2(1+\log w)/(j+2)$ is bounded.
Since $(2r-1)w=O(n)$, the direct attempt then has
$O(n\sqrt{\log n})$ time and $O(n)$ visited cells. The clock does not
need to try other pairs. A finite cutoff for the inequalities can be
built into that hypothetical machine, with schoolbook multiplication
below it. The fixed-exponent source bound does not provide these
uniform constants or certify them at the moving call widths.

## Replay

Run from the repository root.

```sh
python3.12 -B scripts/research_package.py --package research/fenced-toom-uniformity
python3.12 -B scripts/check_research_commit.py --package research/fenced-toom-uniformity --check-source-history
```

The registered normal and optimized runs use exact integers to check 1,739
products with boundary-width, padded and all-ones cases, five rejected
shapes, a nonintegral difference control, 65 round budgets and 545 delay
inequalities. Python arithmetic is the leaf oracle in that replay. The
all-width movement and space claims follow from the written sweep counts.
The package supplies neither a literal transition table nor a new complete
multiplication clock.

Local runs used CPython 3.12.15 on macOS 27.0.1 arm64.

## Open next questions

- Can the generated source templates give a uniform bound on
  $M_j(w)/(w\sqrt{1+\log w})$ for parameter choices that fit their space
  and setup budgets? Extract all three bounds on one adjustable
  interchange or Walsh template. The scheduler needs an admissible
  normalized cost at this step.
- Can the caller select an admissible pair from a setup and space
  certificate without paying its timeout share? Start with a generator
  that returns a conservative visit bound with its transition list.
  A certificate also needs a time bound accurate enough to choose
  among fitting candidates.

Produced by Nick Petalas. The change uses classical Toom
evaluation/interpolation and the published construction in [zxv's #8102][pr].
Jerry Chen's [short-product controller][word] applies Toom-3 to the small
pointwise arithmetic within a different caller. This package uses variable
power-of-two chunk counts at the outer uniform scheduler. Apache-2.0.

[pr]: https://github.com/CrocSwap/integer-mult-bounds/pull/8102
[uniformity]: https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/uniformity.tex#L158-L214
[checkpoint]: https://github.com/CrocSwap/integer-mult-bounds/blob/80ed882d2a2352529f5be06672459cedf856c1eb/docs/research/pr-intake-checkpoint.json#L1882-L1899
[word]: https://github.com/CrocSwap/integer-mult-bounds/blob/80ed882d2a2352529f5be06672459cedf856c1eb/research/numerical-tape-overhead/proof/word-toom.md
