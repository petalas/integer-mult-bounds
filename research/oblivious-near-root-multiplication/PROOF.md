# An oblivious refinement of the November 24 multiplier

An oblivious machine here has the same sequence of physical head positions and
the same halting time for every legal pair at a given operand width $n$.
Tape symbols and the finite control state can depend on the operands. The
external contract is the full MSB-first $2n$-bit product, with leading zeros,
in the fixed location used by the November 24 theorem.

## 1. Whole-machine simulation

The global Pippenger–Fischer simulation bounds the time of an oblivious
simulation by $O(T\log(2+T))$ for a run bound $T$. Applied to
$T=n(1+\log n)^{1/2+o(1)}$, this gives an upper bound of order
$n(1+\log n)^{3/2+o(1)}$. Even substituting an endpoint clock for $T$
in that estimate leaves a factor of order $\log n$. It supplies no endpoint
guarantee. This comparison concerns the upper bound certified by the
simulation.
[Pippenger–Fischer, Theorem 2](https://scholarship.claremont.edu/hmc_fac_pub/597/)

## 2. Local fixed-width arithmetic

**Lemma.** For $w\ge1$, two signed words of $w$ magnitude bits can be
multiplied exactly by a fixed finite multitape program in
$O(w^{\lambda})$ time and $O(w)$ visited cells, where
$\lambda=\log_3 5<3/2$. Both the relative head trace and the elapsed
time are determined by $w$. The program returns the full signed
$2w$-magnitude-bit product at a fixed origin and clears its temporary area.

Use sign-magnitude words at the multiplication boundary, with a common
representation of zero. A full scan flags nonzero magnitude. Conversion to or
from signed fixed-point words uses full-width scans and a sign bit in the
control. Conditional negation, comparisons and addition with a carry all use
a fixed number of scans. For example, maintain a carry in the finite state
during a full low-to-high addition, including a scan back to the marked
origin. On negation, use a finite-state pass that complements and adds one,
or copies the operand, in the same direction for the same length. For exact
division by 2 or 3, scan the magnitude from high to low while keeping the
remainder modulo the divisor in the finite control. Emit a quotient bit at
every cell and keep the original sign. Leading zeros and a zero quotient
take the full scan. Internal words use fixed guard bits. Dyadic rounding
can scan the discarded bits, then make a full addition pass with initial
carry equal to the rounding decision. The source's fixed grid and
rounding-error allowance are unchanged.

Set $b=\lceil w/3\rceil$, $B=2^b$ and use three base-$B$ digits
for each magnitude, padded on the left. Their digit polynomials are $A(t)$
and $D(t)$. Evaluate each at $0,1,-1,2,\infty$, where the last value is
the high digit. Each evaluation has magnitude less than $7B$. Allocate
$b+3$ magnitude bits and a sign cell. Recursively multiply the five pairs
with that same width, even if an evaluation is zero. Let
$p_0,p_1,p_{-1},p_2,p_\infty$ be their exact products and $c_i$ the
coefficients of $A(t)D(t)$. Recover them by
```text
c0 = p0
c4 = p∞
c2 = (p1 + p−1)/2 − c0 − c4
u  = (p1 − p−1)/2
v  = (p2 − c0 − 4c2 − 16c4)/2
c3 = (v − u)/3
c1 = u − c3
```
Here $u=c_1+c_3$ and $v=c_1+4c_3$, so all divisions are exact.
The intermediate magnitudes are less than $2^{2b+8}$, using
$|p_2|<49B^2$, $|p_{\pm1}|<9B^2$ and $|c_i|<3B^2$.
Place the five values at their fixed bit offsets and add in an
$O(w)$-bit accumulator. Correct the output sign in a full-width pass.
For $w\le24$, execute schoolbook multiplication with all $w$ partial
product additions over the full accumulator. A zero bit chooses an all-zero
partial word within the same scans.

An implementation keeps a constant number of work tapes and a stack of
fixed-layout frames. At entry the head is at the active frame's marked
origin. Copy each next pair to a child workspace past the active frame and
read the returned product at the child's origin before clearing that
workspace. Store the five returns in fixed slots at the parent. The frame
size, the time of each scan and the push, pop and clear ranges depend on
$w$. Width counters can advance on sequential tapes with amortized
constant overhead, or use delimiters written by those same scans. Each
frame needs $O(w)$ local work, including copying and head returns. One
scan with a position modulo three marks the child width, with fixed
extra cells for the public guards. For
$w>24$, its child width $w'=\lceil w/3\rceil+3$ is at most $w/2$ and
satisfies $w'-6\le(w-6)/3$. Descendant frames therefore fit into a
geometrically bounded common interval, with siblings reusing the same tape
cells. At depth $d$ there are at most $5^d$ frames and each has width
at most $6+(w-6)/3^d$. Their total work through the cutoff is
$O(w^\lambda)$. The complete trace follows by induction on width.
Finally $5^2<3^3$ proves the exponent inequality.

## 3. One candidate

Take a rational $1/2<\rho<\min(1,1/2+\varepsilon)$ in the November 24
fixed-exponent construction. Use $N=2^k$ records of public width
$O_\rho(k)$, with $Nk=\Theta(n)$ and $k=\Theta(\log n)$.
In the candidate program a descriptor, a control mask, and a bucket key
are public if their values are determined by the width and the candidate's
template. Keep those values in tracks distinct from the operands and
numerical data. Physical writes still read and carry the private payload
even on all-zero records. Implement the primitives as follows.

| Stage | What sets the motions | What can depend on the operands |
|---|---|---|
| Input, shape tests and small-length fallback | Read the two marked $n$-bit spans in full. Compute the axis geometry, padding, digit widths and phase tables from $n$. For a failed shape, use full-width schoolbook scans. | Copied input bits and padded digits. |
| Interchange | The split, recursive call list, reserved fields, pencil and repair rows, and the shift wraps depend on the address and template. Park and restore whole named tracks. | Finite-field symbols processed by the pointwise tables. The tables run in the control with the same moves for every symbol tuple. |
| Controlled permutations and CRT | Compute controls from the current address. Mark exceptional positions from the public guards, compute their destination keys from those addresses, and sort by the key alone. Route with one full record per position, including every padded position visited in the published schedule. | The records attached to the keys. |
| Selected Walsh | The selected bits, padding, split, parked rows and children are functions of the public descriptor. A scalar selector reads address columns only. | Fixed-width sums, differences, dyadic scalings and roundings. Use full scans for these operations. |
| Phase, pointwise product and output scaling | Iterate the public short Fourier schedule. Its phase table expansion, phase applications, pointwise products and final scaling have a fixed $O(k)$ word capacity. | Complex values use a constant number of signed word products and additions. Use the lemma for every general word product. |
| Recovery and output | Read coefficients from the prescribed valid addresses. Reverse at the known extent. Write exactly $2n$ bits at a known offset, with any extra high bits skipped by index. | Rounding, carry and the emitted bits. The carry register always uses its full $O(k)$ capacity. |

For the interchange spectral table, the comparison is of the two address
fields, and the interpolating repair chooses from a fixed sign pattern
indexed by that comparison. The finite-field symbols affect values only.
For radix sort, starting and ending bucket counts may be found by scans
whose branches test only the public key bits. This supplies a public
trace even when an exceptional set or a bucket is empty. Controlled
rotations use the current address alone.
Skipping zero values or trimming intermediate words would expose the
payload through the trace. For output, the digit stream has public length
$Sb\ge 2n$ before truncation because $S\ge2\lceil n/b\rceil$. Since the
exact product fits in $2n$ bits, discarding the high positions by index
works even when the operands or the product are zero.

Inside the recursive Walsh body the scalar list is fixed and dyadic, so the
private arithmetic still fits the scan costs already charged at its nodes.
The four-point base uses additions and $1/2$. The general real scaling by
$1/\sqrt{2}$ is used for the optional single-bit entrance of a complete
Walsh layer. Its approximation is prepared from the public precision.
There are $O_\rho(\log(2+k))$ complete layers. The public phase table
expansion constructs fewer than $2N$ coefficients per phase layer.
Including the forward and reverse applications, pointwise multiplication
and output scaling, there are therefore $O_\rho(N\log(2+k))$ general
short-word products. Their total cost is
$$
 O_\rho(Nk^\lambda\log(2+k))
   =O_\rho(n k^{\lambda-1}\log(2+k))=o(n\sqrt{k}).
$$
All use one reused $O_\rho(k)$-cell region per physical word tape.
Copies and fixed arithmetic outside the recursive Walsh body are
$O_\rho(Nk\log(2+k))$. The source precision proof bounds all represented
and temporary word widths by $O_\rho(k)$. Fixed representations and
exact products followed by the same grid rounding preserve the error
and exact carry recovery in that proof. The original linear visited-cell
argument also applies to the unchanged address and Walsh work, since the
frame tapes start at the same origins and each larger stream keeps its
original capacity.

Thus the candidate retains $O_\varepsilon(n(1+\log n)^{1/2+\varepsilon})$
time and $O_\varepsilon(n)$ visited cells, with an oblivious trace at
each width. This keeps the existing upper bound on the movement and Walsh
work. The replacement proof leaves the aggregate endpoint budget there open.

## 4. One machine

Use the effective candidate family and the common-tape serialization in
the November 24 uniformity proof. Serializing tracks, parking a frame and
extracting a role use the public extents from Section 3. The Toom word
routine uses the same fixed set of tapes for every candidate. Candidate
generation reads only the public index and search data. The interpreter
can scan the entire candidate transition list and rewind for every
simulated step. Store the state and scanned symbols in a fixed-size coded
register for that candidate. Compare each table row by a full scan of
its encoding, select its instruction in that register, and then apply
the chosen symbols and head moves to the simulated tapes. The interpreter completes
the table sweep after a row match. The trace of the physical interpreter
depends only on the public candidate description and the simulated
width-only head motions. For fixed candidate index $j$, the description,
comparison cost, and number of physical tapes are constant.

Keep the source's geometric timeout schedule and absolute $O(n)$
fences. For each attempt, the candidate index and number $r$ of chunks
are determined by the round and $n$. Padding to $r\lceil n/r\rceil$
bits, extracting all chunk pairs in fixed order and adding each product
to its prescribed offset use fixed extents. Give the accumulator its
full public width and always scan it when propagating carry. Thus both
halting and any fence or timeout event are public. Erase and rewind the
intervals actually visited at an aborted attempt. Their endpoints come
from the public trace. The schoolbook backup also runs full-width scans,
so stopping at its output keeps the trace public. The earliest success,
the whole trace, and the overall halting time consequently depend only
on $n$.

For each $j$ some fixed power of two $r$ allows every chunk of the
successful attempt to fit in the common fence for sufficiently large
$n$. Its extra chunk selection, accumulation and erasure cost
$O_r(n)$ and it performs $r^2$ calls at width $\lceil n/r\rceil$.
That fixed attempt receives its required time within a constant factor
under the geometric schedule, exactly as in the source. Timeouts may
be arbitrarily numerous as $n$ grows, but every one obeys the same
fixed fences. The bound is for visited cells across all attempts.
Taking the resulting guarantee for each fixed $j$ preserves the
source's single-machine $n(1+\log n)^{1/2+o(1)}$ time bound. The proof allows the constants
to grow with $j$, so reaching the endpoint requires a separate bound.

## 5. Circuit corollary

At a fixed width simulate the oblivious machine on zero operands and
record the head positions and halting time. Replace each transition by
a constant-size Boolean circuit for its state update and the symbols at
its write heads. For each accessed cell pass its symbol to its next
access, even if the transition leaves it unchanged. At termination wire
the last symbol of each prescribed output cell to its output.
Each tape-cell value has at most one such next-use link. Constant
fan-in and fan-out suffice inside each transition block because the
alphabet, number of tapes and state set are fixed. There are
$O(T(n)+n)$ wires. A deterministic generator can simulate the zero run
and find the last-access indices in polynomial time. The common head trace and halting
time let the zero run set the wiring for every operand pair of that width. The generator establishes
polynomial-time uniformity.

## Source and verification scope

The mathematical inputs below are pinned to commit
`92b516ef8e2abf66c3db7aa31438d3010bc7956f`.

- Model and fixed-exponent target. [Introduction](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/intro.tex)
- Finite radix split, spectral comparisons, repair and recursive parking. [Interchange](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/interchange.tex)
- Public guard exceptions, destination keys, stable sort and controlled blocks. [Permutations](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/permutations.tex)
- Fixed dyadics inside the recursion and the optional odd-bit entrance. [Walsh](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/walsh.tex)
- Axes, synchronization, complex word precision and coefficient carry. [Integers](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/integers.tex)
- Effective templates, common tapes and the fenced uniform scheduler. [Uniformity](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/uniformity.tex)

The offline replay checks finite identities, the word schedule and a
two-input adder with a full interpreter table sweep. The all-size
argument uses the written scan and stack construction and the source
bounds for the inherited kernels. Compiling and replaying the full
transition table and proving the endpoint remain open.
