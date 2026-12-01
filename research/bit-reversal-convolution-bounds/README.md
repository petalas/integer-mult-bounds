# Tape reductions for bit reversal

Let $N=2^h$, $h\ge2$, and let $b_h(i)$ reverse the $h$ bits of $i$.
The input is an array of $N$ independent symbols. The output at position $i$
must be the input at $b_h(i)$. Harvey and van der Hoeven ask whether this
permutation can be reduced to integer multiplication. The target here is a
constant number of calls on $O(N)$ bits with $O(N)$ preparation and readout.
Such a reduction would transfer a square-root logarithmic multiplication bound
to bit reversal. The results below are scoped proofs for three reduction
models. The general reduction and the multiplication endpoint remain open.
[Permutation question, §7.2](https://arxiv.org/html/2503.22848v1#S7.SS2) ·
[Frontier proposal #8102](https://github.com/CrocSwap/integer-mult-bounds/pull/8102)

## 1. Transpose followed by ordered compaction

A single rectangular transpose, with input placed in row order and output read
in column order, needs exactly $N^2/4$ cells. Padding can be placed at any
addresses. Each symbol occupies one cell, and both scans preserve order among
occupied cells.

Write $M=N/2$. For $0\le r<M$, $b_h(2r)=b_{h-1}(r)$ and
$b_h(2r+1)=M+b_{h-1}(r)$. There is a descent at every odd index except $N-1$
and an ascent at every even index. Input symbols in a row must appear in the
same relative order in the output, since their column indices increase.
Each of the $M-1$ descents in the input-to-output map therefore requires a row
boundary. Bit reversal is its own inverse, so the same argument requires $M$
columns. These bounds are attained by placing input $i$ at row
$\lfloor i/2\rfloor$ and column $\lfloor b_h(i)/2\rfloor$. A row's two columns
are distinct and increasing. A column's two rows are distinct and increasing
by the same argument for the inverse. Both scans read the desired orders.

An alternative keeps linear storage by doing smaller contiguous reversals
around a transpose. Split the address into $x$ of width $p$ and $y$ of width
$q$. Reverse $y$ inside each contiguous row, transpose the fields, then reverse
$x$ inside each resulting row. The path is
$(x,y)\to(x,b_q(y))\to(b_q(y),x)\to(b_q(y),b_p(x))$.
With arbitrary positive splits down to width one, each record passes through
exactly $q-1+1+p-1=h-1$ transpose occurrences by induction. A serial schedule
issuing each occurrence with a separate full-volume read and write spends
$\Omega(Nh)$ transitions on transfers. This count allows unequal splits and
excludes fusion across occurrences.

## 2. Carry-free product with ordered coefficient readout

Let $X(z)=\sum_{i=0}^{N-1}x_i z^i$ have independent coefficients, and multiply
by one fixed polynomial $C(z)$ over a field. Select output coefficients at
strictly increasing powers $t_0,\ldots,t_{N-1}$. For any permutation $\pi$ of
$[0,N)$ from output positions to input positions, the minimum degree of a
multiplier that produces $x_{\pi(j)}$ at $t_j$ is

$$
D(\pi)=\sum_{\pi(j)>\pi(j+1)}
          \max\{\pi(j)+1,\ N-\pi(j+1)\}.
$$

Allowing fixed nonzero scaling at selected outputs gives the same minimum.
The coefficient at $t_j$ sees the taps of $C$ in $[t_j-N+1,t_j]$.
Exactly one tap in this window is nonzero, at $d_j=t_j-\pi(j)$.
Both window endpoints increase. If $d_{j+1}<d_j$, the next tap would lie
inside the current window. Equal taps require a strict ascent in $\pi$.
When consecutive taps differ, $d_{j+1}$ lies above $t_j$ and $d_j$ below
$t_{j+1}-N+1$. Thus $d_{j+1}-d_j\ge\max\{\pi(j)+1,N-\pi(j+1)\}$.
Every descent pays the stated gap.

For equality, start at tap zero, keep it throughout each increasing run
and add the minimum gap at each descent. Give the taps coefficient one
and read at $t_j=d_j+\pi(j)$. Within a run the reads increase. At a descent,
the gap puts the new tap above the last read of the old run. It also puts
the old tap below the first window of the next run. These endpoint tests
exclude all other taps throughout each run.

For bit reversal the exact degree is

$$
D(b_h)=(19N^2-36N-16)/48.
$$

The $M-1$ descents charge $M$ each plus $S_{h-1}$, where

$$
S_m=\sum_{r=0}^{2^m-2}\max\{b_m(r)+1,2^m-b_m(r+1)\}.
$$

For $m\ge2$, put $U=2^{m-1}$. The even terms sum to
$\sum_{b=0}^{U-1}\max\{b+1,U-b\}=3U^2/4+U/2$.
The odd terms sum to $(U-1)U+S_{m-1}$ by the even/odd reversal identity.
With $S_1=1$ this gives $S_m=(7\cdot 2^{2m}-6\cdot 2^m-4)/12$.
Adding $M(M-1)$ proves the formula. The attaining taps are at least $M+1$
apart, so each coefficient of a bit input times this multiplier is at most
two. Base four gives an integer instance with no carries anywhere. The last
selected power is $N-1+D(b_h)$.

For a serial composition on complete arrays, suppose every call produces a
permutation by this readout. Write $R_i$ for the number of increasing runs of
its permutation. Each descent costs at least $N/2$ in tap span. Within an
increasing run of the inner map, the output indices cross the run boundaries
of the outer map in order. The composition therefore has at most the product
of the run counts. Bit reversal has $N/2$ runs, so
$\sum_i(R_i-1)\ge\log_2(N/2)$, using $R_i\le2^{R_i-1}$. The sum of the
paid spans is at least $(N/2)(h-1)$. This order is attained by stable binary
partitions. Each has two increasing runs and uses $O(N)$ coefficient
positions. Partition by address bits from the second-highest to the lowest
to obtain reversed priority order. The bound counts dense coefficient
positions, including gaps. When the calls emit those positions, it also
bounds the time for that emission.

## 3. Contiguous products with arbitrary linear intermediates

Each gate convolves with any fixed coefficients over a field and keeps a
contiguous window. Its matrix is Toeplitz, $A_{ij}=c_{i-j}$, where a window
offset is absorbed into $c$. The circuit can branch and combine equally sized
vectors with scalar coefficients constant across positions. Intermediates
can be arbitrary linear maps of the input. Bit reversal needs at least

$$
\frac{N-2^{\lceil h/2\rceil}}2
$$

Toeplitz gates in this model. This also holds with invertible diagonal input
and output scalings, or if the circuit returns any nonzero weighted reversal.

Let $S_we_i=e_{i+1\bmod w}$. In $S_m A-A S_n$ for an $m$-by-$n$ Toeplitz
matrix, only the first row and last column can be nonzero. Its rank is at most
two. For a product,

$$
S_c BA-BA S_a=(S_cB-BS_b)A+B(S_bA-AS_a).
$$

For a circuit, apply this equation at each gate and add differences at
each sum. Hold the ordinary signal at each gate fixed and inject the gate's
shift difference applied to that signal. All later operations are linear,
so the output difference is the sum over gate contributions. Propagating one
contribution through all downstream branches is one linear map. Each
Toeplitz gate contributes rank at most two even with fan-out.

For the bit-reversal matrix $P$, $\operatorname{rank}(S_NP-PS_N)$ is the
rank of $F_h-I$, where $F_h=S_N^{-1}P^{-1}S_NP$. A permutation with $c$
cycles has rank $N-c$ after subtracting the identity, since its kernel
consists of vectors constant on each cycle. For a weighted reversal $J$,
$(JS_N)^{-1}(S_NJ)$ has the same permutation support as $F_h$. Each cycle
contributes at most one kernel dimension over any field.

The permutation $F_h$ increments from the most significant bit and then
decrements from the least significant bit, modulo $2^h$. Write $a u b$
for a word with first and last bits $a,b$ and a middle word $u$ in $[0,H]$,
where $H=2^{h-2}-1$. On the middle word, let $L$ increment from its most
significant end and $R$ decrement from its least significant end, modulo
$H+1$. Inspecting the carries gives the following paths.

- $0u1\to1u0\to0(RL(u))1$ for $u<H$. The fixed cycle of $RL$ at $H$
  instead gives $0H1\to1H0\to0\,0\,0\to0H1$.
- For $u>0$, $0u0\to1(u-1)1\to0(LR(u))0$. The permutation $LR$ is
  conjugate to $RL$ and fixes zero. These paths lift all its cycles
  except the fixed cycle at zero, already accounted for in the first path.
- $1H1$ is fixed.

If $c_h$ is the cycle count, then $c_h=c_{h-2}+(c_{h-2}-1)+1=2c_{h-2}$.
The empty word gives $c_0=1$ and the one-bit word gives $c_1=2$. Hence
$c_h=2^{\lceil h/2\rceil}$.

### Periodic coefficient spacing

A serial product may also use matrices $A_{ij}=c_{\beta_i-\alpha_j}$.
Within the input mask let $\alpha_{i+p}=\alpha_i+U$ whenever both indices
exist. Within the output mask let $\beta_{i+q}=\beta_i+V$. The positive
integers $p,q$ are the index periods and $U,V$ the corresponding coefficient
displacements. This includes uniform strides with $p=q=1$ and permits any
pattern of gaps within one period. Suppose all $qU$ and $pV$ in the chain
are at most $B$. For $B\ge2$, a product of $g\ge1$ such gates that gives
bit reversal satisfies $N\le6B^{2g}$.

At boundary $j$ use the cyclic shift by
$r_j=(\prod_{i\le j}q_iU_i)(\prod_{i>j}p_iV_i)$.
For gate $j$, the input shift is a multiple of $p_j$ and the output shift
is a multiple of $q_j$. The two shifts have the same displacement
$U_jr_{j-1}/p_j=V_jr_j/q_j$ in coefficient space. The two shifted matrix
entries thus agree outside the first $r_j$ rows and last $r_{j-1}$ columns.
The shift difference has rank at most $r_j+r_{j-1}$. If a shift exceeds a
dimension, the bound follows from that dimension. The composed difference
has rank at most $2gB^g$.

For $1\le s,r<N$, the rank of $S_N^rP-PS_N^s$ is at least $(N-2rs)/2$.
The same holds for a weighted reversal. A fixed point of the relative
permutation requires $b_h(i+s)=b_h(i)+r\bmod N$, with $i+s$ taken modulo
$N$. Adding $s$ toggles bit $\nu_2(s)$. Adding $r$ to $b_h(i)$ must then
toggle bit $h-1-\nu_2(s)$. This requires crossing a multiple of
$2^{h-1-\nu_2(s)}$. There are $2^{1+\nu_2(s)}$ such boundaries around the
cycle and at most $r$ starting positions per boundary. Thus at most $2rs$
points are fixed. All other cycles have length at least two. Set
$r=r_g,s=r_0$ and combine ranks to get $N\le2B^{2g}+4gB^g\le6B^{2g}$,
since $g\le B^g$. If an endpoint shift is at least $N$ then $B^g\ge N$
and the last inequality holds directly. This extension concerns a serial
chain, since different circuit paths may impose different shift ratios.

The rank bounds count gates under the specified coefficient-window
contracts. Data-dependent multipliers, aperiodic gaps and intervening
position-dependent diagonals are outside those contracts.

## Reproduce

From the repository root, with CPython 3.12 and full Git history:

~~~sh
python3.12 -B scripts/research_package.py --package research/bit-reversal-convolution-bounds
python3.12 -B scripts/check_research_commit.py --package research/bit-reversal-convolution-bounds --check-source-history
python3.12 -I -W error -B research/bit-reversal-convolution-bounds/verify.py
python3.12 -I -W error -O -B research/bit-reversal-convolution-bounds/verify.py
~~~

The finite replay checks both ordered scans of the rectangles, minimum
degree by exhaustive tap enumeration for short permutations, the general
witness through length seven, base-four products, the reversed-odometer
cycle census, periodic masks and exact ranks over small prime fields.
Local execution used CPython 3.12.15 on macOS arm64. The replay uses
bounded instances, no third-party libraries and no disk output. The proofs above
give the all-size statements. Tape execution and formal kernel review
remain open.

## Open next questions

- Determine whether positive-density, nonuniform input and output masks can
  isolate the bit-reversal matching in one Toeplitz matrix. Start with
  masks with long nonperiodic stretches and arbitrary signed taps.
  For masks close to periodic, charge the rows and columns where the
  proposed shifts fail to give a common coefficient displacement.
  Dense, fully aperiodic masks remain open.
- Allow a position-dependent diagonal between two convolutions. Start with
  diagonal chirps and the padded endpoints of the transpose reduction.
  Such diagonals can have full-rank shift differences, so the rank argument
  gives no bound for this case.

## Credit

This work was produced by Nick Petalas. David Harvey and Joris van der Hoeven posed the
bit-reversal question and supplied the transpose-to-multiplication precedent.
Discussion #1167 supplies the fully charged movement criterion. PR #8102
at head a739963c682d47b07e949861da58d2a1bcdbc4c6 supplies the near-endpoint
comparison. The selected record and catalogue are historical provenance in
[SOURCES.json](SOURCES.json). The replay has no live predecessor inputs.
Apache-2.0.
