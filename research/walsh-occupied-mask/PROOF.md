# Fixed-tape mask generation for one occupied role

## Statement

Let $P,r,B$ be positive integers and $0\le j<r$. A parent bank has
$W=PrB$ bits, with address order $[P][r][B]$. The selected role has
$K=PB$ bits. Define the Boolean word $s$ on $0\le z<W$ by

$$
s(z)=[\lfloor z/B\rfloor\bmod r=j].
$$

This is `RoleMask.roleMarks` in the archived numerical Walsh package, written
as a predicate on physical positions. The mask tape has a home symbol at
$-1$, the bits of $s$ at $0,\ldots,W-1$, a delimiter at $W$, and blanks
elsewhere. This is exactly `OccupiedBank.mask W s`. Occupancy is independent
of the parent data, including bits with value zero.

The eight-tape routine uses the descriptor tape, four counter tapes, one
role template, one payload ruler and the mask tape. The descriptor contains
$P,r,j,B$ in that order. Each field is canonical little-endian binary
with one digit for zero, followed by a delimiter. The descriptor is
read-only. Scratch and mask tapes begin blank except for a permanent home
symbol at $-1$. All heads start at 0. The generator leaves the mask staged,
all heads at 0 and all scratch clear. The erase entry point maps the staged
mask back to blank scratch and returns its head to 0. For an initially blank
installation, the home symbols can be set on all scratch and mask tapes in
a single left move and a single write/right move.

Put $\ell(n)=\max(1,\operatorname{bitlength}(n))$ and
$d=\ell(P)+\ell(r)+\ell(j)+\ell(B)$. Let $h$ be the sum of the four population
counts. Put $e=B-1$ when $Pr$ is odd and $e=0$ otherwise. Generation followed
by erasure takes exactly

$$
C=4W+3Pr+6P+8r+4j+8B+e+5d-2h+36\le79W.
$$

The parent, compact bank and child-private tapes stay still during both
operations. Each rule tests a currently scanned symbol, writes under the
heads and moves each head by at most one cell. The program is the same for
every legal descriptor. The table in [verify.py](verify.py) is built before
the descriptor is loaded.

## Machine and correctness

1. Copy each binary field to its own counter, preserving its delimiter.
   Rewind each counter just after placing its delimiter. Rewind the
   immutable descriptor after the fourth field.
2. Form the one-prefix role template. Decrement the $r$ counter once per
   role. For each successful decrement, try to decrement the $j$ counter
   if it has yet to underflow. While that decrement succeeds, write zero.
   On its first underflow write one, then write only zeros for all later
   roles. Since $j<r$, the failed $j$ decrement occurs on the correct role
   and clears that counter. On underflow of $r$, delimit and rewind the
   template. Its contents are $0^j1\,0^{r-1-j}$.
3. Decrement $B$ to make a ruler tape of $B$ zeros, with a home and delimiter.
   Delimit and rewind to its first zero. This tape stays read-only while the
   machine makes the mask.
4. For each successful decrement of $P$, read all $r$ role flags in order.
   The ruler begins either at its leftmost zero moving right or at its
   rightmost zero moving left. For each flag the machine emits it once per
   ruler cell. At the ruler endpoint the machine moves back to its adjacent
   zero, reverses direction and advances the role head. At the role delimiter
   it rewinds the template and keeps the ruler's direction for the next
   prefix. Every complete prefix emits $0^{jB}1^B0^{(r-1-j)B}$.
5. On underflow of $P$, rewind the ruler and erase it and the role template.
   Delimit and rewind the mask. When the caller is finished, erase the mask
   through its delimiter and rewind.

Each successful decrement scans the trailing zeros of a nonzero count,
changes the first one to zero and rewinds. Starting at zero it changes all
digits to ones, observes the delimiter and clears those digits while
rewinding. The successful decrements give precisely the stated loop
iterations, and each exhausted counter is blank. The final mask has $P$
copies of the one-prefix word. The compact position of a selected bit with
coordinates $(p,j,b)$ is $pB+b$, its prefix rank in the source gather and
scatter rules. Erasing through the old delimiter ensures that a smaller
call on the same tape has the blank exterior required by the source mask
definition.

## Exact transition count

A successful decrement at $n>0$ takes $2\nu_2(n)+2$ steps. It changes each of
the $\nu_2(n)$ low zeros and the following one, then rewinds to $-1$ before
stepping right. Underflow on a width-$\ell$ counter takes $2\ell+2$ steps,
including the delimiter and home transitions. Since
$\sum_{v=1}^n\nu_2(v)=\sum_{a\ge1}\lfloor n/2^a\rfloor=n-\operatorname{popcount}(n)$,
a complete countdown from $n$ through underflow costs
$4n-2\operatorname{popcount}(n)+2\ell+2$.

| Segment | Transitions |
| --- | ---: |
| Stage and rewind four binary counters and rewind descriptor | $3d+14$ |
| Four full countdowns | $4(P+r+j+B)-2h+2d+8$ |
| Emit the role template and delimit/rewind it | $2r+2$ |
| Emit the payload ruler and delimit/rewind it | $2B+2$ |
| Expand $P$ prefixes, excluding their countdown | $W+3Pr+2P$ |
| Rewind/erase ruler and erase role template | $2B+e+4+2r+2$ |
| Delimit and rewind the mask | $W+2$ |
| Erase mask and rewind | $2W+2$ |

The first row uses $2\ell+2$ transitions for each counter copy and return,
plus $d+6$ for the descriptor rewind. Prefix expansion has one role-flag
dispatch and one ruler turnaround per role, $W$ bit writes, and $r+2$
transitions for the role rewind per prefix. The ruler finishes at coordinate
$e$. Their sum with the other rows is $C$. Since $j\le r-1$, $e\le B-1$,
$d\le P+2r+B$, $Pr\le W$ and $P+r+B\le W+2$, it follows that
$C\le29W+75$. For $W\ge2$, this is at most $79W$. At $W=1$ the
exact formula gives $C=79$, so the uniform coefficient 79 is sharp for
this program.

## Absolute intervals and the Walsh call

The mask head stays in $[-1,W]$, the role head in $[-1,r]$, the ruler head
in $[-1,B]$, each counter head in $[-1,\ell(n)]$ for its own count $n$, and
the descriptor head in $[-1,d+4]$. The endpoints are absolute. Calls reuse
the same origins. Taking the maximum upper endpoint per tape covers their
union even when different calls attain the maxima.

In the numerical Walsh layout of [#8103](https://github.com/CrocSwap/integer-mult-bounds/pull/8103),
the bank before a genuine axis event has order $[\lambda][d'][\omega][K_0]$.
The number of $\lambda$ prefixes is $P$, the number of finite roles $d'$ in
this bank is $r$, the event picks one such role $j$, and $B=K_0\#\{\omega\}$.
An empty event skips mask generation. These are the extents and index used
for extraction in the [physical join](../numerical-tape-overhead/proof/walsh-joins.md).
The ordinary and inactive axes are all within $B$, so gather and scatter
move whole residues.

The generator supplies the mask to the archived `BankReturn.round_trip`.
Provided the child satisfies its compact-word and home-head contract with
the mask tape parked, generation, wrapper and erasure cost
$C+4W+6+k_{\rm child}\le89W+k_{\rm child}$, where $k_{\rm child}$ is the
inclusive child count. The mask cost belongs to the ordinary event bill.
This replaces the role extraction and return scans at the axis port. The
separate source and destination role copier has an allowance of $103(W+K)$
in each direction. This comparison concerns proved local allowances.
[Source join](../numerical-tape-overhead/proof/walsh-joins.md)

For recursive calls sharing the marker tapes, erase the mask after gather and
rebuild it after restoring the parent and its descriptor, before scatter.
This uses two copies of the same $C$ charge. The archived gather and scatter
rules use the mask during their own traces. The second mask is identical
to the first, so both rank orders agree and scatter delivers the same returned
child word. This version costs at most $168W$ outside the child and the
existing park and restore charges. It leaves no mask live across descent.
One area for the marker tapes and an existing parked event descriptor suffice
for this local port. In a whole-run ledger, count child work once, either
inside the parent's child ticket or as exclusive work at descendant events.

If all issued volumes are at most the numerical root volume $V_0\ge32$,
each upper endpoint is at most $V_0$. For the descriptor this uses
$d+4\le4(\lfloor\log_2 V_0\rfloor+1)+4\le V_0$.
The eight intervals fit among the already allowed private port tapes in the
[source space ledger](../numerical-tape-overhead/proof/routing-outer-space.md).
This bounds the local fence contribution. The full ordered event driver,
construction of its input descriptors, and native child traces and fences
remain separate obligations.

## Attempts on the target

- A direct selector that reads a complete fixed-width global bit counter to
  compute each mark incurs at least $W\lceil\log_2 W\rceil$ head steps in those
  reads. It misses a fixed complete-scan budget as the leading reserve grows.
  This obstruction applies to full counter reads per bit.
- A reusable role template keeps selection at role granularity. The alternating
  payload ruler avoids per-bit address arithmetic. The exact count includes
  descriptor copies, countdowns, turns, returns and mask cleanup.
