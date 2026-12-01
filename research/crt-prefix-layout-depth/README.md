# CRT control and target packing at the square-root clock

For $m$ pairwise coprime axes, suppose a triangular CRT schedule uses $q_\ell$ batches with packing order $\ell$. Each batch reads only earlier non-target axes and places all read axes before all targets in that packing. The schedule can serve at most $\prod_\ell(q_\ell+1)$ axes. A mixed-radix schedule attains the bound. This is an all-width proof for the whole-axis model.

The model isolates a layout question in Jerry Chen's [#8103 outer address compiler](https://github.com/CrocSwap/integer-mult-bounds/blob/fcbfcb217386bacf6831845a8d9d13b534050528/research/numerical-tape-overhead/proof/routing-outer-permutations.md). That compiler uses a binary tree of CRT rotations. At a fixed depth the left axes supply controls, the right axes supply targets, and the guard wrapper places controls first. The proof below allows arbitrary groupings, reuse of packing orders and arbitrary nonlinear functions of the current read axes. It treats each axis as indivisible and charges packing orders at whole-axis batch boundaries. The bit-level switches inside a modular rotation, arbitrary temporary coordinate maps and payload routing inside the batches lie outside the model. The alternate encoded rotation and Fourier routing in [#8118](https://github.com/CrocSwap/integer-mult-bounds/pull/8118) use a different physical schedule.

## CRT endpoint and direct reads

Let $a_0,\ldots,a_{m-1}\ge2$ be pairwise coprime. Set $P_i=\prod_{h<i}a_h$ and $\mu_i=P_i^{-1}\bmod a_i$. The input is a tuple of independent digits $t_i\in[0,a_i)$. Its integer address is $T=\sum_i P_i t_i$. The normalized residue on axis $j$ is

$$
 y_j=\mu_j T\bmod a_j
     =t_j+\mu_j\sum_{i<j}P_i t_i\bmod a_j.
$$

A batch adds a function to each target $x_j$, modulo $a_j$. The function can inspect the current values of any earlier non-target axes. It can use different arguments for different targets. The targets and read sets are fixed for the batch across all valid addresses. The operation is a bijection on the complete box of valid digits because controls remain unchanged during the batch. Padded addresses play no role in the lower bound.

**Every pair $i<j$ needs a direct read of $i$ by a batch updating $j$.** Fix $t_i=z$ and range over all $(t_h)_{h<j,h\ne i}$. At any batch boundary the tuples $(x_h)_{h<j,h\ne i}$ run exactly once through the same product box for every $z$. Indeed at that boundary the composition is triangular, with each $x_h=t_h+f_h(t_0,\ldots,t_{h-1})$ modulo $a_h$. Invert the remaining coordinates in increasing index order, inserting $t_i=z$ when needed. Thus any increment to $x_j$ that omits $x_i$ has a sum over the product box that is independent of $z$. If every increment omits $x_i$, the sum of $y_j-t_j$ is independent of $z$ modulo $a_j$.

For the CRT endpoint that sum is $D+\mu_jP_i z\prod_{h<j,h\ne i}a_h$ modulo $a_j$, for a constant $D$. The coefficient of $z$ is a unit by coprimality. Values $z=0$ and $z=1$ have different sums. A triangular change to an intervening dirty digit can carry a signal pointwise, but that digit disappears from the summed signal unless the source is read directly. Coprimality is necessary for this argument. On three binary axes, $x_1\gets x_1+x_0$ and then $x_2\gets x_2+x_1$ implement the triangle whose last output uses both earlier inputs even though its second batch omits axis zero.

The same lower bounds hold for inverse CRT in this model. Reverse the schedule and negate each increment. All its controls keep the same values through that batch, so this gives a forward schedule with the same packing orders and batch counts.

## Attempt 1: reuse packing orders

In each batch, cut its packing order after its last read axis and before its first target. If a batch has no reads, use the initial cut. A given packing order with $q_\ell$ batches now partitions the axes into at most $q_\ell+1$ contiguous bands, including empty end bands if a cut falls at an end. Label each axis by its vector of band indices over all packing orders. For $i<j$ some batch reads $i$ while targeting $j$, so its cut separates them. All labels are distinct. Therefore

$$
 m\le \prod_\ell(q_\ell+1).
$$

With $L$ packing orders and $Q$ total batches, the arithmetic-geometric mean bound gives $m\le(1+Q/L)^L$ for $L>0$. For a single order, $Q\ge m-1$. If $Q\le C\log_2 m$ for a fixed $C$, then $L=\Omega(\log m)$. To see this, put $s=L/\log_2 m$ and use $1\le s\log_2(1+C/s)$, whose right side tends to zero as $s$ tends to zero. In particular, with $m=2^d$ and $Q=d$, every batch needs a different packing order. Equality in $m\le\prod_\ell(q_\ell+1)\le2^Q$ forces $q_\ell=1$ for every nonempty order.

To attain the bound, assign axes distinct digit vectors in lexicographic order, in radices $q_\ell+1$. Take the first $m$ vectors if the box has more slots. At depth $\ell$, every node is the axes with one common prefix of length $\ell-1$. Its children are the axes with each next digit. Sort a packing by that next digit, globally across parents. Process depths from last to first. At depth $\ell$ run batches in descending nonzero digit $c$. Simultaneously at every parent, target its child $c$, if any, and read its children with smaller digits.

At the start of batch $c$ each smaller child is still encoded by internal triangular sums only. The completed deeper batches give its internal map, which the controller can invert on the read axes to reconstruct the original digits there. Add their contribution $\mu_j\sum_i P_i t_i$ to each target $j$ in child $c$. The targets already carry the contribution from earlier coordinates within their own child. Each pair of axes contributes at the first digit where their labels differ, so after the last batch all CRT increments have been delivered exactly once. The required packing is independent of $c$. This proves attainability for every set of batch budgets. It constructs address maps and legal cuts. Pricing their controller and moving between the packing orders are separate physical obligations.

## Attempt 2: shrink the charged width with the target count

Let $p_s$ be the number of target axes in batch $s$. If two axes have the same target indicators across batches, neither is available as a non-target while the other is a target. The direct-read result therefore makes the $m$ indicator words distinct, even with no packing restriction. For a uniform random axis, each indicator has binary entropy $h_2(p_s/m)$, and the joint entropy is $\log_2 m$. Entropy subadditivity and $h_2(q)\le3\sqrt q$ yield

$$
 \sum_s\sqrt{p_s}\ge \tfrac13\sqrt m\,\log_2 m.
$$

For the scalar inequality, $-(1-q)\ln(1-q)\le q$ and $-q\ln q\le(2/e)\sqrt q$, using the maximum of $-x\ln x$ at $x=1/e$. Since $(1+2/e)/\ln2<3$, the bound follows, also at the endpoints by continuity.

Suppose the proposed grouping uses one full-volume child invoice $V\sqrt{u_s}$ per batch, with disjoint $G$-bit guards for its $p_s$ targets inside the charged width $u_s\ge Gp_s$. Here $V$ is the common payload bit volume. Its summed invoice is at least $\tfrac13 V\sqrt{Gm}\log_2 m$. In the retained short-axis shape $m=\Theta(k/\log k)$ and $G=\Theta(\log k)$ for $k$ address bits. Even assigning the square-root rate to those narrowed widths gives an invoice of order at least $V\sqrt{k}\log k$. More smaller batches cannot make this invoice a constant times $V\sqrt{k}$.

This is a lower bound on the specified invoice. The interchanger rate in #8103 is an upper guarantee, so the invoice bound gives no corresponding lower bound on actual machine transitions. A partial-volume child or a joint multi-batch child changes the invoice. The proof permits either as a route beyond this model.

## The retained ordinary arithmetic fits the endpoint clock

The [outer layer ledger](https://github.com/CubeJerry/integer-mult-bounds/blob/fcbfcb217386bacf6831845a8d9d13b534050528/research/numerical-tape-overhead/proof/outer-layers.md) has $O(\log k)$ phase stages, $O(N)$ short word products per stage and $N=2^k$. The [retained Toom-3 word program](https://github.com/CubeJerry/integer-mult-bounds/blob/fcbfcb217386bacf6831845a8d9d13b534050528/research/numerical-tape-overhead/proof/word-toom.md) uses exactly five width-$\lceil w/3\rceil+3$ children for $w\ge9$. Its reported $O(w^{3/2})$ price leaves a factor of $\log k$ in the ordinary phase budget. The same program has the tighter all-width price $\Theta(w^\alpha)$, where $\alpha=\log_3 5$.

For the upper bound put $p=\max(1,w-6)$. The source's shifted-width inequality gives $p_{\rm child}\le p/3$ at each internal node, and ordinary work in each frame is $O(p)$. At depth $d$ the entire bill, including constant-cost leaves there, is $O(p(5/3)^d)$. The depth is at most $\lfloor\log_3 p\rfloor$. Summing the geometric series gives $O(p^\alpha)$. For the matching lower bound on this program, every non-base node issues all five children at the same padded width, even when a word is zero. The largest root width reaching width at most eight within $d$ calls on a path is $u_d=(7\cdot3^d+9)/2$, obtained from $u_0=8$ and $u_{d+1}=3(u_d-3)$. Thus there are $5^{\log_3 w+O(1)}$ base calls, each with positive cost.

All word widths in the streamed outer ledger are $O(k)$. Phase generation and application, pointwise products, final scaling and ordinary scans therefore take
$$
 O(k^{850}+N k^\alpha\log(k+2))=o(n\sqrt{\log n})
$$
on the coprime branch, using $Nk=\Theta(n)$, $k=\Theta(\log n)$ and $\alpha<3/2$. The polynomial setup bound and visited-space bounds come from the retained ledger. This accounting covers its ordinary arithmetic only. The address routing and selected Walsh calls have their own bills.

## Reproduction and scope

From the repository root, use Python 3.12 with the standard library.

~~~sh
python3.12 -B scripts/research_package.py --package research/crt-prefix-layout-depth
python3.12 -B scripts/check_research_commit.py --package research/crt-prefix-layout-depth --check-source-history
~~~

The registered normal and optimized checks pass on CPython 3.12.15, macOS arm64. Each run compares 149,640 forward and reverse CRT endpoints across seven fixtures, including a truncated packing. The checks reject an over-capacity packing and all 625 three-axis one-mediator tables in the chosen coprime fixture. A non-coprime control carries the indirect dependency. The short-word checks cover the integer contraction inequalities through width 10,000 and execute the pinned six-tape word routine on both sides of three width thresholds. The cut and entropy bounds are written proofs. The replay covers address semantics and the local word routine. Physical outer routing and a multiplier at the square-root endpoint remain open.

## Open next questions

- Combine two successive whole-axis CRT batches into one partial-volume child. Start with a four-axis box and two cuts with opposite control-target order. Count both exact deliveries, including arbitrary occupied guards and padded records, and charge the return layout.
- Keep original-prefix information in a shared reversible representation across batches, so the triangular current-axis projection argument no longer applies. First specify how a later stage queries the representation without reading any active target. The unresolved cost is creating and restoring that representation in the same bit volume.

## Credit

This result was produced by Nick Petalas. Jerry Chen's #8103 supplies the retained guarded outer compiler and counted Toom-3 program. zxv's #8102 supplies the frontier and endpoint comparison. Tekalign's #4024 gives earlier encoded CRT address conversion. The new proofs are for the packing tradeoff, the guard-width invoice and the tighter clock of the retained word program. Apache-2.0.
