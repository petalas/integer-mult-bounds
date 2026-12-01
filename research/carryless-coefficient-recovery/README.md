# Carryless convolution with local coefficient recovery

A single round of characteristic-two products requires an exact coefficient decoder to observe at least $r$ bits when $r$ input digit pairs contribute. The bound allows affine mixing across all input digits and adaptive observations in the decoder. With $s$ rounds it becomes $\lceil 2r/2^s\rceil$. A tape schedule that scans its full stream at every round and charges observations separately at each coefficient takes $\Omega(n\log n)$ time.

**Claim type.** Scoped proof and finite replay. The target was a replacement for the short complex Fourier calls in the November tape multiplier. The direct reduction gives a collision and a correct but quadratic-width alternative. The recursive reduction gives an exact count rule and a joint bound on its stage depth and readout size. [Advance claim](https://github.com/CrocSwap/integer-mult-bounds/discussions/1166#discussioncomment-20066679) · [Mechanism question](https://github.com/CrocSwap/integer-mult-bounds/discussions/1167)

## Coefficient interface

The November construction writes each $n$-bit input in radix $B=2^b$, where $b=\lceil\log_2 n\rceil$ and $h=\lceil n/b\rceil$. It recovers an exact coefficient list before the final carry scan. For $0\le j\le2h-2$, the coefficient is

$$
C_j=\sum_{\substack{0\le i,k<h\\i+k=j}} a_i b_k.
$$

The $a_i$ and $b_k$ are the two operands' digits. The manuscript uses short cyclic axes whose combined length exceeds $2h-2$, so the sum has no wraparound. Jerry Chen's #8103 prices the resulting stages and asks how to bound the normalized endpoint cost. This investigation replaces the coefficient engine and retains the digit and carry interface. [Manuscript, §5](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/integers.tex) · [zxv's fixed-exponent specialization, #8102](https://github.com/CrocSwap/integer-mult-bounds/pull/8102) · [Jerry Chen's endpoint question, #8103](https://github.com/CrocSwap/integer-mult-bounds/pull/8103)

Restrict each digit to $0$ or $1$. The $r_j=\min(j+1,2h-1-j)$ contributing pairs consist of $2r_j$ distinct bits. For $n\ge3$, $h<B$, so every coefficient on this restriction fits one radix digit and the carry is always zero. The same test applies to an implementation that uses the local decoder to emit the output digit directly.

## Attempt 1. One carryless round

Splitting the inputs into bit planes and multiplying each pair of planes over $\mathbb F_2$ loses the integer carries inside a coefficient. The inputs $(1+z,1+z)$ and $(1+z^2,1)$ give the same entire carryless product $1+z^2$. Their integer products differ by $2z$. All the other bit planes vanish on this restriction. Even a global decoder supplied only the complete bit-plane products receives identical data.

An exact one-product variant separates all pair products. Encode the left digit $a_i$ at exponent $hi$ and the right digit $b_k$ at exponent $(h-1)k$. The exponent of their product is $(h-1)(i+k)+i$. For coefficient $j$, the exponents form a consecutive interval of length $r_j$ with endpoints

$$
(h-1)j+\max(0,j-h+1),\qquad (h-1)j+\min(j,h-1).
$$

For $j<h-1$, the next interval starts $h-1-j$ positions past the end of interval $j$. For $j\ge h-1$ with a next interval, it starts $j-h+2$ positions past the end. Counting set bits in each interval recovers $C_j$ on binary-valued digits. The product span is $(h-1)(2h-1)+1=\Theta(h^2)$, which exceeds the linear space budget for the source packing.

### Readout bound for affine packing

Fix $j$ and write $r=r_j$. Fix every input digit outside its $r$ pairs to one. Allow a finite bank of signals, each a fixed function of the operands. The initial signals on the binary restriction are affine forms over $\mathbb F_2$. Each round takes arbitrary affine combinations and coordinates of bilinear maps of the previous signals. This includes any finite family of carryless polynomial products, with affine packing, unpacking and address permutations. A deterministic decoder for $C_j$ can adaptively observe bank bits and use any computation on the observed bits. Any input-dependent information supplied at the start also counts as observations of bank bits.

Let $D$ be the maximum multilinear degree of any observable bit. Run the decoder on the input where all $2r$ participating bits are one. It returns $C_j=r$. Let $f_1,\ldots,f_q$ be the signals it reads there and $v_1,\ldots,v_q$ their values. Every input with those same values follows the same path and returns $r$. This value occurs only when all $2r$ bits are one. Consequently

$$
\prod_{m=1}^q(1+f_m+v_m)=\prod_{\ell=1}^{2r} x_\ell
$$

as functions over $\mathbb F_2$, where the $x_\ell$ are the $2r$ input bits. Evaluating on all subsets of the variables proves uniqueness of the multilinear representative on the Boolean cube. Reducing modulo $x_\ell^2=x_\ell$ cannot increase degree. It follows that $\sum_m\deg f_m\ge2r$, so $qD\ge2r$.

After one round $D\le2$. Thus $q\ge r$, even for arbitrary affine mixing and adaptive decoder choices. The separate-pair packing attains $r$ observations per coefficient. If each coefficient has its own disjoint window, the combined one-round windows need at least $\sum_j r_j=h^2$ bits. The six-bit odd-product channel in #8107 uses a scalar endpoint with independently encoded operands. [#8107](https://github.com/CrocSwap/integer-mult-bounds/pull/8107)

## Attempt 2. Recursively aggregate packed counts

Group the pair bits $w_i=a_i b_{j-i}$ for a coefficient. For a group of $g$ pairs form the polynomial over $\mathbb F_2$

$$
P(T)=\prod_{i=1}^{g}(1+w_i T).
$$

If the group's count is $c$, this is $(1+T)^c$. The identity $(1+T)^{2^\ell}=1+T^{2^\ell}$ in characteristic two implies that the coefficient of $T^{2^\ell}$ in $P$ is bit $\ell$ of $c$. A balanced product tree of depth $\lceil\log_2 g\rceil$, after one round to form the pair bits, gives these count words. The decoder adds the group counts as ordinary integers. For $s\ge1$, groups of at most $2^{s-1}$ pairs fit $s$ bilinear rounds and use at most $s\lceil r/2^{s-1}\rceil$ observed bits per coefficient. This counts dependency depth and readout size. Packing the intermediate polynomials on tape needs a separate construction.

An output coordinate of a bilinear map is a sum of products of two inputs, so after $s$ rounds the observable degree satisfies $D\le 2^s$. The readout bound therefore requires at least $\lceil 2r_j/2^s\rceil$ bit observations per decoder on the all-one input. With the unused digits fixed to one, every coefficient decoder meets its lower bound on that same input. The decoder can still use popcount or other nonlinear arithmetic on its observations.

Suppose each round executes a separately charged scan of $\Omega(n)$ tape symbols across the full stream, and each decoder pays for its own observations. This covers decoders that start fresh on their own records, and decoders that separately read possibly overlapping bank positions. The fixed alphabet and tape count bound the number of individually charged observations per transition. For $h=\Theta(n/\log n)$ the cost is at least

$$
\Omega\!\left(\max\left\{ns,\ \frac{h^2}{2^{s-1}}\right\}\right).
$$

If $s\ge\tfrac12\log_2 h$, the first term gives $\Omega(n\log n)$. Otherwise the second is greater than $2h^{3/2}$, which eventually exceeds $n\log n$. The proof leaves open schedules whose deep bilinear stages scan smaller banks, and decoders that share nonlinear work across coefficients. The multiplication endpoint remains open.

## Reproduce

Run from the repository root with Python 3.12. The replay checks the bit-plane collision, separate-pair packing on all pairs through six binary digits, count recovery through ten pair bits at five layer budgets, and every quadratic Boolean truth table on four input bits. The last check verifies that one quadratic bit has even fibers and that two particular quadratic observations isolate the all-one point. The all-width bound is the written proof above. The replay does not run a tape multiplier or a proof kernel.

```sh
python3.12 -B scripts/research_package.py --package research/carryless-coefficient-recovery
python3.12 -B scripts/check_research_commit.py --package research/carryless-coefficient-recovery --check-source-history
python3.12 -B research/carryless-coefficient-recovery/verify.py
```

The checks ran with CPython 3.12.15 on Darwin arm64. The repository sources are pinned in [SOURCES.json](SOURCES.json). The cited external manuscript source has SHA-256 `25d8f600ccc46e38825c4855d18b5084869f9c6cab313ff1b0b84e75c196bc44`.

## Open next questions

- Can differently sized batches of the group-counter stages fit a square-root tape budget? Start by counting the cells visited at each layer for the middle half of the coefficient indices. A useful construction needs a layout with enough volume contraction to pay for the deep stages.
- Can a shared nonlinear carry decoder reuse work across adjacent coefficients? Specify the retained state and the signals that update it, then price one complete sweep. The present lower bound charges observations separately at each coefficient.
- Can an odd-modulus convolution provide exact coefficient recovery within the endpoint? Start with one fixed-tape cyclic-axis kernel and account for root generation, arithmetic and routing. A larger characteristic changes the degree constraint. Tape movement still needs a bound.

New work produced by Nick Petalas. Apache-2.0.
