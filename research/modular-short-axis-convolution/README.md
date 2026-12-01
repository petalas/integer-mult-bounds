# Modular short-axis convolution

**Scoped algebraic obstruction and finite certificate.** Replacing
pre-carry multiplication with a constant number of convolutions
on short binary address factors in characteristic two requires
superlinear materialized banks. This holds for separate arbitrary
linear operand encoders and an arbitrary output decoder. It also
holds if the decoder can inspect all of one operand and a bounded
fraction of the other through linear maps. Over finite fields
it also holds for a fixed sequence of calls with linear transfers
from earlier products. A last-ideal restriction extends the
obstruction to prime-power coefficient rings on their full
input domain.

## Result

For a source algebra of dimension \(N\) that is a product of fields,
write \(V\) for total host group-algebra dimension, \(q\) for the sum
of prime-to-characteristic factors of the host orders, and \(u\) for
the smaller rank of the two linear inputs supplied directly to the
decoder. If \(Q\ge2\) bounds the orders of the cyclic \(p\)-primary
factors and \(\delta=\log(2^{5/3}/3)/\log Q\), then
\[
 N-u\le 3V^{1-\delta}q^\delta.
\]
A constant number of pure \(p\)-group calls with
\(Q=(\log N)^{O(1)}\) and \(u\le\eta N\) for fixed \(\eta<1\)
requires \(V\ge N\exp(\Omega(\log N/\log\log N))\).
At linear volume the parallel interface instead requires
\(N/(\log N)^{O(1)}\) calls. For a fixed sequence of \(K\) calls
over a finite field, the factor 3 becomes \(2^{K-1}+2\). This
preserves the volume obstruction for constant \(K\) and gives
a lower bound of \(\Omega(\log N/\log\log N)\) calls at linear
volume. The proof bounds dimension for these algebraic
interfaces. It leaves tape time and simultaneous nonlinear
operand and output encodings open.
[Proof, exact domain and application to the November caller](PROOF.md)

## Attempts on the endpoint target

1. **Carry-aware mixed-radix packing.** Pad every factor enough to
   preserve both operands' digit sum, then fold the coefficients back
   to cyclic order. This is exact, but separate carry-free sums cost
   at least a factor \(3/2\) per digit. Unpadded wrap already loses a
   carry at cyclic order three.
2. **Independent linear encoders.** Try general changes of basis on
   both operands and leave the decoder unrestricted. A normalized
   degree filtration forces both high-weight inputs to have
   products in a small output space. The resulting size bound rules
   out constant-call, linear-volume replacement for short axes,
   including sequential calls with linear transfers.
   The finite census rules out both order-four binary hosts for
   cyclic order three. A single order-eight cyclic host works.

## Reproduce

From the repository root with CPython 3.12 and its standard library.
The checks ran with CPython 3.12.15 on arm64 macOS.

~~~sh
python3.12 -B scripts/research_package.py --package research/modular-short-axis-convolution
python3.12 -B scripts/check_research_commit.py --package research/modular-short-axis-convolution --check-source-history
python3.12 -W error -I -B research/modular-short-axis-convolution/verify.py
~~~

The finite replay checks 1,693,440 pairs of encoders after symmetry
reduction, the 64 input pairs of the order-eight construction,
a lost-carry control, and the truncated products and filtration
counts for uneven factors in characteristics two and three. A
three-call fixture tests the quadratic guard caused by reusing
earlier products. A modulo-four fixture checks the last-ideal
reduction. The written argument gives the all-size bounds.

## Open next questions

- **Try a long cyclic factor without assuming it is fast.** Begin with
  the order-eight positive control and grow the host as
  \(p^{\lceil\log_p(2a-1)\rceil}\) for cyclic order \(a\). Establish
  a fixed-tape call bound with explicit visits. This host fits
  linear volume but has no charged long-axis implementation here.
- **Test coefficient lifting.** Start with binary digits and a
  short binary group convolution modulo four. Check whether
  reduction of a candidate decoder modulo two still recovers the
  product from the reduced group-product data. A decoder that
  uses the upper bits may violate that premise.

## Credit and provenance

Produced by Nick Petalas. The question comes from Ali Romman's
[#7849](https://github.com/CrocSwap/integer-mult-bounds/pull/7849),
and the pre-carry interface uses the fixed-candidate construction
retained by zxv in
[#8102](https://github.com/CrocSwap/integer-mult-bounds/pull/8102).
The algebraic predecessors and precise distinctions are in
[PROOF.md](PROOF.md). Apache-2.0.

[Source pins](SOURCES.json) · [Task](TASK.json) · [Advance claim](https://github.com/CrocSwap/integer-mult-bounds/discussions/1166#discussioncomment-20066674)
