# A space bound for modular short-axis convolution

## Interface

Let \(k\) be a field of characteristic \(p>0\), and let \(A\) be a product
of finite field extensions of \(k\), of total \(k\)-dimension \(N\). The
task is to recover \(xy\) in \(A\) for arbitrary \(x,y\in A\).

Call \(i\) multiplies two encoded operands in the group algebra
\[
 B_i=k[H_i\times C_{m_{i1}}\times\cdots\times C_{m_{ir_i}}],
 \qquad m_{ij}=p^{a_{ij}},\ a_{ij}\ge1.
\]
Here \(H_i\) is a finite abelian group of order \(q_i\) prime to \(p\).
Thus \(\dim_k B_i=M_i=q_i\prod_j m_{ij}\). Write
\(V=\sum_i M_i\) and \(q=\sum_i q_i\). The two encoders \(E_i,F_i:A\to B_i\)
are independent \(k\)-linear maps. The decoder receives the tuple of
products \(E_i(x)F_i(y)\). It may also receive \(L(x)\) and \(R(y)\)
for linear maps \(L,R\), and may apply any function to all this data.
Put \(u=\min(\operatorname{rank}_k L,\operatorname{rank}_k R)\), with
an omitted map having rank zero. Every call takes its operands from
the original inputs only.

## The bound

Set \(\lambda=3/2^{5/3}<1\). Every interface above satisfies
\[
 N-u \;\le\; 3\sum_i q_i\,\#\Bigl\{(e_1,\ldots,e_{r_i}):
          0\le e_j<m_{ij},\
          \sum_j\frac{e_j}{m_{ij}-1}\le \frac{r_i}{3}\Bigr\}
 \;\le\; 3\sum_i M_i\lambda^{r_i}. \tag{1}
\]
If \(Q\ge 2\) bounds every \(m_{ij}\), put
\(\delta=\log(1/\lambda)/\log Q\). Then
\[
 N-u\;\le\;3V^{1-\delta}q^\delta. \tag{2}
\]
The number of address factors, their lengths, the encoder bases and the
operand layouts may all differ between calls.

### Filtration in each host

For a generator \(g_j\) of \(C_{m_{ij}}\), set \(t_j=g_j-1\). In
characteristic \(p\), \(t_j^{m_{ij}}=g_j^{m_{ij}}-1=0\).
The \(t_j\) generate the cyclic factor algebra, and the truncated
polynomial algebra has the same dimension. Thus the monomials
\(\prod_j t_j^{e_j}\), with a group basis element of \(k[H_i]\)
as coefficient, give a basis of \(B_i\).

Weight each \(t_j\) by \(1/(m_{ij}-1)\). The highest weight is \(r_i\),
and multiplication adds weights whenever the monomial survives.
Let \(U_i\) be the span of terms of weight \(>r_i/3\), and \(W_i\)
the span of terms of weight \(>2r_i/3\). Then \(U_i U_i\subseteq W_i\).
Reflecting each exponent \(e_j\) to \(m_{ij}-1-e_j\) sends the
basis of \(W_i\) into the basis of weight \(<r_i/3\). Consequently
\(\dim W_i\le d_i\), where \(d_i=\operatorname{codim} U_i\) is precisely
the \(i\)-th summand before the factor 3 in (1). This holds for \(r_i=0\)
with \(U_i=W_i=0\) and \(d_i=M_i=q_i\).

### The decoder bound

Assume \(\operatorname{rank} R=u\). The argument with the operands
exchanged gives the other case. Take the subspaces
\[
 X=\{x:E_i(x)\in U_i\ \forall i\},\qquad
 Y=\{y:F_i(y)\in U_i\ \forall i,\ R(y)=0\}.
\]
Their codimensions in \(A\) are at most \(\sum_i d_i\) and
\(\sum_i d_i+u\), respectively.

Fix a \(k\)-basis of each field factor of \(A\), and view their scalar
coordinate functionals as a list on \(X\). They span \(X^*\).
Choose \(\dim X\) independent ones and take \(x\in X\) whose chosen
coordinates are all 1. This is possible because the selected map
\(X\to k^{\dim X}\) is onto. The sum of the dimensions of the field
factors where \(x\) is nonzero is at least \(\dim X\).
Within a field factor multiplication by such a component is invertible.
Thus \(y\mapsto xy\) has rank at least \(\dim X\) on \(A\), and rank
at least \(\dim X+\dim Y-N\) on \(Y\). The proof works over finite
fields and over fields that do not split the source group algebra.

For this fixed \(x\), the decoder sees a fixed \(L(x)\), a zero \(R(y)\),
and the value of the linear map
\[
 P_x:Y\longrightarrow \bigoplus_i W_i,\qquad
 y\longmapsto (E_i(x)F_i(y))_i .
\]
If \(y\in\ker P_x\), this data equals the decoder's input for \(y=0\).
Exactness forces \(xy=0\). Therefore
\(\operatorname{rank}(y\mapsto xy\mid_Y)\le\dim(\bigoplus_i W_i)\).
Combining with the lower rank bound gives
\[
 N-2\sum_i d_i-u
 \ \le\ \dim X+\dim Y-N
 \ \le\ \sum_i\dim W_i
 \ \le\ \sum_i d_i .
\]
This proves the first inequality without assuming a linear decoder.

For the special case of a \(k\)-linear decoder and no side
data, arbitrary separate encoders reduce to linear ones. Define a
linear map on each side by extending its given values on a basis of
\(A\). The new composition is bilinear, and agrees with the target
on every pair of basis vectors. This observation does not cover an
arbitrary decoder and arbitrary encoders simultaneously.

### Exponential count and the short-axis consequence

Choose each \(e_j\) uniformly and independently. The variable
\(Z_j=e_j/(m_{ij}-1)\) lies in \([0,1]\) and has mean \(1/2\).
Convexity gives \(2^{-z}\le1-z/2\) on that interval, so
\(\mathbb E[2^{-Z_j}]\le3/4\). On the lower-tail event
\(\sum_j Z_j\le r_i/3\) the product \(\prod_j2^{-Z_j}\) is at least
\(2^{-r_i/3}\). Independence gives \(d_i/M_i\le
2^{r_i/3}(3/4)^{r_i}=\lambda^{r_i}\). This proves (1).
Each coordinate is normalized by its own top degree, which allows
short factors of very different lengths.

Since \(M_i/q_i\le Q^{r_i}\), we have
\(M_i\lambda^{r_i}\le M_i^{1-\delta}q_i^\delta\). Hölder's inequality
gives (2). In particular, if \(V\le C N\) and \(u\le\eta N\) for fixed
\(C\ge1,\eta<1\), then
\[
 q\ \ge\ N\left(\frac{1-\eta}{3C^{1-\delta}}\right)^{1/\delta}.
\]
For bounded \(Q\) this is \(\Omega(N)\). If
\(Q\le(\log N)^b\) for a fixed \(b>0\), it is
\(N/(\log N)^{O(1)}\). In a pure \(p\)-group host each \(q_i=1\),
so this is a lower bound on the number of calls at linear total volume.

Conversely, if \(q\) remains bounded and \(Q\le(\log N)^b\), (2) gives
\[
 \log(V/N)\ \ge\
 \frac{\delta\log(N/q)-\log(3/(1-\eta))}{1-\delta}
 =\Omega\!\left(\frac{\log N}{\log\log N}\right).
\]
The same asymptotic statement holds for \(q=(\log N)^{O(1)}\).
It rules out a constant number of pure \(p\)-group calls of
polylogarithmic axis orders in linear total volume. In this regime
\(V\) divided by \(N\) grows faster than every fixed power of
\(\log N\).

## Sequential calls over a finite field

Assume \(k\) is finite, of cardinality \(s\). Permit \(K\) calls in a
fixed order. At call \(i\), the two operands may be \(E_i(x)\) and
\(F_i(y)\) plus arbitrary \(k\)-linear functions of the earlier products.
The decoder may receive all products and the same \(L(x),R(y)\) as before.
The encoders and the transfers have no constant terms. If the
interface computes \(xy\) exactly, then
\[
 N-u\le \sum_{i=1}^K (2^{i-1}+2)d_i
 \le (2^{K-1}+2)V^{1-\delta}q^\delta. \tag{3}
\]
The transfers need not preserve the filtration.

Here is the counting fact used in the proof. A system of polynomials
in \(N\) variables over \(k\), with degrees summing to at most \(D\),
has either no common zero or at least \(s^{N-D}\) common zeros.
This is [Warning's second theorem][warning]. For completeness,
\(\prod_j(1-f_j^{s-1})\) indicates the common zero set. Reduce it
using \(z^s=z\) in each variable, which preserves its evaluations
and does not increase degree. If the resulting polynomial \(P\)
has a nonzero evaluation, take the leading coefficient in the last
variable and continue recursively. This selects a monomial of \(P\)
with exponents \(a_j<s\). Induction and the univariate root bound
give at least \(\prod_j(s-a_j)\) nonzero evaluations. Indeed, on
each evaluation where the leading coefficient is nonzero, at most
\(a_N\) choices of the last variable can be roots. Concavity of
\(\log(s-a)\) gives \(s-a\ge s^{1-a/(s-1)}\) on \(0\le a\le s-1\).
Since \(\sum_j a_j\le(s-1)D\), the claimed lower bound follows.

As in the parallel argument, take \(X=\{x:E_i(x)\in U_i\ \forall i\}\).
Choose \(x\in X\) for which multiplication by \(x\) has rank at least
\(\dim X\ge N-\sum_i d_i\). Keep \(x\) fixed. Coordinates of the first
product are polynomials of degree at most 1 in \(y\). Each later call
takes linear combinations of earlier product coordinates, so both
operands at call \(i\ge2\) have degree at most \(2^{i-2}\) in \(y\).
The \(i\)-th product has degree at most \(2^{i-1}\). This bound is on
the full polynomial, before imposing any conditions on \(y\).

Impose \(R(y)=0\) and require both operands of each call to belong to
\(U_i\). At the first call the left operand is already in \(U_1\),
leaving \(d_1\) linear equations. At a later call both sets of
\(d_i\) equations have degree at most \(2^{i-2}\). Thus the total
degree of the equations is bounded by
\[
 D=\operatorname{rank}(R)+d_1+\sum_{i=2}^K 2^{i-1}d_i.
\]
The guard has a solution \(y=0\). All products at \(y=0\) vanish
by induction, and the left operands are the fixed \(E_i(x)\) in
their \(U_i\). Hence the set of admissible \(y\) has at least
\(s^{N-D}\) points. Each value \(xy\) has at most
\(s^{\sum_i d_i}\) preimages because of the rank of multiplication
by this \(x\). At the same time, every observed product lies in
\(W_i\), and the decoder sees at most \(s^{\sum_i d_i}\) different
tuples after fixing \(x\) and \(R(y)=0\). Exactness therefore implies
\(N-D\le2\sum_i d_i\). Exchanging \(x\) and \(y\) gives the bound
with the smaller direct rank \(u\). This proves (3).

For constant \(K\), the short-axis volume obstruction persists,
including the \(\exp(\Omega(\log N/\log\log N))\) factor when \(q\)
is polylogarithmic. For pure \(p\)-group hosts and \(V\le C N\),
(3) gives \(\Omega(\log N/\log\log N)\) calls if \(Q\) is at most
polylogarithmic and \(u\le\eta N\). To see this, \(q=K\), and
\[
 \delta\log(N/K)
 \le \log(2^{K-1}+2)+(1-\delta)\log C-\log(1-\eta).
\]
If \(K>\sqrt N\) the claimed bound already holds. Otherwise the
left side is \(\Omega(\log N/\log\log N)\). The parallel bound (2)
gives the stronger call-count conclusion for independent calls.

[warning]: https://arxiv.org/abs/1404.7793

## Lifting to prime-power coefficient rings

There is a corresponding obstruction for a backend over
\(R=\mathbb Z/p^e\mathbb Z\), \(e\ge2\), that takes *all* input
coefficients in \(R\). Suppose it multiplies in \(R[C_a]\) with
\(p\nmid a\) by \(K\) fixed-order \(R\)-group-algebra calls using the
same address groups as above. Give it \(R\)-linear encoders and
transfers and an arbitrary decoder receiving the products alone.
Use \(N=a\), and count one \(R\)-scalar position per group coordinate.

Choose the left operand in \(p^{e-1}R[C_a]\) and let the right operand
run over lifts of all vectors modulo \(p\). Every call's left operand
and result lie in the last ideal \(p^{e-1}B_i\), now writing \(B_i\)
for the host over \(R\). This follows by induction from linearity.
The right operand's transfers from preceding results lie in the same
ideal. They contribute zero when multiplied by the left operand
because \(2e-2\ge e\). Identifying the last ideal with its \(k=\mathbb F_p\)
coefficient vector, the effective call sequence is
\[
 P_i=\left(\overline E_i(x)+\sum_{j<i} T_{ij}(P_j)\right)
         \overline F_i(y),
\]
where the \(T_{ij}\) are the reductions of the left operand's
transfers. All raw products in \(R\) are determined by these
\(P_i\), and the target \(p^{e-1}xy\) also identifies with the product
over \(k\). Thus the arbitrary \(R\)-decoder induces an exact decoder
for this sequence over \(k\).

With \(x\) fixed, \(P_i\) now has degree at most \(i\) in \(y\).
The left operand at \(i\ge2\) has degree at most \(i-1\), and the
right operand has degree at most 1. The preceding proof applies
with degree budget \(D=\sum_i i d_i\) and gives
\[
 N\le \sum_i(i+2)d_i\le(K+2)V^{1-\delta}q^\delta. \tag{4}
\]
In particular, the constant-call superlinear volume bound holds
for every modulus \(p^e\) covered by this interface, without
requiring a decoder that commutes with reduction modulo \(p\).
The reduction uses the freedom to supply coefficients in the
last ideal. A backend promised only digits 0 and 1 over
\(\mathbb Z/4\mathbb Z\) lacks that freedom.

## Application to pre-carry coefficients

For a cyclic source of order \(a\) prime to \(p\), the polynomial
\(z^a-1\) has no repeated irreducible factors over \(k\). The
polynomial Chinese remainder theorem makes \(k[C_a]\) a product of
fields. The same applies to independent copies, including the product
of occupied cyclic axes of total prime-to-\(p\) order. The bound
therefore covers mixing coordinates across copies by the encoders.

In the [November 24 fixed candidate][candidate], the operands have
\(h=\lceil n/\lceil\log_2 n\rceil\rceil\) digit slots. Its cyclic
order is at least \(2h-1\), and its address factors are at most
polynomial in \(\log h\). To test a modular replacement of the whole
pre-carry step, take any \(a\le h\) prime to \(p\), using zeros in the
remaining slots. Fold the recovered ordinary coefficients of these
two length-\(a\) polynomials modulo \(z^a-1\). For a general fixed
prime field, take \(a<h\) to avoid the possibly shortened last digit.
The result is exactly their product in \(k[C_a]\); folding is part of the decoder. For
\(p=2\), take the largest odd \(a\le h\). The folding argument also covers the published layout when it uses
a final power-of-two axis. For a backend
specified over \(k=\mathbb F_2\), the restricted operands already
use only digits 0 and 1.

With a constant number of pure binary group products of the published
short-axis width and \(u=o(h)\), a dense implementation therefore
needs more than \(O(n)\) scalar positions across its calls. With a
constant number of calls, at least one call has superlinear volume
in \(n\) even when storing one bit per scalar position. The conclusion applies to explicit materialized banks. The tape cost
of implicit representations and decoders that read both full source
banks remains open.

[candidate]: https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/integers.tex

## First attempt: record each digit sum before carries

Choose mixed radices \(b_j\ge2\) with product at least \(a\), and set
\(P_j=\prod_{t<j} b_t\). Encode source coefficient \(x_v\) at the
digit tuple of \(v\) in the host \(\prod_j C_{m_j}\). If
\(m_j\ge 2b_j-1\) in every factor, each coordinate sum is recovered
without wrap. After the host convolution, send a coefficient at
tuple \(s\) to index \(\sum_j P_j s_j\bmod a\). Sum coefficients when
several tuples fold to the same output. This gives an exact cyclic
product, including carries between digits. Using \(m_j=b_j\) without
further data can lose the carry. For \(a=3,b_1=b_2=2\), the pairs
\(0+0\) and \(1+1\) land at the same tuple and require distinct
output coefficients.

Recording each coordinate sum separately needs
\(\prod_j m_j\ge (3/2)^r\prod_j b_j\ge (3/2)^r a\),
where \(r\) is the number of radix digits. Short factors imply
\(r=\Omega(\log a/\log\log a)\), so this construction misses the
linear-volume target. For example, a single \(C_8\) call suffices for
\(a=3\) in characteristic two by zero padding and folding. This uses
one wide factor as \(a\) grows. That route escapes the hypothesis
\(Q\le(\log a)^b\) and leaves the time for long-axis convolution open.

## Finite control for arbitrary decoders

Over \(\mathbb F_2\), the smallest order of a pure abelian 2-group host
for one call producing the three-coefficient cyclic product is 8
when the decoder receives the host product alone.
For the lower bound each encoder must be injective since the other
operand can be the multiplicative identity. Orders 1 and 2 cannot
hold a three-dimensional subspace. The order-four abelian groups are
\(C_4\) and \(C_2\times C_2\). The replay enumerates all
\(15\cdot14\cdot12=2520\) injective maps into each algebra by choosing
ordered independent images of the source basis. It uses the unit
symmetry \((E,F)\mapsto(sE,s^{-1}F)\) to keep one left encoder per
orbit, and still tests every right encoder. For a pair, a decoder
exists exactly when every common host product requires one common
source product. There are zero compatible pairs among the
\(336\cdot2520\) representatives per host. The replay checks a
\(C_8\) witness on all 64 pairs of input vectors. This finite
exclusion uses the product tables directly.

## Predecessors and scope

The cited fixed candidate is `build/integers.tex` at release
`92b516ef8e2abf66c3db7aa31438d3010bc7956f`, SHA-256
`25d8f600ccc46e38825c4855d18b5084869f9c6cab313ff1b0b84e75c196bc44`.
It is a written proof dependency. The finite replay does not download it.

Ali Romman's [#7849][direct] asks for another compiler for the cyclic
transforms on occupied coordinates. The augmentation-ideal filtration and the
exponential low-degree count are related to the group-algebra
slice-rank arguments of [Blasiak et al.][cap] and [Blasiak et
al.][groups]. The kernel argument above applies to an unrestricted
output function and keeps track of direct linear input data. The
short-axis consequence uses separate normalized degrees for different
host factor orders. The [carryless coefficient-recovery handoff][recovery]
studies exact integer coefficient recovery given ordinary product data
from a carryless polynomial backend. Here the target is recovery of
the modular polynomial product itself from short group-algebra calls.

The result concerns same-characteristic group convolutions and
exact recovery over the base field. The sequential extension permits
a fixed schedule with linear transfers of previous products. Input-
dependent call selection, simultaneous nonlinear operand and output
maps, and a decoder given both full operands remain open. The
prime-power extension requires the full coefficient domain.

[direct]: https://github.com/CrocSwap/integer-mult-bounds/pull/7849
[cap]: https://arxiv.org/abs/1605.06702
[groups]: https://arxiv.org/abs/1712.02302
[recovery]: https://github.com/CrocSwap/integer-mult-bounds/discussions/1166#discussioncomment-20066738
