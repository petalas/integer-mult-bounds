# A tape-time floor for the literal short Fourier schedule

This is a scoped written proof. The inputs to the schedule are full fixed-width streams, including occupied records with value zero. Operation selection at the level of Walsh calls and direct leaf passes depends on widths and layout. A call finishes before the next call starts. Each direct leaf reads or writes its complete bit volume using fixed-tape scans. The proof concerns execution of these steps as specified.

## 1. A lower bound on the volume of spatial children

Freeze a template with integer arity $A\ge2$, $W$ independent input rows and $\sigma$ spatial child occurrences. For every positive even $f$, it computes normalized Walsh on $Af$ address bits in each of the $W$ rows. Each child computes a normalized Walsh on $f$ designated bits of one complete work row, leaving the other slots as spectators. Its volume is one $W$th of the input volume. The ordinary operations are a finite list of aligned row arithmetic, address permutations and address-dependent scalar maps. The list size is independent of $f$. Ordinary work therefore uses at most $C$ scalar linear gates per input scalar for a template-dependent constant $C$. Permutations and scalar choices at any one size can be hardwired in the linear circuit. Additional finite work rows are allowed.

Put $r=\sigma/W$. Then

$$
r\ge\sqrt A. \tag{1}
$$

In fact, start at width $a=2A^j$ with $W^j$ independent rows. Use the template with child width $a/A$ and replace each of its Walsh children by another copy of the same template. At a call with $W^\ell$ leading spectator rows, divide that leading set into batches of $W$. The leading count of each child drops to $W^{\ell-1}$. Every other spectator coordinate of that child remains full and supplies independent copies of its Walsh transform. This construction reaches an ordinary four-point Walsh at depth $j$. The exact endpoint is the direct sum of $W^j$ normalized Walsh transforms of size $2^a$. The factors for normalization are nonzero scalars and do not affect the circuit lower bound.

If $U=W^j2^a$ is the number of input scalars, the total input size to the calls at level $i$ is $U r^i$. The construction gives an acyclic linear circuit over $\mathbf Q$ of size at most $C' U\sum_{i=0}^j r^i$. The companion Fourier theorem gives a lower bound $cU\sqrt a=c\sqrt2\,U A^{j/2}$ with absolute $c>0$, including arbitrary mixing between the independent rows. If $r<\sqrt A$, the sum is $o(A^{j/2})$ as $j$ increases, even if $r\le1$. This proves (1). We use the companion theorem for Fourier transforms on the binary elementary abelian group, in characteristic zero. This step uses an exact linear circuit and does not simulate rounded tape arithmetic by linear gates. [Theorem 1.1 of the companion Fourier manuscript](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-finite-Fourier-transforms-November-24-2026/build/intro.tex)

The frozen template can include fixed finite unrolling and repair. In that case take a common leading divisor $W$ and count every true spatial child once per work row after finite unrolling. A child on a group of $t$ work rows contributes $t$ to $\sigma$. Only spatial calls feed the induction. Exact aligned row mixing, repair tables and scalar gates at fixed addresses belong to the ordinary list. All child input volumes used here are positive.

## 2. Turning the spatial volume into tape steps

For the November 24 fixed candidate, the base is width two. The published recursion selects the largest base-$A$ piece of the even part of a layer of width $s$, along with its smaller pieces. If $s\ge2$, the largest piece has width $a=2A^j>(s-1)/A$. At its root the volume is at least the original layer volume $V$. Padding the leading divisor only increases it. The total leaf volume of this piece is at least $V r^j\ge V\sqrt{a/2}$. The direct four-point scans therefore cost $\Omega(V\sqrt{s})$ for each such layer, with a constant that may depend on the fixed candidate. A one-bit direct scan has the same form of lower bound. The paper specifies separate calls and scans of the four address classes on full words. [Fixed-candidate recursion and base](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/walsh.tex)

For the archived adaptive Walsh schedule, freeze the local arity at each node before applying (1). The finite rational template accepts arbitrary independent rows. The common leading divisor $W=W_a$ includes seed, label and finite-copy fields. The actual axis calls take the same even width $f$ across the complete spectator fibers of their respective roles. For this frozen choice of parameters the algebraic identity holds at every positive even $f$, and the finite row list and number of axis calls are unchanged. The direct leaves of the finite repair expansion at a node still issue $f$-bit spatial calls. These are included in $\sigma$ for that node. [Frozen rational template](https://github.com/CrocSwap/integer-mult-bounds/blob/fcbfcb217386bacf6831845a8d9d13b534050528/research/numerical-tape-overhead/proof/foundations/nonstationary-rational-walsh.md) · [Literal event and base scans](https://github.com/CrocSwap/integer-mult-bounds/blob/fcbfcb217386bacf6831845a8d9d13b534050528/research/numerical-tape-overhead/proof/walsh-node.md)

Use the source parameters

$$
x=\lceil\log_2(a+2)\rceil\ge 2^{24},\quad m=2^y-1,\quad
y\le x/32,\quad A=2(m+L_Fq),\quad A\le 2^{y+2},\quad W\le 2^{4y},
$$

with $q$ an even power of two and $f=2\lfloor a/(2A)\rfloor$. As $m$ is odd and $q$ is even, $A\equiv2\pmod4$ and $A$ is not a square. Equation (1) and integrality imply $\sigma^2\ge AW^2+1$. Rounding $f$ down cannot spend that entire gap. Indeed,

$$
2A^2W^2\le 2^{10y+5}\le 2^{x-3}\le a/2.
$$

Here the middle inequality follows from $y\le x/32$ and $x\ge 2^{24}$, and the final one from $a+2>2^{x-1}$. Also $2A\le2A^2W^2\le a/2$. Thus $Af>a-2A\ge a/2\ge 2A^2W^2$, giving $f>2AW^2$. It follows that

$$
r^2f\ge Af+f/W^2>Af+2A>a. \tag{2}
$$

The adaptive step strictly increases the sum of $V_i\sqrt{a_i}$ when it replaces an active node by its issued spatial children. This conclusion uses the actual occurrence count and the rounded width. An upper bound on the number of children cannot substitute for that occurrence count. [Adaptive arity, width and batch divisibility](https://github.com/CrocSwap/integer-mult-bounds/blob/fcbfcb217386bacf6831845a8d9d13b534050528/research/numerical-tape-overhead/proof/walsh-child-clock.md)

Iterating (2) gives total $V_i\sqrt{a_i}$ over the direct spatial leaves at least $V\sqrt a$. All direct leaves have width bounded by an absolute constant $a_*$ since the direct cutoff $x<2^{24}$ is fixed. Their volume is therefore at least $V\sqrt{a/a_*}$. The direct schedule scans each such leaf in full. A fixed alphabet and fixed number of tape heads bound the number of encoded bits processed per transition by a constant. These leaf scans are serial in the written schedule, so their times add. One normalized layer can process even parts in two groups and also use an odd butterfly. For $s\ge8$ the larger even part is at least $s/4$ and starts with the original number of records. For $1\le s<8$ at least one direct butterfly suffices for the lower-bound accounting. Thus the archived schedule also pays $\Omega(V\sqrt{s})$ per nonempty layer, with an absolute constant for this particular schedule. The rate constant can be very small because of the chosen direct cutoff.

## 3. Binding the result to the short Fourier caller

Consider just one ideal forward transform on the padded box. Let $s_j>0$ denote the number of selected address bits in its $j$th separately issued Walsh layer. Its row support has size $2^{s_j}$. A block permutation or diagonal has row support at most one. For matrices $B$ and $C$, the maximum row support of $BC$ is at most the product of their maximum row supports, because each row of $BC$ is a combination of the corresponding rows of $C$. The occupied row of the factored Fourier transform has $\prod_i a_i$ nonzero entries, since each occupied axis transform has no zeros. At the paper's box dimensions $S=\prod_i a_i\ge2h$ and $N=2^k<8h$. Consequently

$$
\sum_j s_j\ge\log_2 S\ge k-2.
$$

The published layer schedule has $s_j\le M_k=Ck/\log_2(2+k)$ for a fixed $C$. Therefore $\sum_j\sqrt{s_j}\ge(k-2)/\sqrt{M_k}=\Omega(\sqrt{k\log k})$. This reasoning uses the ideal circuit to count the prescribed layer widths. It applies to literal rounded execution of that same layer list because every full leaf scan still executes. It does not claim an entropy or support bound on a nonlinear rounded endpoint. [Integer box and synchronized layers](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/integers.tex)

The adaptive source also forms blocks of four to seven short axes and applies each synchronized layer to a full array. Its coprime shape takes full-size axes of width $20\lceil\log_2 k\rceil$, with at most one shorter field. Thus its block count gives the same $O(k/\log k)$ cap even though the local cost proof uses a looser upper bound. Its occupied volume is again at least $2h$. [Adaptive dispatcher and layer inventory](https://github.com/CrocSwap/integer-mult-bounds/blob/fcbfcb217386bacf6831845a8d9d13b534050528/research/numerical-tape-overhead/CONSTRUCTION.md) · [Block geometry](https://github.com/CrocSwap/integer-mult-bounds/blob/fcbfcb217386bacf6831845a8d9d13b534050528/research/numerical-tape-overhead/proof/outer-layers.md)

Those Walsh calls visit full numerical arrays with $V=\Theta(Nk)=\Theta(n)$ bits at $k=\Theta(\log_2 n)$. Applying the leaf result at each occurrence yields

$$
T(n)=\Omega\!\left(n\sqrt{\log n\,\log\log n}\right)
$$

for literal execution of this narrow-layer schedule with either specified recursive backend. This lower bound already holds on the first corresponding forward transform. It applies even if all nonleaf movement and scalar arithmetic were free. It shows why tightening an upper estimate on these same scans cannot remove the endpoint excess. A caller with fewer, wider, or physically fused calls can change the premise. So can a backend that avoids the repeated full leaf scans. The proof gives no lower bound of this strength for arbitrary tape multipliers, for arbitrary code implementing one Walsh layer, or for a uniform search across fixed candidates with parameters changing with input length.

## 4. Other attempts on the same question

**Conjugate a sign diagonal by Walsh.** Let $H$ be normalized Walsh on two adjacent length-$u$ binary fields, and let $D_{(x,y)}=(-1)^{x\cdot y}$. Write $P(x,y)=(y,x)$. The sum over the middle pair gives

$$
(HDH)_{(x,y),(v,w)}=2^{-u}(-1)^{(x+v)\cdot(y+w)},
\qquad DHDHDH=P .
$$

Thus three full Walsh calls and three sign passes can swap the fields. For one square of side $2^u$ with $B$-bit records, the physical transposition argument can group tape blocks and epochs at $B2^u$ cells, with the same terminal pairs weighted by $B$. The number of graph vertices and the mean terminal-pair distance estimate are unchanged after multiplying all row lengths by $B$. This yields a lower bound for the three-call composition under Weak ETH when the Walsh and sign interfaces implement these maps on independently packed values. The short Fourier caller often puts exponentially many independent spectator rows ahead of the selected fields. Then the demanded pairs join rows and columns of the same small square. The paper's mean distance estimate for independent draws from the full row and column lists does not price these correlated pairs. Grouping each square separately would require an additional direct-sum argument about the physical traces. [Transposition lower bound and geometry lemma](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/The-logarithmic-exponent-of-integer-multiplication-on-tapes-November-24-2026/build/lower.tex)

**Use the exact off-diagonal cut ranks.** The one-head Walsh rank proof bounds communication across a cut by the capacity of registers crossing it. At a multitape step, two heads on opposite sides of an aligned spatial cut can read one record and write a symbol to the other side. Neither head needs to cross that cut. Two heads scanning aligned source and destination intervals on different tapes can continue this transfer for every symbol. Thus the single-head crossing inequality cannot charge those interfaces. The proof above instead counts the prescribed serial leaf passes. [One-head cut rank result, PR #5982](https://github.com/CrocSwap/integer-mult-bounds/pull/5982)
