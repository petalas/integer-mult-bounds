# Parity projection for unguarded word additions

**Scoped algebraic proof and macro-charge bound.** A fixed schedule of aligned signed word additions, swaps and rotations has a binary projection obtained by dropping the carries and replacing each pair of corresponding fields by a controlled XOR. If the schedule ends in a field permutation, the projection is exact when its local addition depth is below the field width K. Depth of order K can break this implication. A schedule with two arbitrary dirty scratch words acts as the identity but has a nonidentity projection of rank distance w−1, where w≥2 is the number of fields in each word.

For a transpose of Dq consecutive K-bit fields, write R=Dq−1−gcd(D−1,q−1). Every aligned schedule in the stated charge model pays at least

```text
K^τ max(min(K, ceil(R/2)), (ceil(R/2)/2)^τ),   0 < τ ≤ 1.
```

If every output meets the carry error budget below, the charge is at least K^τ ceil(R/2). The charge then has order Dq K^τ, which single-field swaps attain up to constants. The same order holds for unrestricted aligned schedules when K ≥ Dq/2.

## Model

The layout has M ≥ Dq complete binary fields, with arbitrary dirty spectator fields outside the active block. Index them cyclically, choosing field zero at the start of the active block. The schedule is fixed independently of the address being permuted. It can use the following operations.

- Swap disjoint contiguous intervals of the same number of complete fields, preserving order inside both. An interval of w fields costs (wK)^τ.
- Rotate a contiguous interval of complete fields by any whole-field offset. Even a charge of K^τ per such rotation suffices for the bound.
- Read one contiguous w-field word X and update a disjoint w-field word Y by Y ← Y ± X modulo 2^(wK). Both use the same orientation, with the first field least significant. The source is unchanged. All field-boundary carries or borrows inside the target word take effect. Charge (wK)^τ.

Intervals can wrap through the indexing seam. All gates act on the complete binary address universe. The endpoint is a permutation of complete fields without changes inside them. This is an aligned submodel of the question in Discussion #2009. That question also allows positional gates which split fields, and its predecessor allows all two-bit address bijections. The charge asserted here is a model price. A physical implementation time bound would require its own movement and execution argument.

## Attempt 1 with a few unaligned additions

There is no positional shortcut using at most two signed modular word additions and any number of coordinate permutations. The source and target of each addition can be arbitrary ordered lists of distinct bit positions of equal length, disjoint within that gate. This deliberately gives a permuted gate more freedom than a contiguous word.

Move all positional maps to the end by conjugating the additions. The two surviving maps have product P, a coordinate permutation. Write this as F₁ = F₂⁻¹P. For a signed addition F, the output coordinates which are functions of more than one input bit are exactly its target coordinates. For each target bit, flipping its original bit or the corresponding source bit alone can change the output, as is seen by setting every other bit to zero. The inverse is the same gate with opposite sign. Precomposition by P keeps the set of output coordinates with this dependence property. Hence F₁ and F₂ have the same target set. Outside that set both additions fix every coordinate, so P also fixes those coordinates. Set every outside input to zero. Both additions now fix every target input, so P fixes all vectors supported on the target set. Thus P is the identity. The same dependence test excludes a single addition.

With arbitrary affine gates in the rest of the schedule, a single genuine carrying addition of width at least two is still excluded. Its second output bit contains the quadratic term given by the product of the lowest target and source bits. Invertible affine maps before and after it cannot make it affine.

This leaves longer nonlinear sequences. For example, a signed swap (X,Y) → (−Y,X) uses Y ← Y+X, X ← X−Y, Y ← Y+X. Two suitably oriented signed swaps give the ordinary three-word rotation (A,B,C) → (C,A,B) in six additions. The replay includes this positive control. This rotation is already available as a positional macro and gives no charge improvement.

## Attempt 2 with a bounded carry budget

Write B=2^K and H=B/2. Test an arbitrary input with field i equal to Hxᵢ for xᵢ in {0,1}. For the proof only, replace every word operation by the parallel binary updates zₜ ← zₜ ⊕ zₛ in corresponding field pairs. Keep all positional operations. Let L be the resulting invertible binary matrix.

At every stage an actual field has the form Hzᵢ+eᵢ modulo B, with z the current ideal binary vector and eᵢ a signed integer. Initially e=0. Permutations carry e with the fields. In an addition, the j-th target digit becomes its old digit plus or minus the source digit plus a carry-in cⱼ, modulo B. The carry-in is zero for j=0 and has absolute value at most one otherwise. Since −H = H modulo B, the new error may be taken as eₜ ± eₛ+cⱼ.

A bound vector b starts at zero, follows positional operations, and updates in each target field by

```text
bₜ ← bₜ + bₛ + 1[j > 0].
```

Then |eᵢ| ≤ bᵢ for every input and stage. With g signed additions, bᵢ ≤ 2^g−1. A pathwise version uses the same bound with the local addition depth for each field. The depth starts at zero, follows positional operations, and updates on targets by one plus the maximum of the two predecessor depths.

At the endpoint, field i really equals H(Px)ᵢ. If bᵢ < H then the corresponding row of L equals the row of P. A discrepancy would be H modulo B, whose least absolute representative has magnitude H. This argument needs the full endpoint permutation, including the restoration of spectators. The actual upper bits can differ from the projected bits during the schedule.

### Charge through a cyclic shift

Let S send each coordinate basis vector eᵢ to eᵢ₊₁ on the M-field cycle. Define r(A)=rank(AS−SA) over the binary field. Product expansion gives r(AB) ≤ r(A)+r(B).

For one projected addition A=I+E, the matrix E sends each source basis vector to the corresponding target basis vector and kills the other vectors. Then ES−SE has only two possible nonzero columns, at the source entry and exit boundaries. The bound r(A) ≤ 2 holds at every width. A swap has at most four boundaries between translations of consecutive positions. A rotation has at most three. At all other columns the two permutation matrices AS and SA agree. The rank of a difference of two permutation matrices is the number of coordinates minus the number of cycles of their relative permutation, since the fixed vectors are constant on each cycle. Here the relative permutation is even, since AS and SA have the same sign. With at most four moved coordinates an even permutation has rank at most two. Thus r(L) ≤ 2m for a schedule of m macros.

For P, the relative permutation (SP)⁻¹(PS) fixes the spectator positions and the last active field. On the remaining Dq−1 fields, P is multiplication by D modulo Dq−1, with inverse multiplication by q. The relative permutation acts there by translation by 1−q modulo Dq−1. This includes the boundary from the penultimate active index to the last, which P fixes. The rank is therefore exactly

```text
R = Dq − 1 − gcd(Dq−1,q−1) = Dq − 1 − gcd(D−1,q−1).
```

If j fields finish with bᵢ ≥ H, rank(P−L) ≤ j. Applying the shift to the left and right gives r(P) ≤ r(L)+2j, so every successful schedule satisfies m+j ≥ ceil(R/2). This form applies with any number of additions and a nonuniform error budget. When g<K there are no such fields. If g≥K, those additions alone cost at least K·K^τ. The two cases prove the stated minimum. A schedule with no additions sorts any field permutation with at most Dq−1 single-field swaps.

At most w new coordinates can enter the support of b at an addition of width w, and permutations preserve its support size. If a is the number of positional operations, then m+j ≤ a+Σ(1+w), summing over additions. Since 0<τ≤1 and w≥1,

```text
ceil(R/2)^τ ≤ (m+j)^τ ≤ a + Σ(1+w)^τ ≤ 2^τ Cτ / K^τ.
```

This gives the second lower bound (K ceil(R/2)/2)^τ for all aligned schedules.

### An exact identity whose projection changes

The projection cannot certify every deep aligned schedule. Fix w≥2 and use four disjoint words X, Y, A and C, each containing w fields. The words A and C may start with arbitrary dirty data. All arithmetic on a word uses modulus B^w.

On the scratch pair (A,C), let V first add A to C and then the new C to A. Its integer matrix is ((2,1),(1,1)). Let fⱼ be the first entry of V^j(1,0). Then f₀=1, f₁=2, and 2 fⱼ ≤ fⱼ₊₁ < 3 fⱼ. The two entries of V^j(1,0) are nonnegative, and the second is strictly less than the first. Greedy subtraction therefore writes B=2^K as Σⱼdⱼ fⱼ with digits dⱼ in {0,1,2} and maximum index t≤K. After processing each index j the remainder is below fⱼ, and f₀=1 clears the final remainder.

Let T add X to A. In function-composition order define

```text
W = T^d₀ V T^d₁ V ⋯ V T^dₜ V^-t .
```

Expanding the conjugates shows that W translates the scratch pair by X Σⱼdⱼ V^j(1,0). It therefore adds B X to A. The word for W uses at most 6t+2 additions. Subtract A from Y, run W, add the new A to Y, and run W⁻¹. The result adds B X to Y and restores both scratch words. Undo this shifted sum by subtracting the low w−1 fields of X from the high w−1 fields of Y. The complete schedule is the identity and uses at most 12K+7 signed additions.

In the binary projection, V and W act on each field pair independently by reducing their integer coefficients modulo two. W therefore leaves the projected A unchanged, since B is even. The two accesses to A cancel in the projection. The last operation adds the low w−1 projected bits of X to the high w−1 projected bits of Y, so the projected schedule differs from identity by a matrix of rank w−1. This proves that depth of order K can break the projection at a restored positional endpoint, with only two dirty scratch words.

For the September source, D=d−1 and q=floor((ℓ−1)/K) after its prefix moves. The proof concerns this remaining chunk transpose. For Dq much larger than K it leaves deep aligned schedules open, and it leaves arbitrary field splits outside the carry bound. A fixed-tape clock for the unguarded alphabet and the multiplication endpoint remain open.

[#8119](https://github.com/CrocSwap/integer-mult-bounds/pull/8119) describes an upper bound for the same layout task with a different instruction set. Its rotations read arbitrary named digit offsets and guard predicates, then a sparse tagged pass repairs exceptional records. This proof concerns literal additions of one contiguous word into another and gives a limitation of their carry-free projection. The guarded algorithm at head 22500914e9bcc6b8548393595c5d86b49d38f011 uses operations outside this charge model.

## Replay

From the repository root:

```sh
python3.12 -B scripts/research_package.py --package research/carrying-word-add-transpose
python3.12 -B scripts/check_research_commit.py --package research/carrying-word-add-transpose --check-source-history
```

The registered standard-library checker compares packed signed operations with the error recurrence, checks projected commutator ranks and the exact transpose rank, and exhausts small two-addition circuits after absorbing positional maps. It exercises a real borrow, a split-field case where the projection fails, the six-addition positive control, and the deep aligned identity with a nonidentity projection. The normal and optimized runs each checked 768 target commutators, 5,741 macro commutators, 1,512 carry steps, 14,760 two-addition compositions, 4,672 signed rotations and 910 inputs to deep identity schedules on CPython 3.12.15 (Darwin arm64). These are finite checks of the written proof.

## Open next questions

- Allow some fields to split in intermediate layouts. Start with a single cut through the interior of a field in an interval swap. Determine how many projected coordinates must be discarded and whether the loss can be charged to that cut. The top-bit test can leave its field after a single split.
- For deep aligned schedules with Dq ≫ K, bound the number of fields with bᵢ ≥ H in terms of the widths and locations of the paid additions. The maximum-depth estimate ignores both widths and the first digit of each word, where the incoming carry is exactly zero.
- If a cheaper full address schedule is found, compile one of its carrying updates in the tape model with the actual source and target layout, restore dirty spectators, and count the movement on the same invocation trace. This is required to connect the macro question to square-root tape time.

## Credit

Produced by Nick Petalas. The inflated layout, original charged alphabet and the carrying-add question are due to [McGluut, Discussion #2009](https://github.com/CrocSwap/integer-mult-bounds/discussions/2009), which points to the [September construction at 1581d4c](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/Integer-multiplication-below-n-log-n-September-23-2026/build/sections/06-transforms.tex). For the current endpoint context, see [zxv’s #8102](https://github.com/CrocSwap/integer-mult-bounds/pull/8102) at head a739963c682d47b07e949861da58d2a1bcdbc4c6 and the [November 29 maintainer checkpoint](https://github.com/CrocSwap/integer-mult-bounds/blob/80ed882d2a2352529f5be06672459cedf856c1eb/docs/research/pr-intake-checkpoint.json). New work is Apache-2.0.
