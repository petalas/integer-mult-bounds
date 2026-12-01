# The direct leaves of the short Fourier tape schedule

Produced by Nick Petalas. Apache-2.0.

**Scoped written proof.** The literal short Fourier schedule in the November 24 tape multiplier, with either its fixed Walsh recursion or Jerry Chen's archived adaptive backend, spends $\Omega(n\sqrt{\log n\,\log\log n})$ tape transitions on serial direct Walsh scans. To reach $O(n\sqrt{\log n})$ through this route, the schedule or its physical execution must change.

The new step is a tape charge for actual child occurrences. Repeating any one frozen Walsh template at arbitrarily many widths forces $\sigma/W\ge\sqrt A$ by the companion Fourier circuit lower bound. For the adaptive schedule, $A\equiv2\bmod4$ gives an integer gap $\sigma^2-AW^2\ge1$. The gap survives rounding the actual child width, so every spatial split increases the total of volume times square root of width. This pays for the physical direct scans in the narrow outer layers. The result uses the precise ordinary-linear template and serial full-scan backend contract. It places no restriction on unrelated multipliers and yields no new κ. [Proof](PROOF.md) · [Maintainer mechanism question](https://github.com/CrocSwap/integer-mult-bounds/discussions/1167) · [Advance claim](https://github.com/CrocSwap/integer-mult-bounds/discussions/1166#discussioncomment-20066358)

## Sources and scope

The checked-in source pins bind Jerry Chen's descriptions of the exact rational template, spatial child widths and explicit leaf scans in [#8103](https://github.com/CrocSwap/integer-mult-bounds/pull/8103) at head fcbfcb217386bacf6831845a8d9d13b534050528. The pinned files have the same Git bytes on main and at that head. The companion Fourier and tape manuscripts supply the direct-sum circuit lower bound, the fixed-candidate schedule and the synchronized Fourier caller. Their cited TeX files are at [revision 92b516ef8e2abf66c3db7aa31438d3010bc7956f](https://github.com/openai/math/tree/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints). The proof uses those published theorems as stated. The replay runs offline and checks finite identities and controls. It does not compile the manuscripts or execute a complete multiplier.

[#8115](https://github.com/CrocSwap/integer-mult-bounds/pull/8115) gives the optimal abstract price for separately billed narrow Walsh layers. Its price is stipulated for each call. The present result establishes a physical floor for the two stated recursive implementations using their direct scans. [#8126](https://github.com/CrocSwap/integer-mult-bounds/pull/8126) changes the finite repair profile. A revised profile that preserves the exact stationary template and leaf-scan premises faces the same stationary bound. Its particular rounded widths and physical clock need their own binding.

## Reproduction

Run from the repository root with CPython 3.12 and the standard library.

    python3.12 -B scripts/research_package.py --package research/walsh-leaf-clock
    python3.12 -B scripts/check_research_commit.py --package research/walsh-leaf-clock --check-source-history
    python3.12 -I -W error -B research/walsh-leaf-clock/verify.py
    python3.12 -I -W error -O -B research/walsh-leaf-clock/verify.py

The replay checks an explicit stationary tensor factorization, rounded widths with the least admissible integer child count, layer support under saturation, the three-Walsh conjugation identity, and rejection controls. The all-size argument is in the written proof. Independent human and formal proof-kernel review are unclaimed.

## Open next questions

- Can several consecutive selected layers use one physical program without issuing a fresh full-scan leaf tree per layer? Start with two rounds that use the same occupied fibers and retain their intervening phases while pricing the fused return. Sufficient rank, precision and restoration conditions for that program remain open.
- Can an implementation avoid the bounded-width full passes and still recover arbitrary full-record outputs? Compare a single terminal on two layouts with identical incoming and returned words before sharing its calls. The exact circuit bound alone does not imply a bit-time lower bound for that change.
- Can a physical direct-sum lower bound price many small packed transposes? Start with the block-diagonal case of the November 24 trace graph. Its paired-terminal estimate must handle the constraint that both endpoints are in the same square.
