# Generate occupied Walsh masks on fixed tapes

For a bank of $W=PrB$ bits ordered by leading prefix, role and payload,
an eight-tape program writes the exact mask used by the occupied Walsh
gather–child–scatter theorem. From a binary descriptor it writes the mask,
homes its heads and clears its counters and temporary rulers. Erasing the mask
after the call is included in the bound of $79W$ transitions. All calls
can use the same absolute tape intervals.

This construction supplies the mask requirement named in Jerry Chen's
[#8103 review](https://github.com/CrocSwap/integer-mult-bounds/blob/80ed882d2a2352529f5be06672459cedf856c1eb/research/numerical-tape-overhead/REVIEW.md#remaining-physical-obligation).
The [all-size proof](PROOF.md) gives the exact clock and shows where the
selected Walsh layout supplies the descriptor. The result takes the
ordered axis event and the child's tape trace as inputs. The complete
Walsh driver, absolute child fences and exponent-$1/2$ multiplication bound
remain open.

## Reproduce

From the repository root with CPython 3.12:

```sh
python3.12 -B scripts/research_package.py --package research/walsh-occupied-mask
python3.12 -B scripts/check_research_commit.py --package research/walsh-occupied-mask --check-source-history
python3.12 -W error -I -B research/walsh-occupied-mask/verify.py
python3.12 -W error -I -B -O research/walsh-occupied-mask/verify.py
```

The fixed rule table uses the archived transition builder and interpreter.
A separate positional oracle checks the full mask, compact word, changed
and unchanged parent cells, cleanup and exact transition count on 1,083
cases. Ten call occurrences reuse the same tape arrays with changing shapes.
The wrong-mark control rejects an implementation that misses the selected
role even on an all-zero parent. The finite child complements the compact
word so the returned layout can be checked independently. The all-size
result is a written proof.

## Open next questions

- Compile one charged-rectangle axis event that emits its actual slot,
  parent volume and compact child's ticket on the same physical trace.
  It would connect the local mask theorem to the ordered call inventory.
- Prove the alternating ruler loop and clock in the source tape model.
  The existing proof-kernel wrapper begins after mask generation.

## Credit

This result was produced by Nick Petalas. Jerry Chen's archived numerical controller supplies
the Walsh layout, wrapper theorem and transition interpreter. Source paths and
hashes are listed in [SOURCES.json](SOURCES.json). Apache-2.0.
