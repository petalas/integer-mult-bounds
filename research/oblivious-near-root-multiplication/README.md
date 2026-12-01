# Oblivious near-square-root multiplication on fixed tapes

There is one deterministic multitape machine that returns the exact $2n$-bit
product of two $n$-bit unsigned integers. Its full head trace, including the
halting time, depends only on $n$. It visits $O(n)$ cells and takes
$O_\varepsilon(n(1+\log n)^{1/2+\varepsilon})$ transitions for every fixed
$\varepsilon>0$. The same machine works for all $\varepsilon$. Consequently,
full integer multiplication has polynomial-time uniform Boolean circuits of
bounded fan-in and fan-out with $n(1+\log n)^{1/2+o(1)}$ wires.

This is a written source-dependent construction. It uses the November 24
interchange, Walsh, CRT, precision, and candidate-scheduling proofs. The new
part supplies fixed-width arithmetic and a public candidate interpreter so
each candidate, its aborts, and the final output have operand-independent
physical head movements. The square-root endpoint remains open.
[Written proof and scope](PROOF.md)

Philippe V.'s [Discussion #2838](https://github.com/CrocSwap/integer-mult-bounds/discussions/2838)
motivates the head movement requirement. Shike Chen's
[#634, Lemma B′](https://github.com/CrocSwap/integer-mult-bounds/pull/634)
and Philippe V.'s later audit address the September multiplier. This
construction treats the November short Fourier caller and its single-machine
scheduler. [#8124](https://github.com/CrocSwap/integer-mult-bounds/pull/8124)
suggests Toom-3 for the word arithmetic and leaves the common product
trace open. Its graph uses the transposition trace. This package supplies
the product trace argument, including the interpreter, timed attempts
and prescribed output.

## Attempts on the endpoint

1. Apply the Pippenger–Fischer simulation to the whole multiplier. This gives
   an oblivious simulation with a factor $O(\log T)$ in its certified time
   upper bound. The November bound plus that simulation gives no
   $O(n\sqrt{\log n})$ guarantee.
2. Keep the public address trajectory and replace only private arithmetic
   and dispatch. Fixed-width Toom-3 costs $O(n k^{\log_3 5-1}\log(2+k))$
   across all full-word passes, where $k=\Theta(\log n)$.
   This is $o(n\sqrt{k})$. The replacement preserves the existing
   movement and Walsh bounds, which still have a growing allowance after
   normalizing by $n\sqrt{k}$.

## Reproduce

Run from the repository root with the Python 3.12 standard library.

```sh
python3.12 -B scripts/research_package.py --package research/oblivious-near-root-multiplication
python3.12 -B scripts/check_research_commit.py --package research/oblivious-near-root-multiplication --check-source-history
python3.12 -W error -B research/oblivious-near-root-multiplication/verify.py
python3.12 -W error -O -B research/oblivious-near-root-multiplication/verify.py
```

Each replay checks 4,096 pre-carry Toom products against coefficient
convolution, 816 signed word products and their width-only macro traces, and
4,072 width bounds. It also checks 1,024 small table-sweep traces under
several deadlines and fences. The controls reject a nonexact division, a
word overflow, width stripping and a table scan that stops on a match. The replay uses
integer arithmetic and macro events. The per-transition, all-width trace claim rests on the written
scan and stack construction. Independent human and formal proof-kernel review
are unclaimed.

## Open next questions

- Can the source's movement and Walsh calls meet an aggregate
  $O(Nk\sqrt{k})$ transition budget while retaining public dispatch?
  Start with one complete occupied forward transform. Count the full-stream
  passes, the actual child volumes, and every return pass. A separate
  square-root upper bound on each call still leaves its count to be proved.
- Can a compiler extract the head trace of a fixed candidate and a timed-out
  attempt directly from the transition program? Start with its selected-bit
  Walsh base case and expose the public address and operand tracks,
  including cleanup and the output origin. That would connect the
  written construction to a physical trace checker.

Produced by Nick Petalas. Apache-2.0.
