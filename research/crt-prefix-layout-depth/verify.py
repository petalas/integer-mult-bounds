"""Exact CRT stage endpoints, a coprimality control, and the short-word clock."""

from itertools import accumulate, combinations, groupby, product
from operator import mul
from pathlib import Path
from runpy import run_path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def parameters(axes):
    prefixes = tuple(accumulate(axes, mul, initial=1))[:-1]
    inverses = tuple(pow(p, -1, a) for p, a in zip(prefixes, axes, strict=True))
    return prefixes, inverses


def batches(count, budgets):
    labels = tuple(product(*(range(q + 1) for q in budgets)))[:count]
    require(len(labels) == count, "axis count exceeds the packing capacity")

    for depth in reversed(range(len(budgets))):
        layout = sorted(range(count), key=lambda i: labels[i][depth])
        order = {axis: rank for rank, axis in enumerate(layout)}
        parents = tuple(
            tuple(group) for _, group in groupby(range(count), key=lambda i: labels[i][:depth])
        )
        for digit in range(budgets[depth], 0, -1):
            translations = []
            for parent in parents:
                siblings = tuple(
                    tuple(group) for value, group in groupby(parent, key=lambda i: labels[i][depth])
                    if value < digit
                )
                targets = tuple(i for i in parent if labels[i][depth] == digit)
                if targets:
                    translations.append((siblings, targets))

            controls = {i for groups, _ in translations for group in groups for i in group}
            targets = {j for _, group in translations for j in group}
            if not targets:
                continue
            require(controls.isdisjoint(targets), "a target was read in the same stage")
            require(
                max((order[i] for i in controls), default=-1) < min(order[j] for j in targets),
                "a control was packed after a target",
            )
            yield tuple(translations)


def apply_word(state, axes, prefixes, inverses, word, direction):
    for translations in word:
        updated = list(state)
        for siblings, targets in translations:
            total = 0
            for sibling in siblings:
                subtotal = 0
                for i in sibling:
                    digit = (state[i] - inverses[i] * subtotal) % axes[i]
                    subtotal += prefixes[i] * digit
                total += subtotal
            for j in targets:
                updated[j] = (state[j] + direction * inverses[j] * total) % axes[j]
        state = tuple(updated)
    return state


def check_crt():
    cases = (
        ((3, 4, 5), (1, 1)),
        ((3, 4, 5, 7), (3,)),
        ((3, 4, 5, 7), (1, 1)),
        ((3, 4, 5, 7, 11), (1, 2)),
        ((3, 4, 5, 7, 11), (2, 1)),
        ((3, 4, 5, 7, 11), (4,)),
        ((3, 4, 5, 7, 11, 13), (1, 2)),
    )
    endpoints = 0
    for axes, budgets in cases:
        prefixes, inverses = parameters(axes)
        word = tuple(batches(len(axes), budgets))
        direct = {
            (i, j) for stage in word for siblings, targets in stage
            for group in siblings for i in group for j in targets
        }
        require(set(combinations(range(len(axes)), 2)) == direct, "missing direct CRT read")
        for source in product(*(range(a) for a in axes)):
            value = sum(p * digit for p, digit in zip(prefixes, source, strict=True))
            expected = tuple((value % a) * inv % a for a, inv in zip(axes, inverses, strict=True))
            output = apply_word(source, axes, prefixes, inverses, word, 1)
            recovered = apply_word(output, axes, prefixes, inverses, reversed(word), -1)
            require(output == expected and recovered == source, "CRT or inverse endpoint mismatch")
            endpoints += 2

    try:
        tuple(batches(5, (1, 1)))
    except ValueError as exc:
        require(str(exc) == "axis count exceeds the packing capacity", "unexpected capacity error")
    else:
        raise ValueError("four slots accepted five axes")
    return endpoints


def check_marginals():
    axes = (3, 4, 5)
    prefixes, inverses = parameters(axes)
    expected = tuple(
        tuple(inverses[2] * (prefixes[0] * x + prefixes[1] * y) % axes[2] for y in range(axes[1]))
        for x in range(axes[0])
    )
    require(len({sum(row) % axes[2] for row in expected}) == axes[0], "CRT residue lost dependence")

    functions = 0
    for table in product(range(axes[2]), repeat=axes[1]):
        transported = tuple(
            tuple(table[(y + inverses[1] * x) % axes[1]] for y in range(axes[1]))
            for x in range(axes[0])
        )
        require(len({sum(row) % axes[2] for row in transported}) == 1, "mediator leaked a marginal")
        require(transported != expected, "an indirect-only update matched CRT")
        functions += 1

    for x, y, z in product(range(2), repeat=3):
        updated_y = y ^ x
        require(z ^ updated_y == z ^ y ^ x, "non-coprime control failed")
    return functions


def check_word_clock():
    width_limit = 10_000
    for width in range(9, width_limit + 1):
        child = (width + 2) // 3 + 3
        require(3 * max(1, child - 6) <= width - 6, "shifted size fails to contract")
    require(5**100 < 3**149, "word exponent reaches the relaxed target")

    for depth in range(1, 32):
        parent_limit = (7 * 3**depth + 9) // 2
        child_limit = (7 * 3**(depth - 1) + 9) // 2
        require((parent_limit + 2) // 3 + 3 == child_limit, "base cutoff is too high")
        require((parent_limit + 3) // 3 + 3 == child_limit + 1, "base cutoff is too low")

    source = Path("research/numerical-tape-overhead/checks/word-toom.py")
    program = run_path(str(source))
    make_tape, multiply = program["Tape"], program["multiply"]
    home = {-1: program["HOME"]}
    for width in (8, 9, 15, 16, 36, 37):
        mask = (1 << width) - 1
        tapes = [make_tape() for _ in range(6)]
        frame, left, right, out, ruler, temporary = tapes
        for tape, value in ((left, mask), (right, 1 << (width // 2))):
            tape.data.update({i: (value >> i) & 1 for i in range(width)})
        multiply(*tapes)
        expected = {i: ((mask << (width // 2)) >> i) & 1 for i in range(2 * width)}
        require(out.data == home | expected, "retained small-word output has wrong bits or width")
        require(all(tape.head == 0 for tape in tapes), "retained small-word head did not return")
        require(all(tape.data == home for tape in (frame, left, right, ruler, temporary)),
                "retained small-word temporary did not clear")
    return width_limit - 8


if __name__ == "__main__":
    print(f"CRT endpoints: {check_crt()}")
    print(f"Indirect-only functions excluded: {check_marginals()}")
    print(f"Finite word-size inequalities checked: {check_word_clock()}")
