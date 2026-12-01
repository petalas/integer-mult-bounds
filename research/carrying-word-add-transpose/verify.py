#!/usr/bin/env python3
"""Finite checks for the carrying-word address transpose proof. Apache-2.0."""

from itertools import permutations, product
from math import gcd
from random import Random


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def shift_index(index, size):
    return (index + 1) % size


def rank_binary(columns):
    pivots = [0] * len(columns)
    rank = 0
    for column in columns:
        for _ in range(len(columns)):
            if column == 0:
                break
            pivot = column.bit_length() - 1
            if pivots[pivot] == 0:
                pivots[pivot] = column
                rank += 1
                break
            column ^= pivots[pivot]
    return rank


def shift_rank(columns):
    size = len(columns)
    mask = (1 << size) - 1
    differences = []
    for index, column in enumerate(columns):
        shifted = ((column << 1) & mask) | (column >> (size - 1))
        differences.append(columns[shift_index(index, size)] ^ shifted)
    return rank_binary(differences)


def interval(size, start, width):
    return tuple((start + j) % size for j in range(width))


def interval_pairs(size):
    for width in range(1, size // 2 + 1):
        for source in range(size):
            left = interval(size, source, width)
            for target in range(size):
                right = interval(size, target, width)
                if set(left).isdisjoint(right):
                    yield left, right


def swap_order(size, left, right):
    order = list(range(size))
    for source, target in zip(left, right, strict=True):
        order[source], order[target] = target, source
    return order


def rotation_order(size, segment, offset):
    order = list(range(size))
    for index, slot in enumerate(segment):
        order[slot] = segment[(index + offset) % len(segment)]
    return order


def transpose_rank_checks():
    tested = 0
    for rows, cols in product(range(2, 18), repeat=2):
        active = rows * cols
        for spectators in (0, 1, 3):
            order = [j * rows + i for i in range(rows) for j in range(cols)]
            order.extend(range(active, active + spectators))
            expected = active - 1 - gcd(rows - 1, cols - 1)
            require(shift_rank([1 << target for target in order]) == expected,
                    ("transpose", rows, cols, spectators))
            tested += 1
    return tested


def macro_rank_checks():
    tested = 0
    for size in range(2, 13):
        for left, right in interval_pairs(size):
            identity = [1 << j for j in range(size)]
            columns = identity.copy()
            for source, target in zip(left, right, strict=True):
                columns[source] ^= 1 << target
            require(shift_rank(columns) <= 2, ("add", size, left, right))
            swap = swap_order(size, left, right)
            require(shift_rank([identity[j] for j in swap]) <= 2,
                    ("swap", size, left, right))
            tested += 2
        for first, width in product(range(size), range(2, size + 1)):
            segment = interval(size, first, width)
            for offset in range(1, width):
                order = rotation_order(size, segment, offset)
                require(shift_rank([1 << j for j in order]) <= 2,
                        ("rotate", size, segment, offset))
                tested += 1
    require(shift_rank([1, 4, 16, 2, 8, 32]) == 4,
            "a permutation without the interval promise can exceed rank two")
    return tested


def gather(fields, slots, bits):
    return sum(fields[slot] << (j * bits) for j, slot in enumerate(slots))


def packed_add(fields, source, target, bits, sign):
    result = list(fields)
    modulus = 1 << (bits * len(target))
    word = (gather(fields, target, bits) + sign * gather(fields, source, bits)) % modulus
    mask = (1 << bits) - 1
    for j, slot in enumerate(target):
        result[slot] = (word >> (j * bits)) & mask
    return result


def projected_add(ideal, bounds, source, target):
    for j, (left, right) in enumerate(zip(source, target, strict=True)):
        ideal[right] ^= ideal[left]
        bounds[right] += bounds[left] + (j > 0)


def check_carry_error(fields, ideal, bounds, bits):
    modulus = 1 << bits
    halfway = modulus // 2
    for actual, symbol, limit in zip(fields, ideal, bounds, strict=True):
        delta = (actual - halfway * symbol) % modulus
        require(min(delta, modulus - delta) <= limit,
                ("carry error", bits, actual, symbol, limit))


def carry_checks():
    rng = Random(2009)
    tested = 0
    for size, bits in product(range(3, 9), range(2, 8)):
        pairs = list(interval_pairs(size))
        samples = [tuple(rng.randrange(2) for _ in range(size)) for _ in range(12)]
        for sample in samples:
            ideal = list(sample)
            bounds = [0] * size
            fields = [bit << (bits - 1) for bit in ideal]
            for additions in range(1, bits):
                source, target = rng.choice(pairs)
                fields = packed_add(fields, source, target, bits, rng.choice((-1, 1)))
                projected_add(ideal, bounds, source, target)
                require(max(bounds) <= (1 << additions) - 1, "global error budget")
                check_carry_error(fields, ideal, bounds, bits)
                order = rotation_order(size, interval(size, rng.randrange(size), size), 1)
                fields = [fields[j] for j in order]
                ideal = [ideal[j] for j in order]
                bounds = [bounds[j] for j in order]
                tested += 1

    borrow = packed_add([2, 0, 0, 0], (0, 1), (2, 3), 2, -1)
    require(borrow == [2, 0, 2, 3], "signed packed borrow")
    require(borrow[3] != 0, "dropping the carry changes a high field")
    require(abs(borrow[3] - 4) == 1, "borrow has circular error one")
    fields = [[0, 1], [0, 0]]
    fields[0][1], fields[1][0] = fields[1][0], fields[0][1]
    require([highest for _, highest in fields] == [0, 0],
            "a split bit swap loses the top-bit encoding")
    return tested


def all_additions(size):
    for width in range(1, size // 2 + 1):
        for order in permutations(range(size), 2 * width):
            for sign in (-1, 1):
                yield order[:width], order[width:], sign


def gate_truth_table(size, source, target, sign):
    outputs = []
    for word in range(1 << size):
        fields = [(word >> j) & 1 for j in range(size)]
        result = packed_add(fields, source, target, 1, sign)
        outputs.append(gather(result, range(size), 1))
    return outputs


def is_coordinate_permutation(outputs, size):
    columns = [outputs[1 << j] for j in range(size)]
    if set(columns) != {1 << j for j in range(size)}:
        return False
    for word, actual in enumerate(outputs):
        expected = sum(column for j, column in enumerate(columns) if (word >> j) & 1)
        if actual != expected:
            return False
    return True


def two_addition_checks():
    tested = 0
    for size in range(2, 7):
        gates = [gate_truth_table(size, *gate) for gate in all_additions(size)]
        identity = list(range(1 << size))
        for width, sign in product(range(1, size // 2 + 1), (-1, 1)):
            first = gate_truth_table(size, range(width), range(width, 2 * width), sign)
            require(not is_coordinate_permutation(first, size), "one addition")
            inverse_count = 0
            for second in gates:
                composite = [second[out] for out in first]
                if is_coordinate_permutation(composite, size):
                    require(composite == identity, ("nontrivial two-add result", size, width))
                    inverse_count += 1
                tested += 1
            require(inverse_count > 0, "inverse pair should be present")
    return tested


def signed_swap(fields, first, second, bits):
    fields = packed_add(fields, (first,), (second,), bits, 1)
    fields = packed_add(fields, (second,), (first,), bits, -1)
    return packed_add(fields, (first,), (second,), bits, 1)


def rotation_checks():
    tested = 0
    for bits in range(2, 5):
        for a, b, c in product(range(1 << bits), repeat=3):
            interim = signed_swap([a, b, c], 0, 1, bits)
            result = signed_swap(interim, 2, 0, bits)
            require(result == [c, a, b], ("signed swaps", bits, a, b, c))
            tested += 1
    return tested


def identity_schedule(bits, width):
    a, c, x, y = (tuple(range(j * width, (j + 1) * width)) for j in range(4))
    forward = [(a, c, 1), (c, a, 1)]
    backward = [(c, a, -1), (a, c, -1)]
    budget = 1 << bits
    weights = [1]
    first, second = 1, 0
    for _ in range(bits):
        first, second = 2 * first + second, first + second
        if first > budget:
            break
        weights.append(first)
    conjugation = backward * (len(weights) - 1)
    for j, weight in enumerate(reversed(weights)):
        digit, budget = divmod(budget, weight)
        require(digit <= 2, "greedy scratch coefficient")
        if j > 0:
            conjugation.extend(forward)
        conjugation.extend([(x, a, 1)] * digit)
    require(budget == 0, "scratch coefficient remainder")
    inverse = [(left, right, -sign) for left, right, sign in reversed(conjugation)]
    return ([(a, y, -1)] + conjugation +
            [(a, y, 1)] + inverse + [(x[:-1], y[1:], -1)])


def deep_identity_checks():
    rng = Random(58)
    tested = 0
    for bits, width in product(range(1, 8), range(2, 7)):
        schedule = identity_schedule(bits, width)
        require(len(schedule) <= 12 * bits + 7, "identity schedule length")
        size = 4 * width
        x_start = 2 * width
        y_start = 3 * width
        for index in range(size + 10):
            if index < size:
                original = [int(j == index) << (bits - 1) for j in range(size)]
            else:
                original = [rng.randrange(1 << bits) for _ in range(size)]
            fields = original
            ideal = [value >> (bits - 1) for value in original]
            expected = ideal.copy()
            for j in range(width - 1):
                expected[y_start + j + 1] ^= ideal[x_start + j]
            bounds = [0] * size
            for left, right, sign in schedule:
                fields = packed_add(fields, left, right, bits, sign)
                projected_add(ideal, bounds, left, right)
            require(fields == original, ("deep packed identity", bits, width, index))
            require(ideal == expected, ("deep identity projection", bits, width, index))
            tested += 1
    return tested


def main():
    targets = transpose_rank_checks()
    macros = macro_rank_checks()
    carries = carry_checks()
    pairs = two_addition_checks()
    cycles = rotation_checks()
    identities = deep_identity_checks()
    print(f"PASS_CARRYING_WORD_ADD_TRANSPOSE targets={targets} macros={macros} "
          f"carry_steps={carries} two_additions={pairs} rotations={cycles} "
          f"deep_identities={identities}")


if __name__ == "__main__":
    main()
