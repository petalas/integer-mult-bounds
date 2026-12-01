#!/usr/bin/env python3
"""Finite controls for the bit-reversal reductions."""

from collections import Counter
from itertools import permutations


def require(condition, description):
    if not condition:
        raise ValueError(description)


def reverse_indices(width):
    if width == 0:
        return [0]
    return [int(f"{index:0{width}b}"[::-1], 2) for index in range(1 << width)]


def check_transposes():
    for width in range(2, 13):
        reversal = reverse_indices(width)
        size = len(reversal)
        cells = [(i // 2, dest // 2, i) for i, dest in enumerate(reversal)]
        require(len({(row, col) for row, col, _ in cells}) == size, "cell collision")
        require([i for _, _, i in sorted(cells)] == list(range(size)), "row order")
        column_order = sorted((col, row, i) for row, col, i in cells)
        require([i for _, _, i in column_order] == reversal, "column order")
        require(sum(x > y for x, y in zip(reversal, reversal[1:])) == size // 2 - 1,
                "row and column boundary count")
        for right_width in range(1, width):
            left = reverse_indices(width - right_width)
            right = reverse_indices(right_width)
            destinations = [y * len(left) + x for x in left for y in right]
            require(destinations == reversal, "transpose and local reversals")


def tap_witness(order):
    size = len(order)
    taps = [0]
    reads = [order[0]]
    for before, after in zip(order, order[1:]):
        if before > after:
            taps.append(taps[-1] + max(before + 1, size - after))
        reads.append(taps[-1] + after)
    return taps, reads


def isolated_rows(size, taps):
    counts = [0] * (size + taps[-1])
    labels = [None] * len(counts)
    for tap in taps:
        for source in range(size):
            position = tap + source
            counts[position] += 1
            labels[position] = source
    return [label if count == 1 else None for label, count in zip(labels, counts)]


def is_subsequence(order, rows):
    cursor = 0
    for label in rows:
        if label == order[cursor]:
            cursor += 1
            if cursor == len(order):
                return True
    return False


def check_taps():
    for size in range(1, 5):
        # A gap of size at most size at each descent always suffices.
        degree_cap = size * (size - 1)
        catalog = []
        for mask in range(1, 1 << (degree_cap + 1)):
            degree = mask.bit_length() - 1
            taps = [position for position in range(degree + 1) if mask >> position & 1]
            catalog.append((degree, isolated_rows(size, taps)))
        for order in permutations(range(size)):
            degree = next(degree for degree, rows in catalog if is_subsequence(order, rows))
            require(degree == tap_witness(order)[0][-1], "exhaustive minimum")
    for size in range(1, 8):
        for order in permutations(range(size)):
            taps, reads = tap_witness(order)
            rows = isolated_rows(size, taps)
            require(all(a < b for a, b in zip(reads, reads[1:])), "ordered reads")
            require(tuple(rows[power] for power in reads) == order, "isolated witness")


def check_packed_products():
    for width in range(2, 10):
        reversal = reverse_indices(width)
        size = len(reversal)
        taps, reads = tap_witness(reversal)
        require(48 * taps[-1] == 19 * size**2 - 36 * size - 16, "closed degree formula")
        require(all(b - a >= size // 2 + 1 for a, b in zip(taps, taps[1:])),
                "base-four no-carry condition")
        multiplier = sum(1 << (2 * tap) for tap in taps)
        for value in (0, 1, 1 << (size - 1), (1 << size) - 1, ((1 << size) - 1) // 3):
            packed = sum((value >> i & 1) << (2 * i) for i in range(size))
            product = packed * multiplier
            output = [product >> (2 * power) & 3 for power in reads]
            require(output == [value >> i & 1 for i in reversal], "base-four product read")
        order = list(range(size))
        for bit in reversed(range(width - 1)):
            permutation = [i for key in (0, 1) for i in range(size) if i >> bit & 1 == key]
            require(len(tap_witness(permutation)[0]) == 2, "stable split uses two taps")
            order = [order[i] for i in permutation]
        require(order == reversal, "stable-split composition")


def cycle_lengths(permutation):
    size = len(permutation)
    visited = bytearray(size)
    counts = Counter()
    for start in range(size):
        if visited[start]:
            continue
        cursor = start
        for length in range(1, size + 1):
            visited[cursor] = 1
            cursor = permutation[cursor]
            if cursor == start:
                counts[length] += 1
                break
            require(not visited[cursor], "cycle enters another orbit")
        else:
            raise ValueError("cycle did not close")
    return counts


def check_cycles():
    for width in range(17):
        reversal = reverse_indices(width)
        size = len(reversal)
        commutator = [(reversal[(reversal[i] + 1) % size] - 1) % size for i in range(size)]
        counts = cycle_lengths(commutator)
        require(sum(counts.values()) == 1 << ((width + 1) // 2), "commutator cycle count")
        require(sum(length * count for length, count in counts.items()) == size,
                "cycle partition size")


def rank_mod(matrix, prime):
    """Compute rank by row elimination over the selected prime field."""
    rows = [[entry % prime for entry in row] for row in matrix]
    rank = 0
    for col in range(len(rows[0])):
        pivot = next((j for j in range(rank, len(rows)) if rows[j][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        pivot_row = rows[rank]
        inverse = pow(pivot_row[col], -1, prime)
        for row in rows[rank + 1:]:
            scale = row[col] * inverse % prime
            if scale:
                row[col:] = [(a - scale * b) % prime
                             for a, b in zip(row[col:], pivot_row[col:])]
        rank += 1
    return rank


def check_displacement_ranks():
    for width in range(2, 7):
        reversal = reverse_indices(width)
        size = len(reversal)
        expected = size - (1 << ((width + 1) // 2))
        for prime in (2, 3, 5):
            for weighted in (False, True):
                matrix = [[0] * size for _ in range(size)]
                weights = [1 + (i % (prime - 1) if weighted else 0) for i in range(size)]
                for col, dest in enumerate(reversal):
                    following = (col + 1) % size
                    matrix[(dest + 1) % size][col] += weights[col]
                    matrix[reversal[following]][col] -= weights[following]
                measured = rank_mod(matrix, prime)
                require(measured >= expected, "weighted reversal rank")
                if not weighted:
                    require(measured == expected, "exact unweighted reversal rank")


def check_strides():
    for width in range(2, 11):
        reversal = reverse_indices(width)
        size = len(reversal)
        shifts = range(1, min(13, size))
        for shift_in in shifts:
            for shift_out in shifts:
                fixed = sum(reversal[(i + shift_in) % size] == (dest + shift_out) % size
                            for i, dest in enumerate(reversal))
                require(fixed <= 2 * shift_in * shift_out, "strided fixed-point bound")
    for rows in range(1, 9):
        for cols in range(1, 9):
            for stride_in in range(1, 4):
                for stride_out in range(1, 4):
                    matrix = [[(stride_out * i - stride_in * j)**3 for j in range(cols)]
                              for i in range(rows)]
                    difference = [
                        [matrix[(i - stride_in) % rows][j]
                         - matrix[i][(j + stride_out) % cols] for j in range(cols)]
                        for i in range(rows)
                    ]
                    require(rank_mod(difference, 5) <= stride_in + stride_out,
                            "rectangular strided gate rank")


def check_periodic_masks():
    rows, cols = 31, 35
    input_mask = [3 * (j // 2) + j % 2 for j in range(cols)]
    output_mask = [8 * (i // 3) + (0, 3, 4)[i % 3] for i in range(rows)]
    shift_in, shift_out = 2 * 8, 3 * 3
    for changed in (False, True):
        inputs = input_mask.copy()
        if changed:
            inputs[17] += 1
        matrix = [[(a - b)**3 for b in inputs] for a in output_mask]
        mismatches = sum(matrix[i - shift_out][j] != matrix[i][j + shift_in]
                         for i in range(shift_out, rows)
                         for j in range(cols - shift_in))
        require((mismatches > 0) == changed, "periodic mask and broken-gap control")


def main():
    check_transposes()
    check_taps()
    check_packed_products()
    check_cycles()
    check_displacement_ranks()
    check_strides()
    check_periodic_masks()
    print("PASS_BIT_REVERSAL_CONVOLUTION_BOUNDS")


if __name__ == "__main__":
    main()
