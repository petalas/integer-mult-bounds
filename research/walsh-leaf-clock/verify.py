#!/usr/bin/env python3
"""Check finite controls for the Walsh leaf-volume proof. Apache-2.0."""

from itertools import product
from math import isqrt

FIELD = 257


def require(condition: bool, description: str) -> None:
    if not condition:
        raise ValueError(description)


def min_children(arity: int, rows: int) -> int:
    require(arity >= 2 and rows >= 1, "invalid template dimensions")
    square = arity * rows**2
    root = isqrt(square)
    return root + (root**2 < square)


def rounded_split(width: int, arity: int, rows: int, children: int) -> int:
    require(width > 0 and width % 2 == 0, "invalid parent width")
    require(arity % 4 == 2, "expected nonsquare arity of residue two")
    require(children >= min_children(arity, rows), "subcritical child rate")
    require(4 * arity**2 * rows**2 <= width, "rounding guard fails")
    child_width = 2 * (width // (2 * arity))
    require(0 < child_width <= width // 2, "invalid child width")
    require(
        children**2 * child_width > rows**2 * width,
        "rounded children lose normalized volume",
    )
    return child_width


def check_rounded_splits() -> int:
    checked = 0
    for arity, rows in product(range(2, 42, 4), range(1, 10)):
        count = min_children(arity, rows)
        require((count - 1)**2 < arity * rows**2, "count is not minimal")
        for excess in range(0, 4 * arity, 2):
            width = 4 * arity**2 * rows**2 + excess
            rounded_split(width, arity, rows, count)
            checked += 1
    return checked


def apply_bits(values: list[int], bits: tuple[int, ...]) -> list[int]:
    """Butterfly implementation of unnormalized selected-bit Walsh."""
    result = values.copy()
    for bit in bits:
        flag = 1 << bit
        for address in range(len(result)):
            if address & flag == 0:
                partner = address | flag
                left, right = result[address], result[partner]
                result[address] = (left + right) % FIELD
                result[partner] = (left - right) % FIELD
    return result


def dense_walsh(values: list[int]) -> list[int]:
    return [
        sum(
            (-1 if (output & index).bit_count() % 2 else 1) * value
            for index, value in enumerate(values)
        ) % FIELD
        for output in range(len(values))
    ]


def check_stationary_tree() -> int:
    # The elementary template splits one width into two and acts once on
    # each half of each of two rows. All separate children remain linear.
    arity = rows = depth = 2
    width = 2 * arity**depth
    row_count = rows**depth
    original = [
        [(index**3 + 15 * row * index + 17 * row) % FIELD for index in range(1 << width)]
        for row in range(row_count)
    ]
    calls = [(tuple(range(row_count)), tuple(range(width)))]
    for _ in range(depth):
        calls = [
            (row_ids[offset::rows], bits[part * midpoint:(part + 1) * midpoint])
            for row_ids, bits in calls
            for midpoint in (len(bits) // arity,)
            for offset in range(rows)
            for part in range(arity)
        ]
    require(len(calls) == (rows * arity)**depth, "wrong number of leaf occurrences")
    full = [row.copy() for row in original]
    omitted = [row.copy() for row in original]
    for index, (row_ids, bits) in enumerate(calls):
        require(len(row_ids) == 1 and len(bits) == 2, "wrong leaf shape")
        for row in row_ids:
            full[row] = apply_bits(full[row], bits)
            if index != 0:
                omitted[row] = apply_bits(omitted[row], bits)
    expected = [dense_walsh(row) for row in original]
    require(full == expected, "stationary substitution changes its Walsh endpoint")
    require(omitted != expected, "omission control leaves the same endpoint")
    return len(calls)


def check_layer_support() -> int:
    # Maximum row support for these symmetric Walsh products equals the
    # support of the output on the first basis vector.
    addressed_bits = 8
    basis = [1] + [0] * ((1 << addressed_bits) - 1)
    groups = ((0, 3), (1, 4), (2, 5), (6, 7))
    value = basis
    for group in groups:
        value = apply_bits(value, group)
    require(all(value), "disjoint groups fail to saturate support")
    missing = basis
    for group in groups[:-1]:
        missing = apply_bits(missing, group)
    require(sum(x != 0 for x in missing) == 64, "omitted group support is wrong")
    return len(value)


def check_conjugation() -> int:
    tested = 0
    for side_bits in range(1, 5):
        side = 1 << side_bits
        bits = tuple(range(2 * side_bits))
        half_scale = pow(side, -1, FIELD)
        signs = tuple(
            (-1 if (row & column).bit_count() % 2 else 1)
            for row, column in product(range(side), repeat=2)
        )
        for address in range(side**2):
            basis = [0] * side**2
            basis[address] = 1
            value = basis
            for _ in range(3):
                value = [
                    sign * coefficient * half_scale % FIELD
                    for sign, coefficient in zip(signs, apply_bits(value, bits), strict=True)
                ]
            row, column = divmod(address, side)
            require(value[column * side + row] == 1 and sum(value) == 1, "wrong swap")
            tested += 1
    return tested


def check_rejections() -> None:
    cases = (
        (96, 6, 2, 4, "subcritical child rate"),
        (96, 4, 2, 4, "expected nonsquare arity of residue two"),
        (16, 6, 2, 5, "rounding guard fails"),
    )
    for width, arity, rows, children, reason in cases:
        try:
            rounded_split(width, arity, rows, children)
        except ValueError as error:
            require(str(error) == reason, "unexpected rejection reason")
        else:
            raise ValueError(f"accepted rejected fixture: {reason}")


def main() -> None:
    splits = check_rounded_splits()
    leaves = check_stationary_tree()
    support = check_layer_support()
    swaps = check_conjugation()
    check_rejections()
    print(
        f"PASS_WALSH_LEAF_CLOCK splits={splits} leaves={leaves} "
        f"support={support} swap_columns={swaps}"
    )


if __name__ == "__main__":
    main()
