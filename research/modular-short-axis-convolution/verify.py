#!/usr/bin/env python3
"""Replay finite group products, filtration counts, and decoder collisions."""

from itertools import product
from math import comb, lcm, prod


def require(condition, message):
    if not condition:
        raise ValueError(message)


def binary_cyclic_add(order):
    return tuple(tuple((left + right) % order for right in range(order))
                 for left in range(order))


def binary_group_products(add):
    """Multiply bit-packed group coefficients over F2."""
    order = len(add)
    size = 1 << order
    shifts = [
        [sum(1 << position for index, position in enumerate(row) if value >> index & 1)
         for row in add]
        for value in range(size)
    ]
    products = [[0] * size for _ in range(size)]
    for left in range(1, size):
        lowest = left & -left
        basis_index = lowest.bit_length() - 1
        for right in range(size):
            products[left][right] = products[left ^ lowest][right] ^ shifts[right][basis_index]
    return products


def injective_encoders():
    # The three basis images lie outside the span of the preceding images.
    return [
        (0, a, b, a ^ b, c, a ^ c, b ^ c, a ^ b ^ c)
        for a, b, c in product(range(1, 16), repeat=3)
        if b != a and c not in (a, b, a ^ b)
    ]


def decoder_exists(left, right, products, targets):
    """A function on host products exists exactly when all collisions agree."""
    seen = [-1] * len(products)
    seen[0] = 0
    for x in range(1, 8):
        row = products[left[x]]
        for y in range(1, 8):
            host = row[right[y]]
            target = targets[x][y]
            if seen[host] not in (-1, target):
                return False
            seen[host] = target
    return True


def check_order_four(add, targets, encoders):
    products = binary_group_products(add)
    units = [row for row in products if 1 in row]
    require(len(units) == 8, "incorrect unit group")
    tested = 0
    for left in encoders:
        if any(tuple(unit[value] for value in left) < left for unit in units):
            continue
        for right in encoders:
            require(not decoder_exists(left, right, products, targets),
                    "found a compatible order-four pair")
            tested += 1
    require(tested == 336 * 2520, "incorrect orbit coverage")
    return tested


def check_order_eight(targets):
    products = binary_group_products(binary_cyclic_add(8))
    for x, y in product(range(8), repeat=2):
        raw = products[x][y]
        # Only degrees 0 to 4 can occur. Reduce degrees 3 and 4 modulo 3.
        require(raw < 32, "unexpected cyclic wrap")
        require(((raw & 7) ^ (raw >> 3)) == targets[x][y],
                "wide-axis padded product does not fold to the target")
    require(decoder_exists(tuple(range(8)), tuple(range(8)), products, targets),
            "fiber test rejected the known positive fixture")


def digits(value, radices):
    result = []
    for radix in radices:
        value, digit = divmod(value, radix)
        result.append(digit)
    require(value == 0, "input exceeds fixture radix capacity")
    return tuple(result)


def check_digit_pack(length, radices, host):
    address = [digits(index, radices) for index in range(length)]
    place = [prod(radices[:index]) for index in range(len(radices))]
    host_to_target = {}
    for left, right in product(range(length), repeat=2):
        summed = tuple((a + b) % width for a, b, width
                       in zip(address[left], address[right], host, strict=True))
        folded = sum(value * weight for value, weight in zip(summed, place, strict=True))
        want = (left + right) % length
        require(folded % length == want, "mixed-radix folding lost a carry")
        require(host_to_target.setdefault(summed, want) == want,
                "host coefficient maps to two output positions")


def monomial_in_group_basis(exponent, prime):
    return tuple((-1) ** (exponent - power) * comb(exponent, power) % prime
                 for power in range(exponent + 1))


def check_cyclic_factor(prime, order):
    """Check the truncated monomial product in the original cyclic group basis."""
    basis = [monomial_in_group_basis(exponent, prime) for exponent in range(order)]
    for left, right in product(range(order), repeat=2):
        actual = [0] * order
        for (i, a), (j, b) in product(enumerate(basis[left]), enumerate(basis[right])):
            actual[(i + j) % order] += a * b
        expected = basis[left + right] if left + right < order else ()
        require(tuple(value % prime for value in actual)
                == expected + (0,) * (order - len(expected)),
                "truncated monomial multiplication disagrees with group convolution")


def check_weighted_count(orders, expected_low):
    r = len(orders)
    common = lcm(*(order - 1 for order in orders))
    weights = tuple(common // (order - 1) for order in orders)
    top = r * common
    low = high = 0
    low_terms = []
    above_low = []
    for exponent in product(*(range(order) for order in orders)):
        degree = sum(a * w for a, w in zip(exponent, weights, strict=True))
        if 3 * degree <= top:
            low += 1
            low_terms.append(exponent)
        else:
            above_low.append(exponent)
        if 3 * degree > 2 * top:
            high += 1
    require(low == expected_low and high <= low, "unexpected reflected dimension")
    require(low ** 3 * 32 ** r <= prod(orders) ** 3 * 27 ** r,
            "normalized tail exceeds the claimed exponential estimate")
    for exponent in low_terms:
        reflection = [order - 1 - a for order, a in zip(orders, exponent, strict=True)]
        reflected_degree = sum(a * w for a, w in zip(reflection, weights, strict=True))
        require(3 * reflected_degree >= 2 * top, "wrong reflected weight")
    for left, right in product(above_low, repeat=2):
        summed = tuple(a + b for a, b in zip(left, right, strict=True))
        if all(a < order for a, order in zip(summed, orders, strict=True)):
            degree = sum(a * w for a, w in zip(summed, weights, strict=True))
            require(3 * degree > 2 * top, "product escaped the high-weight space")


def check_sequential_filter(add):
    """Make the low coordinate of a third call depend on a quadratic product."""
    products = binary_group_products(add)
    first_variable = 0b0011  # g_1 - 1
    second_variable = 0b0101  # g_2 - 1
    top = products[first_variable][second_variable]
    require(top == 0b1111, "wrong top monomial")
    valid = 0
    outputs = set()
    for y in range(256):
        a, b, c, d = (y >> i & 1 for i in range(4))
        left_one = first_variable
        right_one = a ^ b * second_variable
        one = products[left_one][right_one]

        left_two = (one >> 3) * first_variable
        right_two = c * second_variable
        two = products[left_two][right_two]

        left_three = first_variable ^ (two >> 3)
        right_three = d * second_variable
        three = products[left_three][right_three]

        # The augmentation is the sole coordinate outside U for C2 x C2.
        operands = (left_one, right_one, left_two, right_two, left_three, right_three)
        admissible = all(value.bit_count() % 2 == 0 for value in operands)
        require(admissible == (a == 0 and b * c == 0),
                "sequential constraints disagree with the polynomial guard")
        if admissible:
            valid += 1
            outputs.add((one, two, three))
    require(valid == 96 and valid >= 2 ** (8 - 1 - 2), "wrong guard cardinality")
    require(len(outputs) == 4 and all(value in (0, top) for row in outputs for value in row),
            "sequential products escaped the filtered output")


def cyclic_product(left, right, modulus):
    order = len(left)
    return tuple(sum(left[j] * right[(i - j) % order] for j in range(order)) % modulus
                 for i in range(order))


def sum_rotated(left, right, modulus):
    return tuple((value + right[i - 1]) % modulus for i, value in enumerate(left))


def check_prime_power_lift():
    """Check that mod-four feedback on the right dies against the last ideal."""
    binary = tuple(product(range(2), repeat=4))
    for left, right in product(binary, repeat=2):
        left_top = tuple(2 * bit for bit in left)
        first_residue = cyclic_product(left, right, 2)
        second_left = sum_rotated(left, first_residue, 2)
        second_residue = cyclic_product(second_left, right, 2)
        for upper in (0, 2):
            right_lift = tuple(bit + upper for bit in right)
            first = cyclic_product(left_top, right_lift, 4)
            second = cyclic_product(sum_rotated(left_top, first, 4),
                                    sum_rotated(right_lift, first, 4), 4)
            require(first == tuple(2 * bit for bit in first_residue),
                    "first call failed the last-ideal reduction")
            require(second == tuple(2 * bit for bit in second_residue),
                    "right feedback survived multiplication by the last ideal")


def main():
    targets = binary_group_products(binary_cyclic_add(3))
    encoders = injective_encoders()
    require(len(encoders) == len(set(encoders)) == 2520, "incomplete encoder enumeration")

    elementary = tuple(tuple(a ^ b for b in range(4)) for a in range(4))
    tested = check_order_four(elementary, targets, encoders)
    tested += check_order_four(binary_cyclic_add(4), targets, encoders)
    check_order_eight(targets)
    check_sequential_filter(elementary)
    check_prime_power_lift()

    check_digit_pack(3, (2, 2), (4, 4))
    check_digit_pack(5, (3, 2), (8, 4))
    try:
        check_digit_pack(3, (2, 2), (2, 2))
    except ValueError as error:
        require(str(error) == "mixed-radix folding lost a carry", "unexpected rejection")
    else:
        raise ValueError("unpadded wrap control passed")

    for prime, order in ((2, 2), (2, 4), (2, 16), (3, 3), (3, 9)):
        check_cyclic_factor(prime, order)
    for orders, low in (((), 1), ((2, 2), 1), ((2, 4, 16), 35),
                        ((3, 9, 3), 22)):
        check_weighted_count(orders, low)

    print(f"PASS_MODULAR_SHORT_AXIS_CONVOLUTION encoder_pairs={tested} wide_axis_pairs=64")


if __name__ == "__main__":
    main()
