"""Replay finite controls for the carryless coefficient arguments."""

from itertools import pairwise


def carryless_product(left: int, right: int) -> int:
    product = 0
    for shift in range(right.bit_length()):
        if (right >> shift) & 1:
            product ^= left << shift
    return product


def encode_operand(word: int, stride: int) -> int:
    return sum(1 << (stride * digit) for digit in range(word.bit_length()) if (word >> digit) & 1)


def coefficient_window(width: int, index: int) -> tuple[int, int]:
    first = max(0, index - width + 1)
    last = min(width - 1, index)
    return (width - 1) * index + first, last - first + 1


def check_bit_plane_collision() -> None:
    first = (0b011, 0b011)
    second = (0b101, 0b001)
    assert carryless_product(*first) == carryless_product(*second) == 0b101

    # For these binary-valued digits, radix four keeps every integer
    # coefficient strictly below its radix so their carry scans differ.
    first_product = encode_operand(first[0], 2) * encode_operand(first[1], 2)
    second_product = encode_operand(second[0], 2) * encode_operand(second[1], 2)
    assert first_product == 25 and second_product == 17


def check_wide_packing() -> int:
    cases = 0
    for width in range(1, 7):
        output_width = (width - 1) * (2 * width - 1) + 1
        windows = [coefficient_window(width, index) for index in range(2 * width - 1)]
        assert sum(size for _, size in windows) == width**2
        assert all(start + size <= next_start for (start, size), (next_start, _) in pairwise(windows))
        assert windows[-1][0] + windows[-1][1] == output_width

        radix_bits = width.bit_length()
        radix_mask = (1 << radix_bits) - 1
        for left in range(1 << width):
            for right in range(1 << width):
                expected = encode_operand(left, radix_bits) * encode_operand(right, radix_bits)
                packed = carryless_product(encode_operand(left, width), encode_operand(right, width - 1))
                assert packed.bit_length() <= output_width
                for index, (start, size) in enumerate(windows):
                    count = ((packed >> start) & ((1 << size) - 1)).bit_count()
                    assert count == ((expected >> (radix_bits * index)) & radix_mask)
                cases += 1
    return cases


def counter_polynomial(word: int, size: int) -> int:
    factors = [1 | (((word >> index) & 1) << 1) for index in range(size)]
    for _ in range((size - 1).bit_length()):
        # An unpaired factor is multiplied by the constant one.
        padded = factors + [1]
        factors = [carryless_product(padded[i], padded[i + 1]) for i in range(0, len(factors), 2)]
    assert len(factors) == 1
    return factors[0]


def check_grouped_counters() -> int:
    cases = 0
    for width in range(1, 11):
        for word in range(1 << width):
            for depth in range(1, 6):
                group_size = 1 << (depth - 1)
                recovered = 0
                for start in range(0, width, group_size):
                    size = min(group_size, width - start)
                    polynomial = counter_polynomial(word >> start, size)
                    recovered += sum(
                        ((polynomial >> (1 << bit)) & 1) << bit
                        for bit in range(size.bit_length())
                    )
                assert recovered == word.bit_count()
                cases += 1
    return cases


def check_quadratic_fibers() -> int:
    # Four input bits, hence sixteen rows. Enumerate every degree-at-most-two
    # Boolean function, with each truth table represented in one integer.
    rows = 16
    functions = [0]
    for monomial in range(rows):
        if monomial.bit_count() > 2:
            continue
        truth = sum(1 << row for row in range(rows) if (row & monomial) == monomial)
        functions += [function ^ truth for function in functions]
    assert len(set(functions)) == 2048
    assert all(function.bit_count() % 2 == 0 for function in functions)

    first_pair = sum(1 << row for row in range(rows) if (row & 0b0101) == 0b0101)
    second_pair = sum(1 << row for row in range(rows) if (row & 0b1010) == 0b1010)
    assert first_pair in functions and second_pair in functions
    assert first_pair & second_pair == 1 << (rows - 1)
    return len(functions)


def main() -> None:
    check_bit_plane_collision()
    packed = check_wide_packing()
    counters = check_grouped_counters()
    quadratic = check_quadratic_fibers()
    print(f"PASS bit-plane collision, {packed} wide products, {counters} grouped counters, {quadratic} quadratic fibers")


if __name__ == "__main__":
    main()
