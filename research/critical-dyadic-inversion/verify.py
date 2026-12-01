"""Finite checks for the promised inverse and its reductions."""

from math import isqrt


def critical_shape(width):
    deficit = isqrt(width * width // width.bit_length())
    return (width - deficit + 1) // 2


def check_inverse_formula():
    count = 0
    for width in range(3, 19):
        modulus = 1 << width
        for shift in range((width + 2) // 3, width // 2 + 1):
            square_modulus = 1 << (width - 2 * shift)
            for z in range(1 << (width - shift)):
                operand = 1 + (z << shift)
                short_square = (z % square_modulus) ** 2
                inverse = (2 - operand + (short_square << (2 * shift))) % modulus
                if inverse != pow(operand, -1, modulus):
                    raise AssertionError((width, shift, z, "inverse formula"))
                count += 1
    return count


def check_suffix_count():
    count = 0
    for digits in range(3, 13):
        for shift in (digits, digits + 1, 2 * digits):
            width = 2 * shift + digits
            cut = shift + digits - 1
            suffixes = set()
            for z in range(1, 1 << (digits - 1), 4):
                inverse = pow(1 + (z << shift), -1, 1 << width)
                suffixes.add(inverse >> cut)
                count += 1
            if len(suffixes) != 1 << (digits - 3):
                raise AssertionError((width, shift, "suffix collision"))
    return count


def check_packing():
    shapes = 0
    for bits in range(1, 4097):
        ceil_sqrt_log = isqrt(bits.bit_length() - 1) + 1
        width = 512 * bits * ceil_sqrt_log
        shift = critical_shape(width)
        if 3 * shift < width or width - 2 * shift < 4 * bits + 2:
            raise AssertionError((bits, width, shift, "padding too short"))
        shapes += 1

    pairs = 0
    for bits in range(1, 6):
        # Minimal allowed square window, with all higher terms vanishing.
        digits = 4 * bits + 2
        shift = digits
        width = 3 * digits
        modulus = 1 << width
        for x in range(1 << bits):
            for y in range(1 << bits):
                packed = x + (y << (2 * bits + 1))
                operand = 1 + (packed << shift)
                inverse = pow(operand, -1, modulus)
                square = ((inverse + operand - 2) % modulus) >> (2 * shift)
                product = (square >> (2 * bits + 2)) % (1 << (2 * bits))
                if product != x * y:
                    raise AssertionError((bits, x, y, "packed product"))
                pairs += 1
    return shapes, pairs


def check_mutations():
    shift = 7
    modulus = 1 << (3 * shift)
    operand = 1 + (1 << shift)
    linear = (2 - operand) % modulus
    if (linear * operand) % modulus == 1:
        raise AssertionError("missing square survived")

    bits = 3
    # x = 0, y = 1. One fewer guard bit moves y^2 into the product.
    packed = 1 << (2 * bits)
    # The guard test needs all 4 * bits + 2 square bits.
    shift = 4 * bits + 2
    modulus = 1 << (3 * shift)
    operand = 1 + (packed << shift)
    inverse = pow(operand, -1, modulus)
    square = ((inverse + operand - 2) % modulus) >> (2 * shift)
    polluted = (square >> (2 * bits + 1)) % (1 << (2 * bits))
    if polluted != 1 << (2 * bits - 1):
        raise AssertionError("short guard survived")


def main():
    inverses = check_inverse_formula()
    suffixes = check_suffix_count()
    shapes, pairs = check_packing()
    check_mutations()
    print(
        "PASS_CRITICAL_DYADIC_INVERSION "
        f"formula={inverses} suffixes={suffixes} shapes={shapes} pairs={pairs} mutations=2"
    )


if __name__ == "__main__":
    main()
