#!/usr/bin/env python3
"""Replay the chunk identities and bit-width ledger using exact integers."""

from random import Random


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def chunk_shape(width: int, count: int) -> tuple[int, int]:
    if width < 1 or count < 1 or count & (count - 1):
        raise ValueError("expected a positive width and power-of-two chunk count")
    label_bits = count.bit_length()
    if count * count * label_bits > width:
        raise ValueError("chunk count exceeds the linear-space condition")
    chunk_bits = (width + count - 1) // count
    call_bits = chunk_bits
    if count > 1:
        call_bits += count * label_bits
    return chunk_bits, call_bits


def evaluate_digits(value: int, count: int, chunk_bits: int, point: int) -> int:
    mask = (1 << chunk_bits) - 1
    result = 0
    for index in range(count - 1, -1, -1):
        digit = (value >> (index * chunk_bits)) & mask
        result = point * result + digit
    return result


def recover(samples: list[int], radix: int, call_bits: int) -> int:
    """Evaluate the integer Newton interpolant of the product samples."""
    degree = len(samples) - 1
    row = samples.copy()
    coefficients = [0] * len(row)
    divisor = 1
    for order in range(degree + 1):
        size = degree + 1 - order
        require(all(0 <= row[i] < 1 << (2 * call_bits) for i in range(size)),
                "difference row exceeds its product record")
        quotient, remainder = divmod(row[0], divisor)
        require(remainder == 0, "Newton coefficient is nonintegral")
        coefficients[order] = quotient
        for index in range(size - 1):
            row[index] = row[index + 1] - row[index]
        divisor *= order + 1

    value = coefficients[-1]
    for index in range(degree - 1, -1, -1):
        value = coefficients[index] + (radix - index) * value
    return value


def chunk_product(x: int, y: int, width: int, count: int) -> int:
    chunk_bits, call_bits = chunk_shape(width, count)
    require(0 <= x < 1 << width and 0 <= y < 1 << width, "invalid operand")
    require(chunk_bits <= call_bits <= 2 * chunk_bits, "invalid call width")
    radix = 1 << chunk_bits
    require(radix > 2 * count - 2, "Newton evaluation requires nonnegative factors")
    samples = [0] * (2 * count - 1)
    for point in range(len(samples)):
        left = evaluate_digits(x, count, chunk_bits, point)
        right = evaluate_digits(y, count, chunk_bits, point)
        require(max(left, right) < 1 << call_bits, "call operand overflows")
        samples[point] = left * right
    return recover(samples, radix, call_bits)


def check_arithmetic() -> int:
    cases = 0
    for width in range(1, 6):
        for x in range(1 << width):
            for y in range(1 << width):
                require(chunk_product(x, y, width, 1) == x * y, "direct case failed")
                cases += 1

    random = Random(3421)
    for count in (2, 4, 8, 16, 32):
        minimum_width = count * count * count.bit_length()
        for width in (minimum_width, minimum_width + 1, 2 * minimum_width + 3):
            limit = 1 << width
            operands = (0, 1, 1 << (width - 1), limit - 1, random.randrange(limit))
            for x in operands:
                for y in operands:
                    require(chunk_product(x, y, width, count) == x * y,
                            f"wrong product at width={width}, count={count}")
                    cases += 1
    return cases


def check_controls() -> None:
    for width, count in ((0, 1), (12, 0), (90, 3), (7, 2), (47, 4)):
        try:
            chunk_shape(width, count)
        except ValueError:
            continue
        raise ValueError(f"accepted illegal shape at width={width}, count={count}")

    # The clean samples are t^2 at 0, 1, 2. Changing the last sample
    # makes the second difference odd, so integral division must reject.
    require(recover([0, 1, 4], 32, 8) == 32**2, "quadratic control failed")
    try:
        recover([0, 1, 5], 32, 8)
    except ValueError as error:
        require(str(error) == "Newton coefficient is nonintegral",
                "sample mutation failed for an unrelated reason")
    else:
        raise ValueError("accepted a nonintegral Newton coefficient")


def round_spend(round_index: int) -> int:
    """Sum all issued ordinary clocks by bit-length shells."""
    spend = 0
    for j_bits in range(1, round_index // 2 + 1):
        for k_bits in range(round_index // 2 - j_bits + 1):
            pairs = (1 << (j_bits - 1)) * (1 << max(0, k_bits - 1))
            spend += pairs * (1 << (round_index - 2 * (j_bits + k_bits)))
    return spend


def check_schedule() -> int:
    for s in range(65):
        spend = round_spend(s)
        require(4 * spend <= 3 * (1 << s), "round overspends clock allowance")
        if s <= 12:
            direct = 0
            for j in range(1, 1 << (s // 2)):
                for k in range(1 << (s // 2)):
                    exponent = s - 2 * (j.bit_length() + k.bit_length())
                    if exponent >= 0:
                        direct += 1 << exponent
            require(direct == spend, "shell counts disagree with direct schedule")
    for j in (1, 2, 3, 31, 32, 257):
        for k in (0, 1, 2, 17, 128):
            for steps in (1, 3, 4, 255, 256, 257):
                penalty = 2 * (j.bit_length() + k.bit_length())
                time_exponent = (steps - 1).bit_length()
                require(1 << time_exponent >= steps, "completion round is too early")
                require(1 << (penalty + time_exponent) <=
                        32 * (j + 1)**2 * (k + 1)**2 * steps,
                        "polynomial share does not cover completion round")
    return 65


def toll(width: int) -> int:
    height = width.bit_length().bit_length()
    return width * (1 << ((height - 1) // 2)) * height


def check_delay() -> int:
    cases = 0
    for width in (2, 12, 16, 255, 256, 4096, 10**6, 2**64 + 1, 2**257):
        for log_count in range(width.bit_length()):
            count = 1 << log_count
            chunk_bits = (width + count - 1) // count
            if count * count <= width:
                require(4 * count**2 * toll(chunk_bits) >= toll(width),
                        "schoolbook split beats the delay ledger")
                cases += 1
            if count * count * count.bit_length() <= width:
                _, call_bits = chunk_shape(width, count)
                require(4 * (2 * count - 1) * toll(call_bits) >= toll(width),
                        "Toom split beats the delay ledger")
                cases += 1

    for width in (2**16, 2**64 + 1, 2**257):
        for log_count in range(width.bit_length()):
            count = 1 << log_count
            if count * count > width:
                chunk_bits = (width + count - 1) // count
                require(count**2 * toll(chunk_bits) >= toll(width),
                        "short-chunk grid beats the delay ledger")
                cases += 1
    return cases


def main() -> None:
    arithmetic = check_arithmetic()
    check_controls()
    rounds = check_schedule()
    delays = check_delay()
    print(f"PASS_FENCED_TOOM arithmetic={arithmetic} controls=6 "
          f"rounds={rounds} delay_ledgers={delays}")


if __name__ == "__main__":
    main()
