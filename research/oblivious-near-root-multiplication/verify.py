#!/usr/bin/env python3
"""Check exact word arithmetic and the width-only macro schedule."""

from dataclasses import dataclass, field
from itertools import product
import json
from random import Random

BASE_WIDTH = 24


def require(condition, message):
    if not condition:
        raise ValueError(message)


def chunks(value, width):
    """Three unsigned digits, least significant first."""
    mask = (1 << width) - 1
    return tuple((value >> (index * width)) & mask for index in range(3))


def evaluations(digits):
    low, middle, high = digits
    return low, low + middle + high, low - middle + high, low + 2 * middle + 4 * high, high


def exact_division(value, divisor, width):
    """A full-width long-division scan with a finite remainder."""
    require(divisor in (2, 3), "unexpected exact divisor")
    magnitude = abs(value)
    require(magnitude < 1 << width, "division word overflow")
    quotient = remainder = 0
    for shift in reversed(range(width)):
        bit, remainder = divmod(2 * remainder + ((magnitude >> shift) & 1), divisor)
        quotient = (quotient << 1) | bit
    require(remainder == 0, "nonzero exact-division remainder")
    return -quotient if value < 0 else quotient


def interpolate(values, width):
    low, positive, negative, double, high = values
    middle = exact_division(positive + negative, 2, width) - low - high
    odd = exact_division(positive - negative, 2, width)
    weighted_odd = exact_division(double - low - 4 * middle - 16 * high, 2, width)
    cubic = exact_division(weighted_odd - odd, 3, width)
    return low, odd - cubic, middle, cubic, high


def schoolbook(left, right, width, trace):
    result = 0
    for index in range(width):
        trace.append(("leaf-add", width))
        result += (((right >> index) & 1) * left) << index
    return result


@dataclass
class Frame:
    left: int
    right: int
    width: int
    arguments: tuple = ()
    values: list = field(default_factory=list)


def multiply(left, right, width, trace):
    """Evaluate an explicit depth-first stack of signed Toom-3 words."""
    stack = [Frame(left, right, width)]
    # Each nonleaf evaluates five children. Child widths halve up to the cutoff.
    maximum_nodes = (5 ** (width.bit_length() + 1) - 1) // 4
    for _ in range(2 * maximum_nodes):
        require(bool(stack), "lost root frame")
        frame = stack[-1]
        left = abs(frame.left)
        right = abs(frame.right)
        require(max(left, right) < 1 << frame.width, "input word overflow")
        limb = (frame.width + 2) // 3

        if frame.width <= BASE_WIDTH:
            result = schoolbook(left, right, frame.width, trace)
        elif len(frame.values) < 5:
            if not frame.arguments:
                trace.append(("evaluate", frame.width))
                frame.arguments = tuple(zip(
                    evaluations(chunks(left, limb)),
                    evaluations(chunks(right, limb)),
                    strict=True,
                ))
            child_left, child_right = frame.arguments[len(frame.values)]
            child_width = limb + 3
            require(2 * child_width <= frame.width, "child width failed to halve")
            trace.append(("call", child_width))
            stack.append(Frame(child_left, child_right, child_width))
            continue
        else:
            trace.append(("interpolate", frame.width))
            coefficients = interpolate(frame.values, 2 * limb + 8)
            result = sum(coefficient << (limb * index)
                         for index, coefficient in enumerate(coefficients))

        trace.append(("return", frame.width))
        if (frame.left < 0) != (frame.right < 0):
            result = -result
        stack.pop()
        if not stack:
            return result
        stack[-1].values.append(result)
    raise ValueError("exhausted the width-only stack bound")


def test_exact_coefficients():
    inputs = tuple(product(range(4), repeat=3))
    for left, right in product(inputs, repeat=2):
        values = tuple(a * b for a, b in zip(evaluations(left), evaluations(right), strict=True))
        expected = [0] * 5
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                expected[i + j] += a * b
        require(interpolate(values, 12) == tuple(expected), "wrong pre-carry coefficient")
    return len(inputs) ** 2


def test_signed_words():
    rng = Random(2838)
    total = 0
    widths = [1, 2, 3, 8, 23, 24, 25, 26, 27, 47, 48, 49, 65, 128, 257, 513, 1024]
    for width in widths:
        high = (1 << width) - 1
        boundary = [0, 1, -1, high, -high, 1 << (width - 1)]
        cases = list(product(boundary, repeat=2))
        cases += [(rng.getrandbits(width), -rng.getrandbits(width)) for _ in range(12)]
        expected_trace = []
        multiply(0, 0, width, expected_trace)
        for left, right in cases:
            trace = []
            require(multiply(left, right, width, trace) == left * right, "wrong signed product")
            require(trace == expected_trace, "operand-dependent macro trace")
            total += 1
    return total


def test_guards():
    require(5**2 < 3**3, "Toom exponent has no square-root slack")
    for width in range(BASE_WIDTH + 1, 4097):
        limb = (width + 2) // 3
        child_width = limb + 3
        require(2 * child_width <= width, "child does not fit half-width stack bound")
        require(3 * (child_width - 6) <= width - 6, "shifted width does not contract by three")

    for value, divisor, width in [(5, 3, 4), (16, 2, 4)]:
        try:
            exact_division(value, divisor, width)
        except ValueError:
            continue
        raise ValueError("exact division accepted corrupt data")

    trace = []
    right = 3
    schoolbook(1, right, 8, trace)
    stripped_trace = []
    schoolbook(1, right, right.bit_length(), stripped_trace)
    require(stripped_trace != trace, "trace control failed to detect width stripping")


def interpreted_add(left, right, width, deadline, fence, early_match=False):
    """Sweep a fixed transition table per step, with clock and cell limits."""
    table = tuple(product(range(2), repeat=3))
    trace = []
    carry = output = 0
    for column in range(width):
        if column >= fence:
            return "fence", output, trace
        symbols = carry, (left >> column) & 1, (right >> column) & 1
        selected = None
        for row in range(len(table)):
            if len(trace) >= deadline:
                return "timeout", output, trace
            trace.append(("read-row", column, row))
            if table[row] == symbols:
                selected = sum(table[row])
                if early_match:
                    break
        require(selected is not None, "no matching transition")
        for row in reversed(range(row + 1)):
            if len(trace) >= deadline:
                return "timeout", output, trace
            trace.append(("rewind-row", column, row))
        if len(trace) >= deadline:
            return "timeout", output, trace
        trace.append(("commit", column, 0))
        carry, bit = divmod(selected, 2)
        output |= bit << column
    return "done", output | (carry << width), trace


def test_interpreter():
    total = 0
    width = 4
    for deadline, fence, outcome in (
        (100, 8, "done"), (4, 8, "timeout"), (18, 8, "timeout"), (100, 2, "fence")
    ):
        base_status, _, base_trace = interpreted_add(0, 0, width, deadline, fence)
        require(base_status == outcome, "incorrect exit at zero input")
        for left, right in product(range(1 << width), repeat=2):
            status, value, trace = interpreted_add(left, right, width, deadline, fence)
            require(status == outcome and trace == base_trace, "private interpreter trace")
            if status == "done":
                require(value == left + right, "incorrect interpreted addition")
            total += 1

    _, _, zero_trace = interpreted_add(0, 0, width, 100, 8, early_match=True)
    _, _, ones_trace = interpreted_add(15, 15, width, 100, 8, early_match=True)
    require(zero_trace != ones_trace, "early match control did not change the trace")
    return total


def main():
    test_guards()
    print(json.dumps({
        "status": "PASS_OBLIVIOUS_WORD_ARITHMETIC",
        "pre_carry_products": test_exact_coefficients(),
        "signed_products_and_macro_traces": test_signed_words(),
        "width_bounds": 4096 - BASE_WIDTH,
        "interpreter_table_sweeps": test_interpreter(),
        "scope": "finite word arithmetic, macro traces and table sweeps",
    }))


if __name__ == "__main__":
    main()
