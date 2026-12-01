"""Replay the occupied-mask writer and its gather/scatter boundary."""
from dataclasses import dataclass
from pathlib import Path
from runpy import run_path

SOURCE = Path("research/numerical-tape-overhead/checks/node-tapes.py")
TAPE_MODEL = run_path(str(SOURCE))
Action = TAPE_MODEL["Action"]
Builder = TAPE_MODEL["Builder"]
Simulation = TAPE_MODEL["Simulation"]
BLANK, HOME, END, HALT = (TAPE_MODEL[key] for key in ("BLANK", "HOME", "MARK", "HALT"))

COUNTS = ("prefixes", "roles", "slot", "payload")
MARKER_TAPES = ("descriptor", *COUNTS, "role", "ruler", "mask")
CALL_TAPES = (*MARKER_TAPES, "parent", "dense")


@dataclass(frozen=True)
class Shape:
    prefixes: int
    roles: int
    slot: int
    payload: int

    @property
    def counts(self):
        return self.prefixes, self.roles, self.slot, self.payload

    @property
    def volume(self):
        return self.prefixes * self.roles * self.payload

    def selected(self, position):
        return (position // self.payload) % self.roles == self.slot

    def descriptor(self):
        return "".join(f"{value:b}"[::-1] + END for value in self.counts)


def require(condition, context):
    if not condition:
        raise AssertionError(context)


def write_next(b, tape, letter, target):
    return b.op(target, ((tape, letter),), ((tape, 1),))


def end_then_rewind(b, tape, target, letter=END):
    return b.op(b.rewind(tape, target), ((tape, letter),), ((tape, -1),))


def erase_word(b, tape, target):
    erase = b.label("erase delimited word")
    finish = Action(b.rewind(tape, target), ((tape, BLANK),), ((tape, -1),))
    clear = Action(erase, ((tape, BLANK),), ((tape, 1),))
    return b.sel(erase, tape, {END: finish, "0": clear, "1": clear})


def decrement(b, tape, entry, success, empty):
    home = b.rewind(tape, success)
    wipe = b.label("erase underflowed count")
    b.sel(wipe, tape, {
        "1": Action(wipe, ((tape, BLANK),), ((tape, -1),)),
        HOME: Action(empty, moves=((tape, 1),)),
    })
    return b.sel(entry, tape, {
        "0": Action(entry, ((tape, "1"),), ((tape, 1),)),
        "1": Action(home, ((tape, "0"),), ((tape, -1),)),
        END: Action(wipe, ((tape, BLANK),), ((tape, -1),)),
    })


def stage_counts(b, target):
    target = b.rewind("descriptor", target)
    for tape in reversed(COUNTS):
        part = b.label("copy binary count")
        finish = b.rewind(tape, target)
        b.sel(part, "descriptor", {
            **{bit: Action(part, ((tape, bit),), (("descriptor", 1), (tape, 1)))
               for bit in ("0", "1")},
            END: Action(finish, ((tape, END),), (("descriptor", 1), (tape, -1))),
        })
        target = part
    return target


def expand_prefixes(b, target):
    prefix = {direction: b.label("prefix countdown") for direction in (1, -1)}
    role_state = {direction: b.label("read role flag") for direction in (1, -1)}
    seal = end_then_rewind(b, "mask", target)
    clear_role = erase_word(b, "role", seal)
    clear_ruler = b.rewind("ruler", erase_word(b, "ruler", clear_role))
    for direction, edge in ((1, END), (-1, HOME)):
        rewind = b.rewind("role", prefix[direction])
        flag = {END: Action(rewind, moves=(("role", -1),))}
        for bit in ("0", "1"):
            sweep = b.label("expand one role")
            b.sel(sweep, "ruler", {
                "0": Action(sweep, (("mask", bit),), (("mask", 1), ("ruler", direction))),
                edge: Action(role_state[-direction], moves=(("ruler", -direction), ("role", 1))),
            })
            flag[bit] = Action(sweep)
        b.sel(role_state[direction], "role", flag)
        decrement(b, "prefixes", prefix[direction], role_state[direction], clear_ruler)
    return prefix[1]


def build_marker(b, target):
    expand = expand_prefixes(b, target)
    payload = b.label("payload countdown")
    decrement(b, "payload", payload, write_next(b, "ruler", "0", payload),
              end_then_rewind(b, "ruler", expand))
    lead = b.label("role countdown before the selected slot")
    trail = b.label("role countdown after the selected slot")
    seal = end_then_rewind(b, "role", payload)
    slot = decrement(b, "slot", b.label("slot countdown"),
                     write_next(b, "role", "0", lead),
                     write_next(b, "role", "1", trail))
    decrement(b, "roles", lead, slot, seal)
    decrement(b, "roles", trail, write_next(b, "role", "0", trail), seal)
    return stage_counts(b, lead)


def occupied_scan(b, scatter, target):
    """Executable transcription of the two directions of OccupiedBank.rule."""
    scan = b.label("scatter" if scatter else "gather")
    rewind = b.label("return along mask")
    paired = (("parent", -1), ("mask", -1))
    b.sel(rewind, "mask", {
        "0": Action(rewind, moves=paired),
        "1": Action(rewind, moves=(*paired, ("dense", -1))),
        HOME: Action(target, moves=(("parent", 1), ("mask", 1))),
    })
    forward = (("parent", 1), ("mask", 1))
    selected = (("parent", ("copy", "dense")), ("dense", BLANK)) if scatter else (
        ("dense", ("copy", "parent")),)
    return b.sel(scan, "mask", {
        "0": Action(scan, moves=forward),
        "1": Action(scan, selected, (*forward, ("dense", 1))),
        END: Action(rewind, (("dense", BLANK if scatter else END),), paired),
    })


def flip_child(b, target):
    scan = b.label("test child complements its compact input")
    b.sel(scan, "dense", {
        "0": Action(scan, (("dense", "1"),), (("dense", 1),)),
        "1": Action(scan, (("dense", "0"),), (("dense", 1),)),
        END: Action(b.rewind("dense", target), moves=(("dense", -1),)),
    })
    return scan


def fixture(*, regenerate=False):
    b = Builder()
    leave = erase_word(b, "mask", HALT)
    scatter = occupied_scan(b, True, leave)
    after_child = build_marker(b, scatter) if regenerate else scatter
    child = flip_child(b, b.op(after_child))
    after_gather = erase_word(b, "mask", child) if regenerate else child
    gather = occupied_scan(b, False, b.op(after_gather))
    return (b, CALL_TAPES, build_marker(b, gather)), gather, child


def marker_clock(shape):
    p, r, j, width = shape.counts
    digits = sum(max(1, n.bit_length()) for n in shape.counts)
    ones = sum(n.bit_count() for n in shape.counts)
    end = width - 1 if p * r % 2 else 0
    return (4 * shape.volume + 3 * p * r + 6 * p + 8 * r + 4 * j + 8 * width
            + end + 5 * digits - 2 * ones + 36)


def check_case(program, shape, data, sim=None, *, regenerate=False):
    prog, gather, child = program
    initial = {"descriptor": shape.descriptor(), "parent": data + END}
    if sim is None:
        sim = Simulation(prog, initial)
        for tape in CALL_TAPES:
            sim.tape[tape][-1] = HOME
    else:
        sim.pc = prog[2]
        for tape, word in initial.items():
            sim.tape[tape] = {-1: HOME, **dict(enumerate(word))}
    # This exterior sentinel would detect a stepped-past-delimiter write.
    sim.tape["parent"][shape.volume + 2] = "1"
    before = sim.steps
    positions = [shape.selected(position) for position in range(shape.volume)]
    mask_word = "".join("1" if flag else "0" for flag in positions) + END
    expected_mask = {-1: HOME, **dict(enumerate(mask_word))}
    marked_data = "".join(bit for bit, flag in zip(data, positions, strict=True) if flag)
    result = "".join(str(1 - int(bit)) if flag else bit for bit, flag in zip(data, positions, strict=True))
    dense_volume = shape.prefixes * shape.payload
    clock = (1 + regenerate) * marker_clock(shape) + 4 * shape.volume + 6 + 2 * dense_volume + 2

    saw_gather = False
    saw_child = False
    for _ in range(clock):
        require(sim.pc != HALT, ("early halt", shape))
        if sim.pc == gather and not saw_gather:
            require(sim.steps - before == marker_clock(shape) - (2 * shape.volume + 2),
                    ("mark preparation time", shape))
            require(sim.tape["mask"] == expected_mask, ("initial mask", shape))
            require(all(position == 0 for position in sim.head.values()), ("gather heads", shape))
            saw_gather = True
        if sim.pc == child and not saw_child:
            require(sim.tape["dense"] == {-1: HOME, **dict(enumerate(marked_data + END))},
                    ("gathered word", shape))
            require(sim.tape["mask"] == ({-1: HOME} if regenerate else expected_mask),
                    ("child mask", shape))
            saw_child = True
        sim.step()
    require(sim.pc == HALT and saw_gather and saw_child and sim.steps - before == clock,
            ("clock", shape, sim.steps - before, clock))
    require(sim.tape["parent"] == {-1: HOME, **dict(enumerate(result + END)), shape.volume + 2: "1"},
            ("returned parent", shape))
    require(sim.tape["descriptor"] == {-1: HOME, **dict(enumerate(shape.descriptor()))},
            ("descriptor", shape))
    require(all(sim.tape[tape] == {-1: HOME} for tape in (*COUNTS, "role", "ruler", "mask", "dense")),
            ("uncleared tape", shape))
    require(all(position == 0 for position in sim.head.values()), ("returned heads", shape))
    bounds = dict(zip(COUNTS, (max(1, n.bit_length()) for n in shape.counts), strict=True))
    bounds.update(descriptor=len(shape.descriptor()), role=shape.roles, ruler=shape.payload,
                  mask=shape.volume, parent=shape.volume, dense=dense_volume)
    return sim, bounds


def check_fences(sim, bounds):
    for tape, bound in bounds.items():
        require(-1 <= sim.lo[tape] <= sim.hi[tape] <= bound, ("absolute head interval", tape))


def fixtures():
    for p in range(1, 6):
        for r in range(1, 9):
            for j in range(r):
                for width in (1, 2, 3, 7, 8, 9):
                    yield Shape(p, r, j, width)
    yield Shape(17, 16, 15, 17)
    yield Shape(2, 33, 16, 65)
    yield Shape(1, 1, 0, 1)


def input_word(shape, seed):
    return "".join(str(((pos * 11 + seed) ^ (pos >> 2)) % 2) for pos in range(shape.volume))


def check_wrong_mark():
    program = fixture()
    b = program[0][0]
    for rule in b.rules:
        if rule.default and rule.default.writes == (("role", "1"),):
            original = rule.default
            rule.default = Action(original.target, (("role", "0"),), original.moves)
            break
    else:
        raise AssertionError("positive mark instruction was absent")

    try:
        check_case(program, Shape(2, 3, 1, 4), "0" * 24)
    except AssertionError as error:
        require(error.args and error.args[0][0] == "initial mask", error.args)
    else:
        raise AssertionError("wrong mark was accepted")


def main():
    require(marker_clock(Shape(1, 1, 0, 1)) == 79, "single-bit clock")
    shapes = tuple(fixtures())
    program = fixture()
    for index, shape in enumerate(shapes):
        data = "0" * shape.volume if index % 11 == 0 else input_word(shape, index)
        sim, bounds = check_case(program, shape, data)
        check_fences(sim, bounds)
        require(marker_clock(shape) <= 79 * shape.volume, ("linear clock", shape))

    # Reuse the identical physical arrays and control table across unequal lengths.
    for regenerate in (False, True):
        reused = fixture(regenerate=regenerate)
        cumulative = dict.fromkeys(CALL_TAPES, 0)
        sim = None
        for shape in (shapes[-3], shapes[0], shapes[-2], shapes[17], shapes[-1]):
            sim, bounds = check_case(reused, shape, input_word(shape, 1), sim, regenerate=regenerate)
            cumulative = {tape: max(cumulative[tape], bounds[tape]) for tape in CALL_TAPES}
            check_fences(sim, cumulative)
    check_wrong_mark()
    print(f"PASS {len(shapes)} occupied gather/return cases, 10 same-head reuse cases, and wrong-mark control")


if __name__ == "__main__":
    main()
