"""Lines of DHSVM's input file: `key = value`.

DHSVM reads the file into a buffer of 255 bytes, one call of fgets for each
line that it has counted (GetInit.c:431-438, getinit.h:16). A call takes 254
bytes with the end of the line. The rest of a longer line comes with the
next call, as if it were a line of its own, and the last line of the file is
never read. DHSVM does not say so. A run confirms it: with a line of 254
characters DHSVM no longer found the key in the last line, with one of 253
it did. A letter outside ASCII takes two bytes or more in UTF-8, and a
comment counts as well.

A line ends for DHSVM at its first # (GetInit.c:245-248, getinit.h:28), in a
file name too.
"""

import numpy as np

MAX_LINE = 253
COMMENT = "#"


def numbers(value):
    """A number, or a list of them, as DHSVM's numbers: texts in full,
    without an exponent."""
    return [np.format_float_positional(v, trim="-")
            for v in (value if isinstance(value, list) else [value])]


def check_lines(lines, what, error):
    """Stop at a line that DHSVM would cut; ``what`` says whose lines these
    are."""
    for line in lines:
        if COMMENT in line:
            raise error(f"{what}: DHSVM reads a line up to its first "
                        f"{COMMENT} (GetInit.c:245-248): `{line}`")
        size = len(line.encode())
        if size > MAX_LINE:
            raise error(
                f"{what}: the line `{line.partition(' =')[0]}` has {size} "
                f"bytes, and DHSVM takes {MAX_LINE} of a line "
                "(GetInit.c:438, getinit.h:16). Give fewer digits or a "
                "shorter name")
