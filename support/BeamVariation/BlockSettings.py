# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Resolve the study API to six ordered absolute/relative pairs."""

import math

GROUPS = ("x", "Pi", "L", "X", "Q", "U")


def resolve(*, uniform=None, blocks=None, groups=None):
    if sum(v is not None for v in (uniform, blocks, groups)) != 1:
        raise ValueError("Choose exactly one tolerance specification")
    if uniform is not None:
        pairs = [uniform] * 6
    elif blocks is not None:
        if not isinstance(blocks, dict) or set(blocks) != {"geo", "beam"}:
            raise ValueError("Expected geo and beam")
        pairs = [blocks["geo"]] * 3 + [blocks["beam"]] * 3
    else:
        if not isinstance(groups, dict) or set(groups) != set(GROUPS):
            raise ValueError("Invalid groups")
        pairs = [groups[k] for k in GROUPS]
    for pair in pairs:
        if (
            not isinstance(pair, (list, tuple))
            or len(pair) != 2
            or not all(
                type(x) in (int, float) and math.isfinite(x) for x in pair
            )
            or pair[0] <= 0
            or pair[1] < 0
        ):
            raise ValueError("Invalid tolerance pair")
    return [list(map(float, pair)) for pair in pairs]
