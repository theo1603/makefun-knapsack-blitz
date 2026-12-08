"""Exact 0/1 knapsack solver (Python 3.13, standard library only).

Reads the only file in /input/<id>.in, writes /output/<id>.out.
Input: T, then per case N W followed by N lines of weight value.
Output: one maximum total value per case.

Per case, after dropping unusable items:
  - if every usable item fits, the answer is the sum of values;
  - otherwise a density-ordered branch-and-bound with a fractional
    (LP) upper bound is tried under a node budget scaled to the cost
    of the fallback method, so a hard case wastes only a fraction of
    the fallback time before giving up;
  - the fallback is whichever exact method is cheapest for the case
    shape: DP over capacities, DP over values, or meet-in-the-middle.
    Large DPs run as SWAR arithmetic on one big integer whose 64-bit
    fields hold the DP row, so each item update is a handful of
    C-speed big-int operations instead of a Python loop over cells.
Every method is exact; the budget only decides which one finishes.
"""

import array
import os
from bisect import bisect_right
from itertools import accumulate

_FIELD_MASK = (1 << 64) - 1


def solve_case(items, cap):
    """items: list of (weight, value) with 1 <= weight <= cap, value > 0."""
    total_w = 0
    total_v = 0
    for w, v in items:
        total_w += w
        total_v += v
    if total_w <= cap:
        return total_v

    n = len(items)

    # Drop copies that can never all be taken: for a given weight at
    # most cap // weight copies fit, so only the most valuable ones of
    # that weight can appear in an optimum.
    if n > 200:
        by_weight = {}
        for w, v in items:
            lst = by_weight.get(w)
            if lst is None:
                by_weight[w] = [v]
            else:
                lst.append(v)
        if len(by_weight) < n:
            kept = []
            for w, vals in by_weight.items():
                room = cap // w
                if len(vals) > room:
                    vals.sort(reverse=True)
                    del vals[room:]
                kept.extend((w, v) for v in vals)
            if len(kept) < n:
                items = kept
                n = len(items)
                total_v = 0
                for w, v in items:
                    total_v += v

    # Estimated fallback cost in microseconds, from local timings:
    # a DP cell costs ~0.03 us in SWAR form, a meet-in-the-middle
    # subset ~0.85 us.
    cost_cap = n * cap
    cost_val = n * total_v
    est_cap = 30.0 + cost_cap * 0.03
    est_val = 30.0 + cost_val * 0.03
    if n <= 34:
        est_mitm = (1 << (n // 2)) * 0.85
    else:
        est_mitm = float("inf")
    est_fallback = min(est_cap, est_val, est_mitm)

    # Branch-and-bound first when the fallback is big enough to be
    # worth avoiding; the node budget caps the wasted work at roughly
    # a third of the fallback estimate (~0.55 us per node).
    if n >= 16 and est_fallback > 400.0:
        budget = int(est_fallback * 0.8)
        if budget > 6000:
            budget = 6000
        ans = branch_and_bound(items, cap, budget)
        if ans is not None:
            return ans

    if est_mitm <= est_cap and est_mitm <= est_val:
        return meet_in_the_middle(items, cap)
    if est_cap <= est_val:
        if cap <= 3_000_000 and total_v < (1 << 62):
            if cost_cap >= 10_000:
                return dp_capacity_swar(items, cap)
            return dp_capacity(items, cap)
        return pareto_frontier(items, cap)
    if total_v <= 3_000_000 and cap + max(w for w, v in items) < (1 << 62):
        if cost_val >= 10_000:
            return dp_value_swar(items, cap, total_v)
        return dp_value(items, cap, total_v)
    return pareto_frontier(items, cap)


def branch_and_bound(items, cap, budget):
    """Exact search in decreasing value/weight order with the
    fractional-knapsack upper bound. Returns None if the node budget
    runs out (caller falls back to another exact method)."""
    ordered = sorted(items, key=lambda x: x[1] / x[0], reverse=True)
    ws, vs = zip(*ordered)
    n = len(ordered)
    pw = [0]
    pw.extend(accumulate(ws))
    pv = [0]
    pv.extend(accumulate(vs))

    # Greedy incumbent.
    best = 0
    room = cap
    for w, v in ordered:
        if w <= room:
            room -= w
            best += v

    stack = [(0, cap, 0)]
    nodes = 0
    while stack:
        i, room, val = stack.pop()
        nodes += 1
        if nodes > budget:
            return None
        if val > best:
            best = val
        if i == n:
            continue
        # Fractional bound: take whole items from i while they fit,
        # then a fraction of the next one. The +1 covers the floor
        # (and any float-density ordering wobble, which is far below
        # one unit at these magnitudes), so pruning is safe.
        k = bisect_right(pw, pw[i] + room, i, n + 1) - 1
        bound = val + pv[k] - pv[i]
        if k < n:
            bound += (room - (pw[k] - pw[i])) * vs[k] // ws[k] + 1
        if bound <= best:
            continue
        stack.append((i + 1, room, val))
        w = ws[i]
        if w <= room:
            stack.append((i + 1, room - w, val + vs[i]))
    return best


def _field_patterns(fields):
    """R has a 1 in each 64-bit field; H has each field's top bit."""
    r = int.from_bytes(b"\x01\0\0\0\0\0\0\0" * fields, "little")
    h = int.from_bytes(b"\0\0\0\0\0\0\0\x80" * fields, "little")
    return r, h


def dp_capacity_swar(items, cap):
    """DP over capacities packed into one big integer.

    Field i (from the top) holds dp[cap - i], the best value within
    capacity cap - i. Taking an item of weight w shifts the row by w
    fields; adding v * R adds v to every field at once (no field can
    carry into its neighbour because values stay below 2^62). The
    per-field max uses the classic SWAR compare: (dp | H) - cand has
    a field's top bit set exactly where dp >= cand, and expanding
    that bit to 0x7fff... gives the select mask.
    """
    r, h = _field_patterns(cap + 1)
    dp = 0
    masks = {}
    for w, v in items:
        mask = masks.get(w)
        if mask is None:
            mask = (1 << (64 * (cap - w + 1))) - 1
            masks[w] = mask
        cand = ((dp >> (64 * w)) + v * r) & mask
        m = ((dp | h) - cand) & h
        sel = m - (m >> 63)
        dp = cand ^ ((dp ^ cand) & sel)
    return dp & _FIELD_MASK


def dp_value_swar(items, cap, total_v):
    """DP over values packed into one big integer: field i holds the
    lightest weight achieving value total_v - i (cap + 1 = unreachable
    sentinel; a candidate built from the sentinel exceeds it, so the
    per-field min never selects it and no clamping is needed)."""
    fields = total_v + 1
    r, h = _field_patterns(fields)
    inf_big = (cap + 1) * r
    dp = inf_big & ((1 << (64 * total_v)) - 1)  # dp[0] = 0, rest sentinel
    masks = {}
    for w, v in items:
        mask = masks.get(v)
        if mask is None:
            mask = (1 << (64 * (total_v - v + 1))) - 1
            masks[v] = mask
        cand = ((dp >> (64 * v)) + w * r) & mask
        cand |= inf_big & ~mask
        m = ((dp | h) - cand) & h
        sel = m - (m >> 63)  # fields where dp >= cand take cand
        dp = dp ^ ((dp ^ cand) & sel)
    arr = array.array("Q")
    arr.frombytes(dp.to_bytes(8 * fields, "little"))
    for i in range(fields):
        if arr[i] <= cap:
            return total_v - i
    return 0


def dp_capacity(items, cap):
    dp = [0] * (cap + 1)
    for w, v in items:
        # The right-hand side is fully built before assignment, so dp
        # reads are the previous row (each item taken at most once).
        dp[w:] = [a if a >= b + v else b + v for a, b in zip(dp[w:], dp)]
    return dp[cap]


def dp_value(items, cap, total_v):
    inf = cap + 1
    dp = [inf] * (total_v + 1)
    dp[0] = 0
    for w, v in items:
        dp[v:] = [a if a <= b + w else b + w for a, b in zip(dp[v:], dp)]
    for v in range(total_v, -1, -1):
        if dp[v] <= cap:
            return v
    return 0


def pareto_frontier(items, cap):
    """Exact fallback for shapes outside the guaranteed bounds:
    keep every non-dominated (weight, value) pair, lightest first."""
    states = [(0, 0)]
    for w, v in items:
        shifted = [(x + w, y + v) for x, y in states if x + w <= cap]
        merged = []
        i = j = 0
        best_v = -1
        a, b = states, shifted
        while i < len(a) or j < len(b):
            if j == len(b) or (i < len(a) and a[i][0] <= b[j][0]):
                cand = a[i]
                i += 1
            else:
                cand = b[j]
                j += 1
            if cand[1] > best_v:
                merged.append(cand)
                best_v = cand[1]
        states = merged
    return states[-1][1]


def _subsets(items, cap):
    weights = [0]
    values = [0]
    for w, v in items:
        weights += [x + w for x in weights]
        values += [x + v for x in values]
    return [(w, v) for w, v in zip(weights, values) if w <= cap]


def meet_in_the_middle(items, cap):
    half = len(items) // 2
    left = _subsets(items[:half], cap)
    right = _subsets(items[half:], cap)
    right.sort()
    r_weights = []
    r_values = []
    best = -1
    for w, v in right:
        if v > best:
            r_weights.append(w)
            r_values.append(v)
            best = v
    ans = 0
    for w, v in left:
        cand = v + r_values[bisect_right(r_weights, cap - w) - 1]
        if cand > ans:
            ans = cand
    return ans


def main():
    names = os.listdir("/input")
    name = names[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    answers = []
    if nums:
        pos = 1
        for _ in range(nums[0]):
            n_items = nums[pos]
            cap = nums[pos + 1]
            pos += 2
            end = pos + 2 * n_items
            weights = nums[pos:end:2]
            values = nums[pos + 1:end:2]
            pos = end
            if not weights:
                answers.append("0")
                continue
            if max(weights) <= cap and sum(weights) <= cap:
                # Every item fits (zero-weight items included).
                answers.append(str(sum(v for v in values if v > 0)))
                continue
            base = 0
            if min(weights) <= 0:
                base = sum(v for w, v in zip(weights, values)
                           if w <= 0 and v > 0)
            items = [(w, v) for w, v in zip(weights, values)
                     if 0 < w <= cap and v > 0]
            if items:
                answers.append(str(base + solve_case(items, cap)))
            else:
                answers.append(str(base))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + out_name, "w") as fh:
        fh.write("\n".join(answers))
        if answers:
            fh.write("\n")


if __name__ == "__main__":
    main()
