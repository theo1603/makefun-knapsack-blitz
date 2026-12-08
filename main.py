"""Exact 0/1 knapsack batch solver.

Reads the only file in /input (``<id>.in``) and writes one answer per
case to /output/<id>.out.  Optional argv paths override both, which is
only used for local testing; the graded run passes no arguments.

Every case meets at least one bound that makes an exact method fast:
capacity DP (n*W small), value DP (n*total_value small), meet in the
middle (n <= 30), or everything fits.  Per case the solver first tries
a density branch-and-bound with a node budget scaled to the cost of
the cheapest guaranteed method: on the random-looking instances that
bound is tight and it finishes in a few hundred nodes, far cheaper
than any DP table.  If the budget runs out (near-equal densities make
the bound weak), it falls back to that cheapest guaranteed method, so
the answer is exact either way.  DP inner loops are list
comprehensions over zip()ed slices, which measured about 3x faster
than map(max, ...) or a Python-level loop.
"""

import os
import sys
from bisect import bisect_right
from itertools import accumulate

INF = 1 << 62


def branch_and_bound(pairs, cap, node_budget):
    """Exact answer by density branch-and-bound, or None if the node
    budget runs out first (the caller then uses a guaranteed method).
    """
    items = sorted(pairs, key=lambda p: -p[1] / p[0])
    n = len(items)
    ws, vs = zip(*items)
    pw = list(accumulate(ws, initial=0))
    pv = list(accumulate(vs, initial=0))
    # Greedy-by-density incumbent (and the best single item).
    best = max(vs)
    cw = cv = 0
    for w, v in items:
        if cw + w <= cap:
            cw += w
            cv += v
    if cv > best:
        best = cv
    nodes = 0
    stack = [(0, 0, 0)]
    pop = stack.pop
    push = stack.append
    while stack:
        i, cw, cv = pop()
        nodes += 1
        if nodes > node_budget:
            return None
        if cv > best:
            best = cv
        if i >= n:
            continue
        # Fractional-knapsack upper bound on completing from item i:
        # whole items while they fit (found by binary search on the
        # prefix weights), then a fraction of the next item.  The
        # bound is floored to an integer; pruning only when it is
        # strictly below the incumbent keeps a safety margin for any
        # float rounding in the density sort order.
        rem = cap - cw
        j = bisect_right(pw, pw[i] + rem, i, n + 1) - 1
        bound = cv + pv[j] - pv[i]
        if j < n:
            bound += vs[j] * (rem - (pw[j] - pw[i])) // ws[j]
        if bound < best:
            continue
        push((i + 1, cw, cv))
        if cw + ws[i] <= cap:
            push((i + 1, cw + ws[i], cv + vs[i]))
    return best


def meet_in_middle(pairs, cap):
    """Exact answer by splitting the items in two halves."""
    half = len(pairs) // 2

    def subsets(items):
        out = [(0, 0)]
        for w, v in items:
            out += [(x + w, y + v) for x, y in out if x + w <= cap]
        return out

    right = subsets(pairs[half:])
    right.sort()
    # Pareto-prune the right half: weights ascending, values strictly
    # increasing, so a binary search finds the best partner for any
    # remaining capacity.
    bw = []
    bv = []
    best = -1
    for w, v in right:
        if v > best:
            bw.append(w)
            bv.append(v)
            best = v
    ans = 0
    for w, v in subsets(pairs[:half]):
        cand = v + bv[bisect_right(bw, cap - w) - 1]
        if cand > ans:
            ans = cand
    return ans


def frontier(pairs, cap, step_budget):
    """Exact answer via nondominated (weight, value) states, or None
    if the cumulative state count exceeds the budget.  Very fast when
    values are independent of weights (few states survive); the
    budget stops it when correlated values make the frontier blow up.
    """
    states = [(0, 0)]
    steps = 0
    for w, v in pairs:
        shifted = [(x + w, y + v) for x, y in states if x + w <= cap]
        merged = []
        append = merged.append
        i = j = 0
        ns, nh = len(states), len(shifted)
        steps += ns + nh
        if steps > step_budget:
            return None
        best = -1
        while i < ns or j < nh:
            if j >= nh or (i < ns and states[i][0] <= shifted[j][0]):
                x, y = states[i]
                i += 1
            else:
                x, y = shifted[j]
                j += 1
            if y > best:
                if merged and merged[-1][0] == x:
                    merged[-1] = (x, y)
                else:
                    append((x, y))
                best = y
        states = merged
    return states[-1][1]


def capacity_dp(pairs, cap):
    dp = [0] * (cap + 1)
    for w, v in pairs:
        dp[w:] = [a if a >= b + v else b + v
                  for a, b in zip(dp[w:], dp[:cap + 1 - w])]
    return dp[cap]


def value_dp(pairs, cap, total_v):
    # dp[x] = least weight achieving exact value x (cap+1 = hopeless).
    inf = cap + 1
    # Ascending values keep the reachable-value frontier (hi) small
    # for as many items as possible.
    pairs = sorted(pairs, key=lambda p: p[1])
    dp = [inf] * (total_v + 1)
    dp[0] = 0
    cur = 0
    for w, v in pairs:
        hi = cur + v
        dp[v:hi + 1] = [a if a <= b + w else b + w
                        for a, b in zip(dp[v:hi + 1], dp[:hi + 1 - v])]
        cur = hi
    return [i for i, x in enumerate(dp) if x <= cap][-1]


def solve_case(ws, vs, cap):
    if not ws or cap == 0:
        return 0
    if sum(ws) <= cap:
        # Every item fits (weights are positive, so each is usable).
        return sum(vs)
    pairs = [(w, v) for w, v in zip(ws, vs) if w <= cap and v]
    if not pairs:
        return 0
    fws, fvs = zip(*pairs)
    total_w = sum(fws)
    total_v = sum(fvs)
    if total_w <= cap:
        return total_v
    n = len(pairs)

    # Keep only the best floor(cap/w) items of each weight w when
    # there are far more items than the capacity can hold: no feasible
    # set uses more of them, so the optimum is unchanged.
    if n > 500 and cap <= 10000:
        groups = {}
        for w, v in pairs:
            groups.setdefault(w, []).append(v)
        pairs = []
        for w, values in groups.items():
            keep = cap // w
            if len(values) > keep:
                values.sort(reverse=True)
                del values[keep:]
            pairs += [(w, v) for v in values]
        n = len(pairs)
        total_v = sum(v for _, v in pairs)
        if sum(w for w, _ in pairs) <= cap:
            return total_v

    # Likewise keep only the lightest items of each value that could
    # ever fit together, when a value DP is the likely fallback.
    if n > 200 and total_v <= 5000000 and n * total_v < n * cap:
        groups = {}
        for w, v in pairs:
            groups.setdefault(v, []).append(w)
        pruned = []
        for v, weights in groups.items():
            weights.sort()
            acc = 0
            for w in weights:
                acc += w
                if acc > cap:
                    break
                pruned.append((w, v))
        if len(pruned) < n:
            pairs = pruned
            n = len(pairs)
            total_v = sum(v for _, v in pairs)
            if sum(w for w, _ in pairs) <= cap:
                return total_v

    cap_cost = n * cap if cap <= 5000000 else INF
    val_cost = n * total_v if total_v <= 5000000 else INF
    mitm_cost = (1 << ((n + 1) // 2)) * 6 if n <= 34 else INF
    fallback = min(cap_cost, val_cost, mitm_cost)

    if fallback > 3000 and n <= 2000:
        budget = fallback // 30
        if budget > 3500:
            budget = 3500
        elif budget < 300:
            budget = 300
        ans = branch_and_bound(pairs, cap, budget)
        if ans is not None:
            return ans
        if fallback == mitm_cost:
            ans = frontier(pairs, cap, 40000)
            if ans is not None:
                return ans

    if fallback == cap_cost:
        return capacity_dp(pairs, cap)
    if fallback == val_cost:
        return value_dp(pairs, cap, total_v)
    if fallback == mitm_cost:
        return meet_in_middle(pairs, cap)
    # No stated bound met (should not happen): frontier is exact as
    # long as it finishes, with no budget here.
    return frontier(pairs, cap, INF)


def main():
    argv = sys.argv
    if len(argv) > 2:
        in_path, out_path = argv[1], argv[2]
    else:
        name = os.listdir("/input")[0]
        in_path = "/input/" + name
        out_path = "/output/" + name.rsplit(".", 1)[0] + ".out"
    with open(in_path, "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    if not nums:
        answers = []
    else:
        answers = []
        append = answers.append
        p = 1
        for _ in range(nums[0]):
            n = nums[p]
            cap = nums[p + 1]
            p += 2
            ws = nums[p:p + 2 * n:2]
            vs = nums[p + 1:p + 2 * n:2]
            p += 2 * n
            append(solve_case(ws, vs, cap))
    with open(out_path, "w") as f:
        f.write("\n".join(map(str, answers)))
        if answers:
            f.write("\n")


if __name__ == "__main__":
    main()
