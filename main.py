#!/usr/bin/env python3
"""Exact 0/1 knapsack solver (Python standard library only, no network).

Input (stdin, whitespace separated integers):
    T
    N W
    weight value      <- N lines
    ...               <- T cases in total

Output: the maximum total value for each case, one per line.

A single case given without the leading T ("N W" followed by N pairs) is
also accepted when that is the only way the token count fits.

Every strategy is exact (no approximation, no heuristic answer).  Per case
the solver tries, in order: tiny DP by capacity/value; budgeted
branch-and-bound (ratio order + fractional LP upper bound, which solves
most large random instances instantly); moderate DP by capacity/value;
work-budgeted sparse Pareto-frontier DP; meet-in-the-middle for small N
with huge weights/values; then an unbounded exact fallback.  A budgeted
attempt that runs out only costs bounded time before falling through.
Weights are divided by their gcd (capacity floored) before solving.
"""
import sys
from bisect import bisect_right
from math import gcd

sys.setrecursionlimit(1_000_000)

# Rough operation budgets.  Budgeted attempts that run out fall through to
# the next exact strategy, so a bad first guess costs bounded time only.
# (make.fun entry: exact solver, no approximation.)
_DP_FAST = 2_000_000        # DP immediately at or below this cost
_DP_BUDGET = 40_000_000     # DP after a failed branch-and-bound attempt
_BNB_NODE_LIMIT = 200_000
_SPARSE_WORK_LIMIT = 3_000_000
_MITM_MAX_N = 44
_FRONTIER_LIMIT = 70_000


# --------------------------------------------------------------------------
# Exact strategies.  Items are parallel lists ws / vs, all w in [1, cap],
# all v >= 1.  Each returns the optimum value.
# --------------------------------------------------------------------------

def _dp_capacity(ws, vs, cap):
    dp = [0] * (cap + 1)
    for w, v in zip(ws, vs):
        # RHS is fully evaluated before assignment, so dp on the right is
        # still the previous row: each item is taken at most once.
        dp[w:] = [a if a >= b + v else b + v
                  for a, b in zip(dp[w:], dp)]
    return dp[cap]


def _dp_value(ws, vs, cap):
    total_v = sum(vs)
    inf = cap + 1
    dp = [inf] * (total_v + 1)
    dp[0] = 0
    for w, v in zip(ws, vs):
        dp[v:] = [a if a <= b + w else b + w
                  for a, b in zip(dp[v:], dp)]
    best = 0
    for val in range(total_v, -1, -1):
        if dp[val] <= cap:
            best = val
            break
    return best


def _subsets_pruned(ws, vs, cap):
    """All subset (weight, value) pairs, Pareto-pruned, weight ascending."""
    pairs = [(0, 0)]
    for w, v in zip(ws, vs):
        pairs += [(pw + w, pv + v) for pw, pv in pairs if pw + w <= cap]
    pairs.sort()
    pruned_w = []
    pruned_v = []
    best_v = -1
    for w, v in pairs:
        if v > best_v:
            pruned_w.append(w)
            pruned_v.append(v)
            best_v = v
    return pruned_w, pruned_v


def _meet_in_middle(ws, vs, cap):
    n = len(ws)
    mid = n // 2
    lw, lv = _subsets_pruned(ws[:mid], vs[:mid], cap)
    rw, rv = _subsets_pruned(ws[mid:], vs[mid:], cap)
    best = 0
    for w, v in zip(lw, lv):
        i = bisect_right(rw, cap - w) - 1
        cand = v + rv[i]
        if cand > best:
            best = cand
    return best


def _sparse_dp(ws, vs, cap, frontier_limit=_FRONTIER_LIMIT,
               work_limit=_SPARSE_WORK_LIMIT):
    """Pareto frontier DP.  Returns None if the frontier or the total
    merge work grows too large (caller falls back to another strategy).
    Pass frontier_limit/work_limit=None for an unbounded exact run."""
    # Heaviest-value-density items first tends to keep the frontier small.
    order = sorted(range(len(ws)), key=lambda i: vs[i] / ws[i], reverse=True)
    fw = [0]          # frontier weights, strictly increasing
    fv = [0]          # frontier values, strictly increasing
    work = 0
    for idx in order:
        work += len(fw)
        if work_limit is not None and work > work_limit:
            return None
        w = ws[idx]
        v = vs[idx]
        # Merge frontier with frontier shifted by (w, v), pruning dominated.
        nw = []
        nv = []
        i = j = 0
        nf = len(fw)
        # shifted stream is fw[j]+w / fv[j]+v, valid while fw[j] <= cap-w
        ns = bisect_right(fw, cap - w)
        best_v = -1
        while i < nf or j < ns:
            if j >= ns or (i < nf and fw[i] <= fw[j] + w):
                cw, cv = fw[i], fv[i]
                i += 1
            else:
                cw, cv = fw[j] + w, fv[j] + v
                j += 1
            if cv > best_v:
                if nw and nw[-1] == cw:
                    nv[-1] = cv
                else:
                    nw.append(cw)
                    nv.append(cv)
                best_v = cv
        fw, fv = nw, nv
        if frontier_limit is not None and len(fw) > frontier_limit:
            return None
    return fv[-1]


def _branch_and_bound(ws, vs, cap, node_limit=_BNB_NODE_LIMIT):
    """DFS branch-and-bound, items in decreasing value/weight ratio,
    fractional-knapsack upper bound via prefix sums + binary search.
    Returns None if node_limit is exceeded (node_limit=None: unbounded)."""
    order = sorted(range(len(ws)), key=lambda i: vs[i] / ws[i], reverse=True)
    w = [ws[i] for i in order]
    v = [vs[i] for i in order]
    n = len(w)
    pref_w = [0] * (n + 1)
    pref_v = [0] * (n + 1)
    for i in range(n):
        pref_w[i + 1] = pref_w[i] + w[i]
        pref_v[i + 1] = pref_v[i] + v[i]

    # Initial lower bound: greedy fills in a few orders.
    best = 0
    for key in (lambda i: v[i] / w[i], lambda i: v[i], lambda i: -w[i]):
        room, total = cap, 0
        for i in sorted(range(n), key=key, reverse=True):
            if w[i] <= room:
                room -= w[i]
                total += v[i]
        if total > best:
            best = total

    def bound(i, room, total):
        """Fractional upper bound for items i.. with `room` capacity left.
        Returns a float; callers floor it (values are integers)."""
        # Largest k with pref_w[k] - pref_w[i] <= room.
        k = bisect_right(pref_w, pref_w[i] + room, i, n + 1) - 1
        ub = total + (pref_v[k] - pref_v[i])
        if k < n:
            left = room - (pref_w[k] - pref_w[i])
            ub += left * v[k] / w[k]
        return ub

    # Iterative DFS: stack of (index, room, total).  Include-branch pushed
    # last so it is explored first (finds good incumbents early).
    stack = [(0, cap, 0)]
    nodes = 0
    while stack:
        nodes += 1
        if node_limit is not None and nodes > node_limit:
            return None
        i, room, total = stack.pop()
        if total > best:
            best = total
        if i >= n:
            continue
        if int(bound(i, room, total)) <= best:
            continue
        # Exclude item i.
        stack.append((i + 1, room, total))
        # Include item i, if it fits.
        if w[i] <= room:
            stack.append((i + 1, room - w[i], total + v[i]))
    return best


def solve_case(n, cap, weights, values):
    base = 0
    ws = []
    vs = []
    for w, v in zip(weights, values):
        if v <= 0:
            continue                    # never worth taking
        if w <= 0:
            base += v                   # free value, always take
        elif w <= cap:
            ws.append(w)
            vs.append(v)
        # w > cap: can never fit
    if not ws or cap <= 0:
        return base

    # Scale weights down by their gcd.
    g = 0
    for w in ws:
        g = gcd(g, w)
    if g > 1:
        ws = [w // g for w in ws]
        cap //= g
    cap = min(cap, sum(ws))
    n = len(ws)
    total_v = sum(vs)

    cap_cost = n * (cap + 1)
    val_cost = n * (total_v + 1)
    dp_cost = min(cap_cost, val_cost)

    def run_dp():
        if cap_cost <= val_cost:
            return _dp_capacity(ws, vs, cap)
        return _dp_value(ws, vs, cap)

    # 1. Tiny DP: just run it.
    if dp_cost <= _DP_FAST:
        return base + run_dp()
    # 2. Branch-and-bound solves most large random instances instantly;
    #    the node budget bounds the waste on hard ones.
    result = _branch_and_bound(ws, vs, cap)
    if result is not None:
        return base + result
    # 3. Moderate DP is predictable where branch-and-bound explodes.
    if dp_cost <= _DP_BUDGET:
        return base + run_dp()
    # 4. Sparse Pareto DP, work-budgeted.
    result = _sparse_dp(ws, vs, cap)
    if result is not None:
        return base + result
    # 5. Meet-in-the-middle for small N with huge weights/values.
    if n <= _MITM_MAX_N:
        return base + _meet_in_middle(ws, vs, cap)
    # 6. Unbounded exact fallback: predictable DP if its cost is at all
    #    tractable, else sparse DP when its frontier is provably bounded
    #    by a manageable capacity/value range, else B&B.
    if dp_cost <= 250_000_000:
        return base + run_dp()
    if min(cap, total_v) <= 2_000_000:
        result = _sparse_dp(ws, vs, cap, frontier_limit=None,
                            work_limit=None)
    else:
        result = _branch_and_bound(ws, vs, cap, node_limit=None)
    return base + result


def _parse_cases(nums):
    """Return list of (n, cap, weights, values), or None if nums does not
    fit the 'T then T cases' layout exactly."""
    if not nums:
        return []
    t = nums[0]
    if t < 0:
        return None
    pos = 1
    cases = []
    for _ in range(t):
        if pos + 1 >= len(nums):
            return None
        n, cap = nums[pos], nums[pos + 1]
        pos += 2
        if n < 0 or pos + 2 * n > len(nums):
            return None
        weights = nums[pos:pos + 2 * n:2]
        values = nums[pos + 1:pos + 2 * n:2]
        pos += 2 * n
        cases.append((n, cap, weights, values))
    if pos != len(nums):
        return None
    return cases


def main():
    data = sys.stdin.buffer.read().split()
    if not data:
        return
    nums = [int(x) for x in data]
    cases = _parse_cases(nums)
    if cases is None:
        # Fallback: a single case without the leading T.
        cases = _parse_cases([1] + nums)
    if cases is None:
        # Last resort: trust the leading T and read as far as possible.
        cases = []
        t = nums[0]
        pos = 1
        for _ in range(max(t, 0)):
            if pos + 1 >= len(nums):
                break
            n, cap = nums[pos], nums[pos + 1]
            pos += 2
            take = max(0, min(n, (len(nums) - pos) // 2))
            cases.append((take, cap,
                          nums[pos:pos + 2 * take:2],
                          nums[pos + 1:pos + 2 * take:2]))
            pos += 2 * take
    out = [str(solve_case(n, cap, w, v)) for n, cap, w, v in cases]
    sys.stdout.write("\n".join(out))
    if out:
        sys.stdout.write("\n")


if __name__ == "__main__":
    main()
