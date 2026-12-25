#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Set Cover Blitz: exact minimum set cover, tuned for least CPU.

Reads a batch of set-cover instances from stdin and prints, for each one,
the minimum number of subsets whose union is the whole universe, or -1
when that is impossible.

Input format:
    T                      number of cases (1..64)
    U M                    universe size (<=40), number of subsets (<=64)
    k i1 i2 ... ik         one subset per line, elements in [0, U-1]
    ... (M subset lines, repeated for each case)

Algorithm (exact, standard library only, no network):
  * Bitmask representation (universe fits in one Python int).
  * A greedy cover gives an upper bound; a packing bound (a maximal set of
    elements no two of which share a subset, so each needs its own subset)
    combined with a ceiling bound gives a lower bound.  When they meet,
    the case is done with no search at all.
  * Otherwise the instance is reduced first: dominated subsets are dropped,
    dominated elements (covered whenever some other element is) are dropped,
    and essential subsets (sole cover of some element) are forced in.
    These reductions repeat until none applies.  Seeded greedy completions
    and 2-for-1 exchanges then tighten the upper bound.
  * The remaining core is solved by branch-and-bound: branch on the
    uncovered element covered by the fewest subsets, trying each subset
    that covers it, pruning with the packing/ceiling lower bound (plus a
    transposition table of visited uncovered masks when subsets are
    small).  Elements are relabelled rarest-first so the branching element
    and the packing order are both just the lowest set bit.
"""

import sys

sys.setrecursionlimit(10000)


def _greedy(masks, uncovered, first=None):
    """Greedy cover of `uncovered` as a list of subset indices.

    Assumes a cover exists.  `first`, when given, is the index of a subset
    forced into the cover before greedy completion.
    """
    sol = []
    if first is not None:
        sol.append(first)
        uncovered &= ~masks[first]
    while uncovered:
        best_i = 0
        best_gain = -1
        for i, m in enumerate(masks):
            gain = (m & uncovered).bit_count()
            if gain > best_gain:
                best_gain = gain
                best_i = i
        sol.append(best_i)
        uncovered &= ~masks[best_i]
    return sol


def _improve(masks, uncovered, sol):
    """Shrink a cover by dropping redundant subsets and 2-for-1 exchanges.

    A pair of chosen subsets can be replaced by a single other subset when
    that subset covers every element the pair covers exclusively (elements
    no other chosen subset covers).  Repeats until neither move applies.
    """
    max_size = max(m.bit_count() for m in masks)
    while True:
        # For each element, which chosen positions cover it; group the
        # elements covered by at most two chosen subsets by that pattern.
        pos_of = {}
        for pos, i in enumerate(sol):
            mm = masks[i] & uncovered
            while mm:
                lsb = mm & -mm
                pos_of[lsb] = pos_of.get(lsb, 0) | (1 << pos)
                mm ^= lsb
        grouped = {}
        for bit, pattern in pos_of.items():
            if pattern.bit_count() <= 2:
                grouped[pattern] = grouped.get(pattern, 0) | bit
        private = [grouped.get(1 << pos, 0) for pos in range(len(sol))]

        for pos in range(len(sol)):
            if not private[pos]:  # redundant: everything it covers is
                sol = sol[:pos] + sol[pos + 1:]  # covered elsewhere too
                break
        else:
            in_sol = set(sol)
            exchanged = False
            for a in range(len(sol)):
                for b in range(a + 1, len(sol)):
                    need = (
                        private[a]
                        | private[b]
                        | grouped.get((1 << a) | (1 << b), 0)
                    )
                    if need.bit_count() > max_size:
                        continue
                    for i, m in enumerate(masks):
                        if i not in in_sol and need & ~m == 0:
                            sol = [
                                s
                                for t, s in enumerate(sol)
                                if t != a and t != b
                            ] + [i]
                            exchanged = True
                            break
                    if exchanged:
                        break
                if exchanged:
                    break
            if not exchanged:
                return sol


def _cooccurrence(masks, size):
    """co[e] = union of all subsets containing e; deg[e] = how many do."""
    co = [0] * size
    deg = [0] * size
    for m in masks:
        mm = m
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            co[e] |= m
            deg[e] += 1
            mm ^= lsb
    return co, deg


def _packing_bound(uncovered, co, order, max_size):
    """Lower bound on subsets still needed to cover `uncovered`.

    Greedily packs elements (in `order`, rarest first) such that no single
    subset covers two packed elements; each packed element therefore needs
    a distinct subset.  Subsets used for packed elements cover nothing
    outside the packed elements' co-occurrence region, so the leftover
    region needs its own subsets on top of the packing count.
    """
    avail = uncovered
    packed = 0
    bound = (uncovered.bit_count() + max_size - 1) // max_size
    for e in order:
        if avail & (1 << e):
            packed += 1
            avail &= ~co[e]
            if not avail:
                break
            cand = packed + (avail.bit_count() + max_size - 1) // max_size
            if cand > bound:
                bound = cand
    if packed > bound:
        bound = packed
    return bound


def _reduce(masks, uncovered, size):
    """Apply exact reductions; return (masks, uncovered, forced_count).

    Drops dominated subsets and dominated elements and forces essential
    subsets until no reduction applies.  `masks` come back projected onto
    the surviving `uncovered` elements, deduplicated and domination-free.
    """
    forced = 0
    while True:
        # Project, deduplicate, drop empty and dominated subsets.
        uniq = {m & uncovered for m in masks}
        uniq.discard(0)
        cand = sorted(uniq, key=lambda m: (-m.bit_count(), m))
        masks = []
        for m in cand:
            for kept in masks:
                if m & ~kept == 0:  # m is a subset of an already kept set
                    break
            else:
                masks.append(m)
        if not uncovered:
            return masks, uncovered, forced

        # Which subsets cover each element, as a bitmask over subset ids.
        elem_sets = [0] * size
        for i, m in enumerate(masks):
            bit = 1 << i
            mm = m
            while mm:
                lsb = mm & -mm
                elem_sets[lsb.bit_length() - 1] |= bit
                mm ^= lsb

        # Essential subsets: sole cover of some uncovered element.
        essential = 0
        mm = uncovered
        while mm:
            lsb = mm & -mm
            es = elem_sets[lsb.bit_length() - 1]
            if es & (es - 1) == 0:  # exactly one covering subset
                essential |= es
            mm ^= lsb
        if essential:
            while essential:
                lsb = essential & -essential
                uncovered &= ~masks[lsb.bit_length() - 1]
                forced += 1
                essential ^= lsb
            continue

        # Dominated elements: a is removable when some other element b is
        # covered only by subsets that also cover a (covering b then
        # automatically covers a).  Equal coverage keeps the lower index.
        elems = []
        mm = uncovered
        while mm:
            lsb = mm & -mm
            elems.append(lsb.bit_length() - 1)
            mm ^= lsb
        removable = 0
        for a in elems:
            ea = elem_sets[a]
            for b in elems:
                if b == a:
                    continue
                eb = elem_sets[b]
                if eb & ~ea == 0 and (eb != ea or b < a):
                    removable |= 1 << a
                    break
        if removable:
            uncovered &= ~removable
            continue
        return masks, uncovered, forced


def _branch_and_bound(masks, uncovered, upper):
    """Exact minimum subsets to cover `uncovered`; `upper` is a known
    feasible count, so the search only looks for something strictly
    better and prunes anything that cannot beat it."""
    # Relabel surviving elements rarest-first: lowest set bit is then both
    # the minimum-degree branching element and the next packing element.
    size = uncovered.bit_length()
    co, deg = _cooccurrence(masks, size)
    elems = []
    mm = uncovered
    while mm:
        lsb = mm & -mm
        elems.append(lsb.bit_length() - 1)
        mm ^= lsb
    elems.sort(key=lambda e: (deg[e], co[e].bit_count(), e))
    new_pos = {e: i for i, e in enumerate(elems)}
    n = len(elems)

    relabelled = []
    for m in masks:
        nm = 0
        mm = m
        while mm:
            lsb = mm & -mm
            nm |= 1 << new_pos[lsb.bit_length() - 1]
            mm ^= lsb
        relabelled.append(nm)
    masks = relabelled
    co, _deg = _cooccurrence(masks, n)
    max_size = max(m.bit_count() for m in masks)

    # Subsets covering each element, largest first (static branch order).
    elem_subsets = [[] for _ in range(n)]
    for m in masks:
        mm = m
        while mm:
            lsb = mm & -mm
            elem_subsets[lsb.bit_length() - 1].append(m)
            mm ^= lsb

    best = upper
    # A transposition table pays off only for small subsets, where the
    # search is deep and different choice orders reach the same uncovered
    # mask; for larger subsets the dictionary cost outweighs the hits.
    memo = {} if max_size <= 3 else None
    full = (1 << n) - 1

    def dfs(uncovered, depth):
        nonlocal best
        if not uncovered:
            if depth < best:
                best = depth
            return
        limit = best - depth  # need a lower bound < limit to continue
        if limit <= 1:
            return
        if memo is not None:
            seen = memo.get(uncovered)
            if seen is not None and seen <= depth:
                return
            memo[uncovered] = depth

        # Packing + ceiling lower bound, lowest (rarest) element first,
        # with early exit as soon as it cannot beat the incumbent.
        bound = (uncovered.bit_count() + max_size - 1) // max_size
        if bound >= limit:
            return
        avail = uncovered
        packed = 0
        while avail:
            packed += 1
            if packed >= limit:
                return
            avail &= ~co[(avail & -avail).bit_length() - 1]
        if packed > bound:
            bound = packed

        # Branch on the rarest uncovered element: every cover must use at
        # least one of the subsets covering it, so try each in turn.
        e = (uncovered & -uncovered).bit_length() - 1
        for m in elem_subsets[e]:
            dfs(uncovered & ~m, depth + 1)
            if best - depth <= bound:
                return  # cannot improve on the incumbent from here

    dfs(full, 0)
    return best


def solve_one(universe_size, subsets):
    """Minimum subsets covering {0..universe_size-1}, or -1 if impossible.

    `subsets` is an iterable of element bitmasks.
    """
    if universe_size <= 0:
        return 0
    full = (1 << universe_size) - 1
    masks = sorted(
        {m & full for m in subsets if m & full},
        key=lambda m: (-m.bit_count(), m),
    )
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1

    upper = len(_greedy(masks, full))
    max_size = masks[0].bit_count()
    co, deg = _cooccurrence(masks, universe_size)
    order = sorted(
        range(universe_size),
        key=lambda e: (deg[e], co[e].bit_count(), e),
    )
    if upper == _packing_bound(full, co, order, max_size):
        return upper

    masks, uncovered, forced = _reduce(masks, full, universe_size)
    if not uncovered:
        return forced

    # Upper bounds on the reduced core: fresh greedy, plus greedy
    # completions that start from each subset covering the rarest
    # surviving element (every cover uses one of those, so these starts
    # cover all possibilities), tightened by redundant-drop and 2-for-1
    # exchanges.
    sol = _greedy(masks, uncovered)
    upper = len(sol)
    co, deg = _cooccurrence(masks, universe_size)
    elems = []
    mm = uncovered
    while mm:
        lsb = mm & -mm
        elems.append(lsb.bit_length() - 1)
        mm ^= lsb
    elems.sort(key=lambda e: (deg[e], co[e].bit_count(), e))
    lower = _packing_bound(
        uncovered, co, elems, max(m.bit_count() for m in masks)
    )
    if upper > lower:
        rarest = elems[0]
        for i, m in enumerate(masks):
            if m & (1 << rarest):
                cand = _greedy(masks, uncovered, first=i)
                if len(cand) < upper:
                    sol = cand
                    upper = len(cand)
                    if upper == lower:
                        break
    if upper == lower + 1:
        # One exchange closing the gap settles the case with no search.
        upper = len(_improve(masks, uncovered, sol))
    if upper == lower:
        return forced + upper
    return forced + _branch_and_bound(masks, uncovered, upper)


def solve() -> None:
    data = list(map(int, sys.stdin.buffer.read().split()))
    if not data:
        return
    pos = 1
    out = []
    for _ in range(data[0]):
        if pos + 1 >= len(data):
            break
        universe_size, subset_count = data[pos], data[pos + 1]
        pos += 2
        subsets = []
        for _ in range(subset_count):
            if pos >= len(data):
                break
            k = data[pos]
            pos += 1
            mask = 0
            for idx in data[pos:pos + k]:
                if 0 <= idx < universe_size:
                    mask |= 1 << idx
            pos += k
            subsets.append(mask)
        out.append(str(solve_one(universe_size, subsets)))
    sys.stdout.write("\n".join(out))
    if out:
        sys.stdout.write("\n")


if __name__ == "__main__":
    solve()
