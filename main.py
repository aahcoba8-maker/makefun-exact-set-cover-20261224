import os
import sys


def _greedy(masks, full):
    """Greedy cover; returns the chosen masks with redundancies removed."""
    uncovered = full
    chosen = []
    while uncovered:
        best = 0
        best_gain = -1
        for mask in masks:
            gain = (mask & uncovered).bit_count()
            if gain > best_gain:
                best_gain = gain
                best = mask
        chosen.append(best)
        uncovered &= ~best
    i = len(chosen) - 1
    while i >= 0:
        rest = 0
        for j, mask in enumerate(chosen):
            if j != i:
                rest |= mask
        if rest == full:
            del chosen[i]
        i -= 1
    return chosen


def _waterfill(u, masks, coverers_idx, mask_elems):
    """Fractional packing weights by water-filling.

    Raises every still-active element's weight at the same rate until
    some subset's total weight reaches 1, then freezes that subset's
    elements, and repeats. The result is feasible for the packing LP
    (every subset's weights sum to at most 1), so the total weight is
    a lower bound on any cover, and each subset in a cover of the
    remaining elements must carry a large share of the remaining
    weight -- both facts prune the search below.
    """
    w = [0.0] * u
    msum = [0.0] * len(masks)
    active = [True] * u
    # Number of active elements in each subset.
    acount = [len(elems) for elems in mask_elems]
    n_active = u
    while n_active:
        delta = None
        for i in range(len(masks)):
            c = acount[i]
            if c:
                d = (1.0 - msum[i]) / c
                if delta is None or d < delta:
                    delta = d
        if delta is None or delta <= 0:
            break
        for e in range(u):
            if active[e]:
                w[e] += delta
        frozen = []
        for i in range(len(masks)):
            c = acount[i]
            if c:
                msum[i] += delta * c
                if msum[i] >= 1.0 - 1e-12:
                    for e in mask_elems[i]:
                        if active[e]:
                            active[e] = False
                            frozen.append(e)
        if not frozen:
            break
        n_active -= len(frozen)
        for e in frozen:
            for i in coverers_idx[e]:
                acount[i] -= 1
    return sum(w), w


def _solve_instance(u, masks, sizes, max_size, full):
    # Lower bound from the largest subset sizes: the r largest subsets
    # together hold pref[r] elements, so pref[r] must reach u.
    pref = [0]
    total = 0
    for size in sorted(sizes, reverse=True):
        total += size
        pref.append(total)
    lower = 1
    while pref[lower] < u:
        lower += 1

    upper = len(_greedy(masks, full))
    if upper == lower:
        return upper

    # Element frequencies, covering subsets, and conflict sets (the
    # union of the subsets holding each element).
    freq = [0] * u
    coverers = [[] for _ in range(u)]
    coverers_idx = [[] for _ in range(u)]
    mask_elems = []
    for i, mask in enumerate(masks):
        elems = []
        m = mask
        while m:
            lsb = m & -m
            e = lsb.bit_length() - 1
            freq[e] += 1
            coverers[e].append(mask)
            coverers_idx[e].append(i)
            elems.append(e)
            m ^= lsb
        mask_elems.append(elems)
    conflict = [0] * u
    for e in range(u):
        c = 0
        for mask in coverers[e]:
            c |= mask
        conflict[e] = c

    # Packing lower bound: elements pairwise sharing no subset each
    # need a different subset in any cover.
    for order0 in (sorted(range(u), key=lambda e: conflict[e].bit_count()),
                   sorted(range(u), key=lambda e: freq[e]),
                   range(u)):
        blocked = 0
        count = 0
        for e in order0:
            if not (blocked >> e) & 1:
                count += 1
                blocked |= conflict[e]
        if count > lower:
            lower = count
    if lower == upper:
        return upper

    # Fractional packing lower bound.
    wsum, w = _waterfill(u, masks, coverers_idx, mask_elems)
    bound = int(wsum - 1e-9)
    if bound < wsum - 1e-9:
        bound += 1
    if bound > lower:
        lower = bound
        if lower == upper:
            return upper

    # Drop duplicate subsets and any subset contained in another
    # (replacing it by the larger one never hurts a cover).
    size_of = dict(zip(masks, sizes))
    unique = sorted(set(masks), key=int.bit_count, reverse=True)
    kept = []
    for mask in unique:
        dominated = False
        for other in kept:
            if mask & ~other == 0:
                dominated = True
                break
        if not dominated:
            kept.append(mask)
    kept_set = set(kept)
    coverers = [[m for m in lst if m in kept_set] for lst in coverers]
    freq = [len(lst) for lst in coverers]

    # Total fractional weight of each kept subset (at most 1).
    wmask = {}
    for mask in kept:
        ww = 0.0
        m = mask
        while m:
            lsb = m & -m
            ww += w[lsb.bit_length() - 1]
            m ^= lsb
        wmask[mask] = ww
    for lst in coverers:
        lst.sort(key=lambda m: (wmask[m], size_of[m]), reverse=True)

    pref = [0]
    total = 0
    for mask in kept:
        total += size_of[mask]
        pref.append(total)
    while len(pref) <= upper:
        pref.append(pref[-1] + max_size)

    # Branch on the uncovered element held by the fewest subsets.
    order = sorted(range(u), key=lambda e: (freq[e], -conflict[e].bit_count()))
    order_bits = [1 << e for e in order]
    coverers_by_bit = {1 << e: coverers[e] for e in range(u)}

    # Beam search for a better upper bound: keep the 64 states with
    # the fewest uncovered elements at each depth, branching on the
    # rarest uncovered element of each state.
    states = {full}
    for r in range(1, upper):
        nxt = set()
        for uncovered in states:
            for bit in order_bits:
                if uncovered & bit:
                    cands = coverers_by_bit[bit]
                    break
            for mask in cands:
                nxt.add(uncovered & ~mask)
        if 0 in nxt:
            upper = r
            break
        cap = pref[upper - 1 - r]
        nxt = {s for s in nxt if s.bit_count() <= cap}
        if not nxt:
            break
        if len(nxt) > 64:
            nxt = set(sorted(nxt, key=int.bit_count)[:64])
        states = nxt
    if upper == lower:
        return upper

    order_pairs = [(1 << e, [(m, wmask[m], size_of[m]) for m in coverers[e]])
                   for e in order]
    failed = {}
    failed_get = failed.get

    def part_weight(part, mask, wm, gain, size, w=w):
        # Fractional weight of part, looping over the fewer bits of
        # the part itself and the already-covered rest of the subset.
        if gain * 2 <= size:
            wp = 0.0
            pp = part
            while pp:
                lsb = pp & -pp
                wp += w[lsb.bit_length() - 1]
                pp ^= lsb
            return wp
        covered = mask ^ part
        wc = 0.0
        while covered:
            lsb = covered & -covered
            wc += w[lsb.bit_length() - 1]
            covered ^= lsb
        return wm - wc

    def dfs(uncovered, rem, need, wneed, pref=pref, order_pairs=order_pairs,
            failed=failed, failed_get=failed_get):
        # Can the uncovered elements be covered by rem subsets?
        if not need:
            return True
        if rem == 0:
            return False
        if pref[rem] < need or wneed > rem + 1e-9:
            return False
        if rem <= failed_get(uncovered, -1):
            return False
        # The next subset must gain at least min_gain new elements
        # and carry at least min_wpart of the remaining weight, or
        # the subsets after it cannot finish.
        min_gain = need - pref[rem - 1]
        min_wpart = wneed - (rem - 1)
        for bit, cands in order_pairs:
            if uncovered & bit:
                break
        if rem == 2:
            for mask, wm, size in cands:
                if wm < min_wpart - 1e-9:
                    continue
                part = mask & uncovered
                gain = part.bit_count()
                if gain < min_gain:
                    continue
                if gain == need:
                    return True
                if part_weight(part, mask, wm, gain, size) < min_wpart - 1e-9:
                    continue
                rest = uncovered ^ part
                for bit2, cands2 in order_pairs:
                    if rest & bit2:
                        break
                for mask2, wm2, size2 in cands2:
                    if mask2 & rest == rest:
                        return True
            failed[uncovered] = rem
            return False
        parts = []
        for mask, wm, size in cands:
            if wm < min_wpart - 1e-9:
                continue
            part = mask & uncovered
            gain = part.bit_count()
            if gain < min_gain:
                continue
            if gain == need:
                return True
            dominated = False
            for other in parts:
                if part & ~other == 0:
                    dominated = True
                    break
            if dominated:
                continue
            wp = part_weight(part, mask, wm, gain, size)
            if wp < min_wpart - 1e-9:
                continue
            parts.append(part)
            if dfs(uncovered ^ part, rem - 1, need - gain, wneed - wp):
                return True
        failed[uncovered] = rem
        return False

    # Descend from the upper bound: each step either finds a smaller
    # cover or proves none exists, which settles the optimum.
    k = upper - 1
    while k >= lower:
        if dfs(full, k, u, wsum):
            upper = k
            k -= 1
        else:
            return k + 1
    return lower


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        u = nums[idx]
        m = nums[idx + 1]
        idx += 2
        masks = []
        sizes = []
        union = 0
        max_size = 0
        for _ in range(m):
            k = nums[idx]
            idx += 1
            mask = 0
            for j in range(idx, idx + k):
                mask |= 1 << nums[j]
            idx += k
            if mask:
                size = mask.bit_count()
                masks.append(mask)
                sizes.append(size)
                union |= mask
                if size > max_size:
                    max_size = size
        full = (1 << u) - 1
        if union != full:
            out.append("-1")
        elif max_size == u:
            out.append("1")
        else:
            out.append(str(_solve_instance(u, masks, sizes, max_size, full)))
    return "\n".join(out) + "\n"


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    inputs = [name for name in names if name.endswith(".in")]
    if inputs:
        name = sorted(inputs)[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        result = solve(data)
        out_path = "/output/" + name[:-3] + ".out"
        try:
            with open(out_path, "w") as f:
                f.write(result)
        except FileNotFoundError:
            os.makedirs("/output", exist_ok=True)
            with open(out_path, "w") as f:
                f.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve(data))


if __name__ == "__main__":
    main()
