import os
import sys

sys.setrecursionlimit(10000)


def solve_one(U, subsets):
    freq = [0] * U
    for lst in subsets:
        for e in lst:
            freq[e] += 1
    if 0 in freq:
        return -1
    # Renumber elements rarest-first: the least significant uncovered bit is
    # then (nearly) the element with fewest covering subsets, which is both
    # the branching element and the first packing element.
    order = sorted(range(U), key=freq.__getitem__)
    mp = [0] * U
    for new, old in enumerate(order):
        mp[old] = new
    full = (1 << U) - 1
    seen = set()
    pairs = []
    for lst in subsets:
        if not lst:
            continue
        rem = [mp[e] for e in lst]
        mask = 0
        for e in rem:
            mask |= 1 << e
        if mask not in seen:
            seen.add(mask)
            pairs.append((mask, rem))
    if full in seen:
        return 1
    pairs.sort(key=lambda p: p[0].bit_count(), reverse=True)
    masks = [p[0] for p in pairs]
    M = len(masks)
    sizes = [s.bit_count() for s in masks]
    # lb_size[p]: fewest largest subsets whose sizes sum to at least p.
    lb_size = [0] * (U + 1)
    acc = 0
    t = 0
    for p in range(1, U + 1):
        while acc < p:
            acc += sizes[t]
            t += 1
        lb_size[p] = t
    cover = [[] for _ in range(U)]      # element -> [(subset index, mask)]
    cover_i = [[] for _ in range(U)]    # element -> [subset index]
    conflict = [0] * U                  # element -> union of subsets holding it
    expanded = [0] * U                  # element -> SWAR unit per subset holding it
    counter0 = 0                        # SWAR: byte i = size of subset i
    for i, (mask, rem) in enumerate(pairs):
        counter0 |= sizes[i] << (8 * i)
        unit = 1 << (8 * i)
        for e in rem:
            cover[e].append((i, mask))
            cover_i[e].append(i)
            conflict[e] |= mask
            expanded[e] |= unit
    clear = [~(0xFF << (8 * i)) for i in range(M)]

    # Greedy upper bound, gains read from the SWAR counter bytes.
    unc = full
    counter = counter0
    ub = 0
    while unc:
        raw = counter.to_bytes(M, "little")
        g = masks[raw.index(max(raw))] & unc
        unc &= ~g
        m = g
        while m:
            b = m & -m
            counter -= expanded[b.bit_length() - 1]
            m ^= b
        ub += 1

    # Root packing bound: elements pairwise sharing no subset.
    cnt = 0
    rest = full
    while rest:
        b = rest & -rest
        cnt += 1
        rest &= ~conflict[b.bit_length() - 1]
    lb = lb_size[U] if lb_size[U] > cnt else cnt
    if lb >= ub:
        return ub

    fail = {}
    fail_get = fail.get

    # Decision search: can `unc` be covered by d subsets, given the banned
    # subset indices?  `counter` is the SWAR gain counter for `unc`
    # (byte i = |subset i & unc|); `clearmask` zeroes banned bytes in it.
    # Branching picks the rarest uncovered element; sibling branches ban the
    # earlier candidates, partitioning covers by their first candidate used.
    def dfs(unc, d, counter, banned, clearmask):
        if not unc:
            return True
        if d == 0:
            return False
        pop = unc.bit_count()
        if lb_size[pop] > d:
            return False
        key = unc | (banned << 40)
        prev = fail_get(key, -1)
        if prev >= d:
            return False
        # Packing bound: elements pairwise sharing no subset.
        P = []
        rest = unc
        while rest:
            b = rest & -rest
            e = b.bit_length() - 1
            P.append(e)
            if len(P) > d:
                if d > prev:
                    fail[key] = d
                return False
            rest &= ~conflict[e]
        # Dynamic bounds from the SWAR gain counter (banned bytes zeroed).
        # pref[t] = sum of the t largest gains; the d largest must reach pop.
        raw = (counter & clearmask).to_bytes(M, "little")
        pref = [0]
        need = d
        v = max(raw)
        while need:
            c = raw.count(v)
            if c:
                take = c if c < need else need
                for _ in range(take):
                    pref.append(pref[-1] + v)
                need -= take
            v -= 1
            if v < 0:
                while need:
                    pref.append(pref[-1])
                    need -= 1
        if pref[d] < pop:
            if d > prev:
                fail[key] = d
            return False
        # Packing elements need distinct subsets, each gaining at most the
        # largest gain of a subset holding that element; the remaining
        # d - |P| subsets gain at most the largest gains overall.
        tot = pref[d - len(P)]
        for e in P:
            tot += max(map(raw.__getitem__, cover_i[e]))
            if tot >= pop:
                break
        if tot < pop:
            if d > prev:
                fail[key] = d
            return False
        cand = []
        g2i = {}
        for i, s in cover[(unc & -unc).bit_length() - 1]:
            if banned >> i & 1:
                continue
            g = s & unc
            if g not in g2i:
                g2i[g] = i
                cand.append(g)
        cand.sort(key=int.bit_count, reverse=True)
        kept = []
        nd = d - 1
        ban = banned
        cm = clearmask
        for g in cand:
            dominated = False
            for k in kept:
                if g | k == k:
                    dominated = True
                    break
            if dominated:
                continue
            kept.append(g)
            c = counter
            m = g
            while m:
                b = m & -m
                c -= expanded[b.bit_length() - 1]
                m ^= b
            if dfs(unc & ~g, nd, c, ban, cm):
                return True
            i = g2i[g]
            ban |= 1 << i
            cm &= clear[i]
        if d > prev:
            fail[key] = d
        return False

    full_clear = (1 << (8 * M)) - 1
    for k in range(lb, ub):
        if dfs(full, k, counter0, 0, full_clear):
            return k
    return ub


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    data = None
    out_path = None
    try:
        names = [n for n in os.listdir(in_dir) if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
        out_path = os.path.join(out_dir, name[:-3] + ".out")
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    pos = 1
    answers = []
    for _ in range(nums[0]):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        subsets = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            subsets.append(nums[pos:pos + k])
            pos += k
        answers.append(str(solve_one(U, subsets)))
    text = "\n".join(answers) + "\n"
    if out_path is not None:
        os.makedirs(out_dir, exist_ok=True)
        with open(out_path, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
