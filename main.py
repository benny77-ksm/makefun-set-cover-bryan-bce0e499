import os
from math import ceil


def solve(U, masks):
    full = (1 << U) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    masks = list({m for m in masks if m})
    ans = 0
    target = full
    # Reductions: drop dominated subsets; take essential subsets.
    while True:
        masks = list({m & target for m in masks if m & target})
        masks.sort(key=int.bit_count, reverse=True)
        keep = []
        by_first = [[] for _ in range(U)]
        for m in masks:
            e0 = (m & -m).bit_length() - 1
            if any(m | k == k for k in by_first[e0]):
                continue
            keep.append(m)
            mm = m
            while mm:
                b = mm & -mm
                by_first[b.bit_length() - 1].append(m)
                mm ^= b
        masks = keep
        if not target:
            return ans
        cnt = [0] * U
        sub_of = [0] * U
        for i, m in enumerate(masks):
            mm = m
            while mm:
                b = mm & -mm
                e = b.bit_length() - 1
                cnt[e] += 1
                sub_of[e] |= 1 << i
                mm ^= b
        take = 0
        tt = target
        while tt:
            b = tt & -tt
            e = b.bit_length() - 1
            if cnt[e] == 1:
                take |= sub_of[e]
            tt ^= b
        if not take:
            break
        i = 0
        t = take
        while t:
            if t & 1:
                target &= ~masks[i]
                ans += 1
            t >>= 1
            i += 1
        if not target:
            return ans
    # Renumber remaining elements rarest-first (cnt from the loop above).
    elems = []
    tt = target
    while tt:
        b = tt & -tt
        elems.append(b.bit_length() - 1)
        tt ^= b
    elems.sort(key=lambda e: cnt[e])
    n = len(elems)
    remap = [0] * U
    for i, e in enumerate(elems):
        remap[e] = 1 << i
    nm = []
    sizes = []
    neigh = [0] * n
    elem_subs = [[] for _ in range(n)]
    for m in masks:
        x = 0
        mm = m
        while mm:
            b = mm & -mm
            x |= remap[b.bit_length() - 1]
            mm ^= b
        if not x:
            continue
        i = len(nm)
        nm.append(x)
        sizes.append(x.bit_count())
        mm = x
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            neigh[e] |= x
            elem_subs[e].append(i)
            mm ^= b
    masks = nm
    maxsize = max(sizes)
    for e in range(n):
        elem_subs[e].sort(key=lambda i: -sizes[i])
    full = (1 << n) - 1
    # Lower bounds: packing, largest sizes, fractional weights.
    c = 0
    u = full
    while u:
        e = (u & -u).bit_length() - 1
        c += 1
        u &= ~neigh[e]
    lb = c
    ss = sorted(sizes, reverse=True)
    acc = 0
    k = 0
    while acc < n:
        acc += ss[k]
        k += 1
    if k > lb:
        lb = k
    w = [1.0 / max(sizes[i] for i in elem_subs[e]) for e in range(n)]
    wb = ceil(sum(w) - 1e-9)
    if wb > lb:
        lb = wb
    # SWAR setup: subset gains for all subsets at once from 64-bit slots
    # of one big int (used by the greedy bound and the exact search).
    M = len(masks)
    packed = 0
    for i, m in enumerate(masks):
        packed |= m << (64 * i)
    rep = sum(1 << (64 * i) for i in range(M))

    def const(pat):
        return int.from_bytes(pat * M, "little")

    M1 = const(b"\x55" * 8)
    M2 = const(b"\x33" * 8)
    M3 = const(b"\x0f" * 8)
    M4 = const(b"\xff\x00" * 4)
    M5 = const(b"\xff\xff\x00\x00" * 2)
    M6 = const(b"\xff\xff\xff\xff\x00\x00\x00\x00")

    def gains_bytes(unc):
        x = packed & (unc * rep)
        x = x - ((x >> 1) & M1)
        x = (x & M2) + ((x >> 2) & M2)
        x = (x + (x >> 4)) & M3
        x = (x + (x >> 8)) & M4
        x = (x + (x >> 16)) & M5
        x = (x + (x >> 32)) & M6
        return x.to_bytes(8 * M, "little")[::8]

    # Greedy upper bound with redundant-subset removal.
    unc = full
    chosen = []
    while unc:
        gb = gains_bytes(unc)
        bi = gb.index(max(gb))
        chosen.append(bi)
        unc &= ~masks[bi]
    cover_cnt = [0] * n
    for i in chosen:
        mm = masks[i]
        while mm:
            b = mm & -mm
            cover_cnt[b.bit_length() - 1] += 1
            mm ^= b
    ub = 0
    for i in reversed(chosen):
        mm = masks[i]
        red = True
        while mm:
            b = mm & -mm
            if cover_cnt[b.bit_length() - 1] < 2:
                red = False
                break
            mm ^= b
        if red:
            mm = masks[i]
            while mm:
                b = mm & -mm
                cover_cnt[b.bit_length() - 1] -= 1
                mm ^= b
        else:
            ub += 1
    # Beam search for a cover smaller than the greedy bound: states are
    # uncovered masks, expanded by subsets covering the rarest element.
    if lb < ub:
        elem_masks = [[masks[i] for i in elem_subs[e]] for e in range(n)]
        width = 60
        states = {full}
        for level in range(1, ub):
            new = set()
            for s in states:
                e = (s & -s).bit_length() - 1
                for m in elem_masks[e]:
                    new.add(s & ~m)
            if 0 in new:
                ub = level
                break
            if len(new) > width:
                states = set(sorted(new, key=int.bit_count)[:width])
            else:
                states = new
            if not states:
                break
    if lb >= ub:
        return ans + ub
    # Exact search: branch and bound below the beam upper bound,
    # branching on the rarest uncovered element with sibling bans.
    best = [ub]

    def dfs(unc, depth, banned):
        if not unc:
            if depth < best[0]:
                best[0] = depth
            return
        budget = best[0] - depth - 1
        if budget < 0:
            return
        pc = unc.bit_count()
        if pc > budget * maxsize:
            return
        gb = gains_bytes(unc)
        mg = max(gb)
        need = budget
        s = 0
        topb = 0
        topb1 = 0
        for v in range(mg, 0, -1):
            c = gb.count(v)
            if c >= need:
                topb = s + v * need
                topb1 = topb - v
                break
            s += v * c
            need -= c
        else:
            topb = s
            topb1 = s
        if topb < pc:
            return
        # Packing bound, strengthened by the best gain covering each
        # packed element (packing-plus-gains).
        c = 0
        gsum = 0
        u = unc
        while u:
            e = (u & -u).bit_length() - 1
            c += 1
            if c > budget:
                return
            gsum += max(map(gb.__getitem__, elem_subs[e]))
            u &= ~neigh[e]
        if gsum + (budget - c) * mg < pc:
            return
        e = (unc & -unc).bit_length() - 1
        ban = banned
        for i in elem_subs[e]:
            if (banned >> i) & 1:
                continue
            if pc - gb[i] > topb1:
                ban |= 1 << i
                continue
            dfs(unc & ~masks[i], depth + 1, ban)
            ban |= 1 << i
            if best[0] == lb:
                return

    dfs(full, 0, 0)
    return ans + best[0]


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    if not os.path.isdir(indir):
        return
    name = None
    for f in os.listdir(indir):
        if f.endswith(".in"):
            name = f
            break
    if name is None:
        return
    with open(os.path.join(indir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    out = []
    pos = 1
    for _ in range(nums[0]):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            m = 0
            for _ in range(k):
                m |= 1 << nums[pos]
                pos += 1
            masks.append(m)
        out.append(str(solve(U, masks)))
    with open(os.path.join(outdir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


main()
