# schedule: dev ends 2026-12-11T22:00Z (05:00 WIB 12 Des), final heat net-null cpu_us, paid Top 3
import os

_pat = {}


def _rep(x, lanes, nb):
    return int.from_bytes(x.to_bytes(nb, "little") * lanes, "little")


def _patterns(lanes, f):
    key = (lanes, f)
    got = _pat.get(key)
    if got is None:
        nb = f // 8
        got = (_rep(1 << (f - 1), lanes, nb), _rep(1, lanes, nb))
        if len(_pat) < 64:
            _pat[key] = got
    return got


def _lane_max(a, b, hall, f):
    g = ((a | hall) - b) & hall
    m = g - (g >> (f - 1))
    m |= g
    return (a & m) | (b & ~m)


def swar_cap(ws, vs, cap):
    """Exact DP over capacity lanes; lane x holds G + best value with weight <= x."""
    sumv = 0
    items = []
    base = 0
    for w, v in zip(ws, vs):
        if v <= 0:
            continue
        if w <= 0:
            base += v
            continue
        if w <= cap:
            items.append((w, v))
            sumv += v
    if not items:
        return base
    if sumv >= 1 << 61:
        if len(items) <= 34:
            return mitm(items, cap, base)
        items.sort(key=lambda p: p[1] / p[0], reverse=True)
        return base + dfs_bnb(items, cap, 0, 1 << 62)
    f = 32 if sumv < 1 << 29 else 64
    g0 = 1 << (f - 2)
    lanes = cap + 1
    hall, ones = _patterns(lanes, f)
    dp = g0 * ones
    for w, v in items:
        cand = (dp << (w * f)) + v * ones
        dp = _lane_max(dp, cand, hall, f)
    return base + ((dp >> (cap * f)) & ((1 << f) - 1)) - g0


def swar_value(items, cap, base):
    """Exact DP over value lanes; lane x holds G - min weight achieving value x.

    Invalid lanes hold the marker G-cap-1, strictly below every valid lane,
    so a shifted candidate can never promote an invalid lane to valid and
    no separate sanitize mask is needed (requires cap < G/2 by lane choice).
    """
    sumv = 0
    for w, v in items:
        sumv += v
    lanes = sumv + 1
    f = 32 if cap < 1 << 29 else 64
    nb = f // 8
    g0 = 1 << (f - 2)
    hall = _rep(1 << (f - 1), lanes, nb)
    ones = _rep(1, lanes, nb)
    not_h = ~hall
    marker = g0 - cap - 1
    dp = _rep(marker, lanes, nb) - marker + g0
    for w, v in items:
        dph = dp | hall
        cand = ((dph - w * ones) & not_h) << (v * f)
        dp = _lane_max(dp, cand, hall, f)
    dp &= (1 << (lanes * f)) - 1
    g = ((dp | hall) - (g0 - cap) * ones) & hall
    if not g:
        return base
    return base + ((g.bit_length() - 1 - (f - 1)) // f)


def mitm(items, cap, base):
    """Packed meet-in-the-middle: Pareto frontier of one half, prefix-max other."""
    from bisect import bisect_right

    shift = sum(v for w, v in items).bit_length() + 1
    mask = (1 << shift) - 1
    half = len(items) // 2

    def enum(part):
        lst = [0]
        for w, v in part:
            p = (w << shift) | v
            lst += [x + p for x in lst]
        lst.sort()
        return lst

    frontier = []
    best = -1
    for x in enum(items[:half]):
        v = x & mask
        if v > best:
            best = v
            frontier.append(x)
    other = enum(items[half:])
    ow = [x >> shift for x in other]
    ov = []
    run = 0
    for x in other:
        v = x & mask
        if v > run:
            run = v
        ov.append(run)
    ans = 0
    for x in frontier:
        w = x >> shift
        if w > cap:
            break
        i = bisect_right(ow, cap - w) - 1
        if i >= 0:
            t = (x & mask) + ov[i]
            if t > ans:
                ans = t
    return base + ans


def dfs_bnb(items, cap, lb, node_cap):
    """Branch and bound on ratio-sorted items with Dantzig bound.

    Returns best value found (>= lb), or None if the node cap is exceeded.
    """
    from bisect import bisect_right

    n = len(items)
    cw = [0] * (n + 1)
    cv = [0] * (n + 1)
    for i in range(n):
        cw[i + 1] = cw[i] + items[i][0]
        cv[i + 1] = cv[i] + items[i][1]
    best = lb
    nodes = 0
    stack = [(0, cap, 0)]
    while stack:
        i, room, val = stack.pop()
        nodes += 1
        if nodes > node_cap:
            return None
        if i >= n:
            if val > best:
                best = val
            continue
        # Dantzig bound: fill room fractionally from item i onward.
        j = bisect_right(cw, cw[i] + room, i + 1, n + 1) - 1
        bound = val + (cv[j] - cv[i])
        if j < n:
            rem = room - (cw[j] - cw[i])
            if rem > 0:
                bound += items[j][1] * rem // items[j][0]
        if bound <= best:
            continue
        w, v = items[i]
        stack.append((i + 1, room, val))
        if w <= room:
            stack.append((i + 1, room - w, val + v))
    return best


def core_solve(items, cap, base):
    """Ratio sort, LP break, exact reduced-cost fixing, then core dispatch."""
    items.sort(key=lambda p: p[1] / p[0], reverse=True)
    n = len(items)
    # Greedy incumbents: plain ratio greedy and best single item.
    room = cap
    lb = 0
    for w, v in items:
        if w <= room:
            room -= w
            lb += v
    single = max(v for w, v in items)
    if single > lb:
        lb = single
    # LP relaxation break item.
    room = cap
    pre_v = 0
    b = n
    for i in range(n):
        w, v = items[i]
        if w <= room:
            room -= w
            pre_v += v
        else:
            b = i
            break
    if b == n:
        return base + pre_v
    wb, vb = items[b]
    lp_num = pre_v * wb + vb * room  # LP value times wb
    if lp_num // wb <= lb:
        return base + lb
    # Reduced-cost fixing with exact integer arithmetic.
    fixed_w = 0
    fixed_v = 0
    core = []
    limit = (lb + 1) * wb
    for i in range(n):
        w, v = items[i]
        pen = v * wb - w * vb
        if i < b:
            if lp_num - pen < limit:
                fixed_w += w
                fixed_v += v
            else:
                core.append((w, v))
        elif i == b:
            core.append((w, v))
        else:
            if lp_num + pen >= limit:
                core.append((w, v))
    if fixed_w > cap:
        core = items
        fixed_w = 0
        fixed_v = 0
    ccap = cap - fixed_w
    core = [(w, v) for w, v in core if w <= ccap]
    if not core:
        return base + max(lb, fixed_v)
    core_lb = max(0, lb - fixed_v)
    cn = len(core)
    csumv = sum(v for w, v in core)
    # DFS first: when the Dantzig bound closes the core it is far cheaper
    # than any lane DP; the node cap bounds the waste when it does not.
    got = dfs_bnb(core, ccap, core_lb, 3000)
    if got is None:
        if cn <= 48 and csumv <= 45000 and cn * csumv <= 900000 and ccap < 1 << 61:
            got = swar_value(core, ccap, 0)
        elif ccap <= 30000:
            got = swar_cap([w for w, v in core], [v for w, v in core], ccap)
        elif csumv <= 200000 and ccap < 1 << 61:
            got = swar_value(core, ccap, 0)
        elif cn <= 34:
            got = mitm(core, ccap, 0)
        else:
            got = dfs_bnb(core, ccap, core_lb, 1 << 62)
    return base + max(lb, fixed_v + got)


_tiny = {}


def solve_tiny(ws, vs, cap):
    # 16-bit lanes: G = 2^14 must exceed the value sum (checked by caller).
    got = _tiny.get(cap)
    if got is None:
        hall, ones = _patterns(cap + 1, 16)
        got = (hall, ones, (1 << 14) * ones)
        _tiny[cap] = got
    hall, ones, dp = got
    base = 0
    for w, v in zip(ws, vs):
        if v <= 0 or w > cap:
            continue
        if w <= 0:
            base += v
            continue
        cand = (dp << (w << 4)) + v * ones
        g = ((dp | hall) - cand) & hall
        m = g - (g >> 15)
        m |= g
        dp = (dp & m) | (cand & ~m)
    return base + ((dp >> (cap << 4)) & 0xFFFF) - (1 << 14)


def solve(ws, vs, cap):
    n = len(ws)
    if n == 0 or cap < 0:
        return 0
    if cap <= 128 and n <= 24:
        if max(vs) * n < 1 << 14:
            return solve_tiny(ws, vs, cap)
        return swar_cap(ws, vs, cap)
    if sum(ws) <= cap and min(vs) >= 0:
        return sum(vs)
    base = 0
    if cap <= 256 and n > 600:
        buckets = [[] for _ in range(cap + 1)]
        for w, v in zip(ws, vs):
            if v <= 0:
                continue
            if w <= 0:
                base += v
            elif w <= cap:
                buckets[w].append(v)
        gw = []
        gv = []
        for w in range(1, cap + 1):
            vals = buckets[w]
            if not vals:
                continue
            keep = cap // w
            if len(vals) > keep:
                vals.sort(reverse=True)
                del vals[keep:]
            gw.extend([w] * len(vals))
            gv.extend(vals)
        return base + swar_cap(gw, gv, cap)
    items = []
    for w, v in zip(ws, vs):
        if v <= 0:
            continue
        if w <= 0:
            base += v
        elif w <= cap:
            items.append((w, v))
    if not items:
        return base
    if sum(w for w, v in items) <= cap:
        return base + sum(v for w, v in items)
    n = len(items)
    if n <= 34:
        sumv = sum(v for w, v in items)
        # Cost model from local measurement: a value-lane unit is roughly
        # 19x cheaper than an enumerated MITM subset on this class of box.
        if sumv <= 45000 and n * sumv <= 38 << (n // 2) and cap < 1 << 61:
            return swar_value(items, cap, base)
        return mitm(items, cap, base)
    return core_solve(items, cap, base)


def solve_flat(nums):
    if not nums:
        return []
    t = nums[0]
    out = []
    p = 1
    ok = t >= 0
    for _ in range(t if ok else 0):
        if p + 1 >= len(nums):
            ok = False
            break
        n = nums[p]
        cap = nums[p + 1]
        end = p + 2 + 2 * n
        if n < 0 or end > len(nums):
            ok = False
            break
        out.append(solve(nums[p + 2:end:2], nums[p + 3:end:2], cap))
        p = end
    if ok and p == len(nums):
        return out
    # Fallback: a single case without a leading count.
    if len(nums) >= 2:
        n = nums[0]
        cap = nums[1]
        end = 2 + 2 * n
        if 0 <= n and end <= len(nums):
            return [solve(nums[2:end:2], nums[3:end:2], cap)]
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(names):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        nums = list(map(int, data.split()))
        answers = solve_flat(nums)
        text = "".join("%d\n" % a for a in answers)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
            fh.write(text.encode())
    os._exit(0)


if __name__ == "__main__":
    main()
