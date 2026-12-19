"""Fastest maze shortest-path solver: hybrid A* / bitset BFS / bidirectional BFS.

Reads the single /input/<id>.in file (mazes separated by one empty line),
writes one answer per maze to /output/<id>.out.  The solver per maze is
chosen from cheap statistics (wall fraction from row-block samples, long
wall runs, row/column structure): A* with a Dial bucket queue wins on open
and lightly walled grids, a whole-grid bitset BFS (Python ints) wins in the
percolation band, and bidirectional level BFS over a padded byte grid wins
on perfect mazes, serpentines and dense walls.  A* and bitset runs carry
work caps and fall back to bidirectional BFS, so no maze type can blow up.
"""
import os

TAB = bytes.maketrans(b'.#SE\n', b'\x00\x01\x02\x03\x01')
BTAB = bytes.maketrans(b'.#SE\n', b'10110')
BIG = 1 << 30


def bidir(raw, w, s, e, cap=1 << 62):
    st = w + 1
    g = bytearray(b'\x01' * st + raw.translate(TAB) + b'\x01' * st)
    s += st
    e += st
    fa = [s]
    fb = [e]
    da = db = 0
    exp = 0
    while fa and fb:
        if len(fa) <= len(fb):
            da += 1
            nf = []
            ap = nf.append
            mark = 2
            other = 3
            cur = fa
        else:
            db += 1
            nf = []
            ap = nf.append
            mark = 3
            other = 2
            cur = fb
        exp += len(cur)
        if exp > cap:
            return None
        for p in cur:
            n = p - 1
            v = g[n]
            if not v:
                g[n] = mark
                ap(n)
            elif v == other:
                return da + db
            n = p + 1
            v = g[n]
            if not v:
                g[n] = mark
                ap(n)
            elif v == other:
                return da + db
            n = p - st
            v = g[n]
            if not v:
                g[n] = mark
                ap(n)
            elif v == other:
                return da + db
            n = p + st
            v = g[n]
            if not v:
                g[n] = mark
                ap(n)
            elif v == other:
                return da + db
        if mark == 2:
            fa = nf
        else:
            fb = nf
    return -1


def bitset(raw, w, s, e, maxlev=1 << 62):
    st = w + 1
    openm = int(raw.translate(BTAB), 2)
    ln = len(raw)
    f = 1 << (ln - 1 - s)
    target = 1 << (ln - 1 - e)
    avail = openm & ~f
    d = 0
    while f:
        d += 1
        if d > maxlev:
            return None
        f = ((f << 1) | (f >> 1) | (f << st) | (f >> st)) & avail
        if f & target:
            return d
        avail ^= f
    return -1


def astar(raw, w, s, e, cap):
    st = w + 1
    g = bytearray(b'\x01' * st + raw.translate(TAB) + b'\x01' * st)
    s += st
    e += st
    er, ec = divmod(e, st)
    sr, sc = divmod(s, st)
    h0 = abs(sr - er) + abs(sc - ec)
    dist = [BIG] * len(g)
    dist[s] = 0
    buckets = [[] for _ in range(h0 + 64)]
    buckets[h0].append(s)
    cur = h0
    left = 1
    exp = 0
    nb = len(buckets)
    while left:
        b = buckets[cur]
        while not b:
            cur += 1
            if cur >= nb:
                return -1
            b = buckets[cur]
        p = b.pop()
        left -= 1
        if g[p] == 4:
            continue
        if p == e:
            return dist[p]
        g[p] = 4
        exp += 1
        if exp > cap:
            return None
        d = dist[p] + 1
        r, c = divmod(p, st)
        n = p - 1
        if g[n] != 1 and dist[n] > d:
            dist[n] = d
            f = cur + (2 if c <= ec else 0)
            if f >= nb:
                buckets.extend([] for _ in range(f - nb + 256))
                nb = len(buckets)
            buckets[f].append(n)
            left += 1
        n = p + 1
        if g[n] != 1 and dist[n] > d:
            dist[n] = d
            f = cur + (2 if c >= ec else 0)
            if f >= nb:
                buckets.extend([] for _ in range(f - nb + 256))
                nb = len(buckets)
            buckets[f].append(n)
            left += 1
        n = p - st
        if g[n] != 1 and dist[n] > d:
            dist[n] = d
            f = cur + (2 if r <= er else 0)
            if f >= nb:
                buckets.extend([] for _ in range(f - nb + 256))
                nb = len(buckets)
            buckets[f].append(n)
            left += 1
        n = p + st
        if g[n] != 1 and dist[n] > d:
            dist[n] = d
            f = cur + (2 if r >= er else 0)
            if f >= nb:
                buckets.extend([] for _ in range(f - nb + 256))
                nb = len(buckets)
            buckets[f].append(n)
            left += 1
    return -1


def solve(raw):
    w = raw.find(b'\n')
    if w < 0:
        w = len(raw)
    st = w + 1
    s = raw.find(b'S')
    e = raw.find(b'E')
    n = len(raw)
    h = (n + 1) // st
    d = s - e
    if d == 1 or d == -1 or d == st or d == -st:
        return 1
    sr, sc = divmod(s, st)
    er, ec = divmod(e, st)
    manh = abs(sr - er) + abs(sc - ec)
    if h == 1:
        lo, hi = (s, e) if s < e else (e, s)
        return -1 if 35 in raw[lo:hi] else hi - lo
    if w == 1:
        lo, hi = (s, e) if s < e else (e, s)
        return -1 if 35 in raw[lo:hi:2] else (hi - lo) // 2
    # S or E shut in by walls and edges on all four sides: no path.
    if ((sc == 0 or raw[s - 1] == 35) and (sc == w - 1 or raw[s + 1] == 35)
            and (sr == 0 or raw[s - st] == 35)
            and (sr == h - 1 or raw[s + st] == 35)):
        return -1
    if ((ec == 0 or raw[e - 1] == 35) and (ec == w - 1 or raw[e + 1] == 35)
            and (er == 0 or raw[e - st] == 35)
            and (er == h - 1 or raw[e + st] == 35)):
        return -1
    # Wall fraction, estimated from row blocks so maze parity cannot bias it.
    if n < 60000:
        wf = raw.count(35) / n
    else:
        rows_b = max(4, 4096 // st)
        c = 0
        tot = 0
        for off in (0, h // 4, h // 2, 3 * h // 4):
            seg = raw[off * st:(off + rows_b) * st]
            c += seg.count(35)
            tot += len(seg)
        wf = c / tot
    if wf < 0.06:
        walls = raw.count(35)
        if walls == 0:
            return manh
        wf = walls / n
        if walls < 2.2 * min(h, w) or wf < 0.004:
            # Sparse walls: a barrier, a cup or a closed box.  Probe with a
            # capped bidirectional search (catches a small enclosed side),
            # else bitset BFS, whose cost follows the component diameter.
            r = bidir(raw, w, s, e, 9000)
            if r is not None:
                return r
            return bitset(raw, w, s, e)
    if raw.count(b'#' * 32) > n // 2000 and wf > 0.1:
        return bidir(raw, w, s, e)  # horizontal serpentine corridors
    if 0.18 < wf < 0.46 and n > 8000:
        rmax = 0.0
        rmin = 1.0
        step = max(1, h // 16)
        for r in range(0, h, step):
            f = raw[r * st:r * st + w].count(35) / w
            if f > rmax:
                rmax = f
            if f < rmin:
                rmin = f
        if rmax > 0.75 and rmin < 0.35:
            # Looped / rooms / perfect structure.
            if wf <= 0.38:
                r = astar(raw, w, s, e, max(30000, n // 6))
                return r if r is not None else bidir(raw, w, s, e)
            if wf <= 0.45:
                r = bitset(raw, w, s, e, min(2 * manh + 200, 300_000_000 // n))
                return r if r is not None else bidir(raw, w, s, e)
            return bidir(raw, w, s, e)
        cmax = 0.0
        cmin = 1.0
        step = max(1, w // 16)
        for c in range(0, w, step):
            f = raw[c::st].count(35) / h
            if f > cmax:
                cmax = f
            if f < cmin:
                cmin = f
        if cmax > 0.85 and cmin < 0.2:
            return bidir(raw, w, s, e)  # vertical serpentine corridors
    if wf >= 0.40:
        return bidir(raw, w, s, e)
    if wf <= 0.305:
        r = astar(raw, w, s, e, max(30000, n // 6))
        return r if r is not None else bidir(raw, w, s, e)
    r = bitset(raw, w, s, e, min(2 * manh + 200, 300_000_000 // n))
    return r if r is not None else bidir(raw, w, s, e)


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'
    name = [f for f in os.listdir(in_dir) if f.endswith('.in')][0]
    with open(os.path.join(in_dir, name), 'rb') as fh:
        data = fh.read().rstrip(b'\n')
    answers = [str(solve(maze)) for maze in data.split(b'\n\n')]
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, name[:-3] + '.out')
    fd = os.open(out_path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    with os.fdopen(fd, 'w') as fh:
        fh.write('\n'.join(answers) + '\n')
    os.chmod(out_path, 0o644)


if __name__ == '__main__':
    main()
