"""Exact minimum vertex cover for batches of small graphs (N <= 40).

MVC = N - alpha, where alpha is the maximum independent set size, so the
solver works on alpha throughout.  Per connected component it picks the
cheapest exact route:

* bipartite component -> Koenig: alpha = size - maximum matching
  (greedy matching first, then Kuhn augmentations for the rest);
* component with leaves -> leaf reduction (some maximum independent set
  contains every leaf, so take the leaf and drop its parent), then the
  remaining core is solved recursively;
* otherwise -> Tomita-style maximum clique branch and bound on the
  complement graph with greedy colouring bounds, seeded by two greedy
  independent sets.  Sparse components with a wide degree spread are
  relabelled by ascending degree first, which makes the colouring pick
  low-degree vertices early and tightens the bound.

Adjacency is stored as Python-int bitmasks, so neighbourhood operations
are single big-int ops.  Duplicate / reversed edges collapse for free.
"""

import os
import sys

BIT = [1 << i for i in range(40)]


def matching_size(adj, part_a, part_b):
    """Maximum bipartite matching size (Kuhn, greedy-seeded)."""
    if part_a.bit_count() > part_b.bit_count():
        part_a, part_b = part_b, part_a
    lefts = []
    rest = part_a
    while rest:
        lsb = rest & -rest
        rest ^= lsb
        nbrs = []
        mm = adj[lsb.bit_length() - 1] & part_b
        while mm:
            low = mm & -mm
            nbrs.append(low.bit_length() - 1)
            mm ^= low
        lefts.append(nbrs)
    match_r = {}
    matched_l = [False] * len(lefts)
    order = sorted(range(len(lefts)), key=lambda i: len(lefts[i]))
    size = 0
    for u in order:
        for w in lefts[u]:
            if w not in match_r:
                match_r[w] = u
                matched_l[u] = True
                size += 1
                break

    def augment(u, seen):
        for w in lefts[u]:
            if w in seen:
                continue
            seen.add(w)
            if w not in match_r or augment(match_r[w], seen):
                match_r[w] = u
                return True
        return False

    for u in order:
        if not matched_l[u] and augment(u, set()):
            size += 1
    return size


def clique_alpha(adj, comp, verts, degs, relabel):
    """Maximum independent set size of one component, via max clique on
    the complement with greedy colouring bounds (MCS branch and bound)."""
    # Seed the incumbent with greedy independent sets in natural order and
    # in ascending-degree order; both scans are O(N) bit tests.
    best = 0
    taken = 0
    for v in verts:
        if not adj[v] & taken:
            taken |= BIT[v]
            best += 1
    by_deg = [v for _, v in sorted(zip(degs, verts))]
    cnt = 0
    taken = 0
    for v in by_deg:
        if not adj[v] & taken:
            taken |= BIT[v]
            cnt += 1
    if cnt > best:
        best = cnt

    if relabel:
        # Renumber so index order is ascending degree; the colouring loop
        # below consumes vertices lowest-index first.
        n = len(by_deg)
        pos = [0] * 40
        for i, v in enumerate(by_deg):
            pos[v] = i
        full = (1 << n) - 1
        cadj = [0] * n
        for i, v in enumerate(by_deg):
            cm = 0
            mm = adj[v] & comp
            while mm:
                lsb = mm & -mm
                cm |= BIT[pos[lsb.bit_length() - 1]]
                mm ^= lsb
            cadj[i] = full ^ cm ^ BIT[i]
        start = full
    else:
        cadj = [0] * 40
        for v in verts:
            cadj[v] = comp ^ adj[v] ^ BIT[v]
        start = comp

    def expand(size, cand):
        nonlocal best
        # Greedy colouring of the complement: each colour class is a
        # clique of the original graph, so it holds at most one vertex
        # of any independent set -- the colour number bounds the gain.
        order_v = []
        order_c = []
        pool = cand
        colour = 0
        while pool:
            colour += 1
            q = pool
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                order_v.append(v)
                order_c.append(colour)
                pool ^= lsb
                q &= ~(cadj[v] | lsb)
        for i in range(len(order_v) - 1, -1, -1):
            if size + order_c[i] <= best:
                return
            v = order_v[i]
            nxt = cand & cadj[v]
            if nxt:
                expand(size + 1, nxt)
            elif size + 1 > best:
                best = size + 1
            cand &= ~BIT[v]

    expand(0, start)
    return best


def leaf_strip(adj, comp, verts, degs):
    """Apply the leaf reduction until the core has minimum degree >= 2.
    Returns (independent vertices taken, remaining core mask)."""
    deg = [0] * 40
    for v, d in zip(verts, degs):
        deg[v] = d
    stack = [v for v, d in zip(verts, degs) if d <= 1]
    removed = 0
    taken = 0
    while stack:
        v = stack.pop()
        if removed >> v & 1:
            continue
        if deg[v] == 0:
            taken += 1
            removed |= BIT[v]
        elif deg[v] == 1:
            nb = adj[v] & ~removed
            if not nb:
                taken += 1
                removed |= BIT[v]
                continue
            u = (nb & -nb).bit_length() - 1
            taken += 1
            removed |= BIT[v] | BIT[u]
            mm = adj[u] & comp & ~removed
            while mm:
                lsb = mm & -mm
                w = lsb.bit_length() - 1
                mm ^= lsb
                deg[w] -= 1
                if deg[w] <= 1:
                    stack.append(w)
    return taken, comp & ~removed


def solve_graph(adj, n):
    """Minimum vertex cover size of one graph given as adjacency masks."""
    alpha = 0
    rest = 0
    for v in range(n):
        if adj[v]:
            rest |= BIT[v]
        else:
            alpha += 1  # isolated vertices are always in the MIS
    stack = [rest] if rest else []
    while stack:
        rem = stack.pop()
        while rem:
            # One BFS yields the component, its bipartition, and whether
            # it is bipartite at all: an edge back into the current part
            # is an odd cycle.
            seed = rem & -rem
            part_a = seed
            part_b = 0
            frontier = seed
            seen = seed
            bip = True
            cur_a = True
            while frontier:
                nxt = 0
                f = frontier
                while f:
                    lsb = f & -f
                    f ^= lsb
                    nxt |= adj[lsb.bit_length() - 1]
                if bip and nxt & (part_a if cur_a else part_b):
                    bip = False
                nxt &= rem & ~seen
                if cur_a:
                    part_b |= nxt
                else:
                    part_a |= nxt
                seen |= nxt
                frontier = nxt
                cur_a = not cur_a
            comp = seen
            rem &= ~comp
            cn = comp.bit_count()
            if cn == 1:
                alpha += 1
                continue
            if bip:
                alpha += cn - matching_size(adj, part_a, part_b)
                continue
            verts = []
            degs = []
            m = comp
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                verts.append(v)
                degs.append((adj[v] & comp).bit_count())
            if min(degs) <= 1:
                taken, core = leaf_strip(adj, comp, verts, degs)
                alpha += taken
                if core:
                    stack.append(core)
                continue
            relabel = (
                sum(degs) <= 12 * cn and max(degs) - min(degs) >= 4
            )
            alpha += clique_alpha(adj, comp, verts, degs, relabel)
    return n - alpha


_COMMA = bytes.maketrans(b" \n", b",,")


def parse_ints(data):
    """All integers in the batch.  For very large inputs the C JSON
    scanner beats split+int by enough to pay for its import; the input
    format (plain decimals, single space / LF separators) maps onto a
    JSON array by translating separators to commas."""
    if len(data) > 300000:
        try:
            import json

            return json.loads(b"[" + data.translate(_COMMA).rstrip(b",") + b"]")
        except Exception:
            pass
    return list(map(int, data.split()))


def solve_batch(data):
    nums = parse_ints(data)
    if not nums:
        return b""
    answers = []
    i = 1
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        seg = nums[i : i + 2 * m]
        i += 2 * m
        for u, v in zip(seg[0::2], seg[1::2]):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(solve_graph(adj, n)))
    return ("\n".join(answers) + "\n").encode()


def main():
    in_dir = (
        os.environ.get("MAKEFUN_INPUT_DIR")
        or os.environ.get("INPUT_DIR")
        or "/input"
    )
    out_dir = (
        os.environ.get("MAKEFUN_OUTPUT_DIR")
        or os.environ.get("OUTPUT_DIR")
        or "/output"
    )
    name = None
    try:
        entries = sorted(os.listdir(in_dir))
    except OSError:
        entries = []
    for entry in entries:
        if os.path.isfile(os.path.join(in_dir, entry)):
            name = entry
            break
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = solve_batch(data)
        stem = name[:-3] if name.endswith(".in") else name
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, stem + ".out"), "wb") as fh:
            fh.write(result)
    else:
        # Local sample check only: grading always provides /input.
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(solve_batch(data))


if __name__ == "__main__":
    main()
