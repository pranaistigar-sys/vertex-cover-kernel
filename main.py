import os

BIT = [1 << i for i in range(40)]


def _neighbours(adj, mask):
    out = 0
    while mask:
        lsb = mask & -mask
        out |= adj[lsb.bit_length() - 1]
        mask ^= lsb
    return out


def _bipartite(adj, mask):
    """Two colour classes of adj[mask] as masks, or None if an odd cycle exists."""
    left = right = 0
    rest = mask
    while rest:
        seed = rest & -rest
        left |= seed
        rest ^= seed
        frontier = seed
        side = 0
        while frontier:
            near = _neighbours(adj, frontier) & mask
            if side == 0:
                if near & left:
                    return None
                frontier = near & ~left & ~right
                right |= frontier
            else:
                if near & right:
                    return None
                frontier = near & ~left & ~right
                left |= frontier
            rest &= ~frontier
            side ^= 1
    return left, right


def _matching(adj, left, right):
    """Maximum bipartite matching size (Kuhn augmenting paths, low degree first)."""
    partner = {}

    def augment(u, seen):
        near = adj[u] & right
        while near:
            lsb = near & -near
            v = lsb.bit_length() - 1
            near ^= lsb
            if v in seen:
                continue
            seen.add(v)
            if v not in partner or augment(partner[v], seen):
                partner[v] = u
                return True
        return False

    starts = []
    x = left
    while x:
        lsb = x & -x
        starts.append(lsb.bit_length() - 1)
        x ^= lsb
    starts.sort(key=lambda u: (adj[u] & right).bit_count())
    total = 0
    for u in starts:
        if augment(u, set()):
            total += 1
    return total


def _components(adj, mask):
    parts = []
    rest = mask
    while rest:
        seed = rest & -rest
        part = seed
        frontier = seed
        while frontier:
            frontier = _neighbours(adj, frontier) & rest & ~part
            part |= frontier
        parts.append(part)
        rest &= ~part
    return parts


def _clique_mis(adj, mask, degs):
    """Maximum independent set size in adj[mask], searched as a maximum clique
    in the complement graph with a greedy-colouring bound (Tomita style)."""
    verts = []
    x = mask
    while x:
        lsb = x & -x
        verts.append(lsb.bit_length() - 1)
        x ^= lsb
    k = len(verts)
    spread = max(degs[v] for v in verts) - min(degs[v] for v in verts)
    if k >= 12 and spread >= 4 and sum(degs[v] for v in verts) <= 14 * k:
        # Relabel low-degree first: the colouring then packs far better on
        # irregular sparse graphs. Regular or dense graphs skip this cost.
        verts.sort(key=lambda v: degs[v])
        pos = [0] * 40
        for i, v in enumerate(verts):
            pos[v] = i
        comp = [0] * k
        full = (1 << k) - 1
        for i, v in enumerate(verts):
            near = 0
            y = adj[v] & mask
            while y:
                lsb = y & -y
                near |= BIT[pos[lsb.bit_length() - 1]]
                y ^= lsb
            comp[i] = full ^ near ^ BIT[i]
        start = full
    else:
        comp = [0] * 40
        for v in verts:
            comp[v] = mask ^ adj[v] ^ BIT[v]
        start = mask
    best = 0

    def expand(depth, cand):
        nonlocal best
        order = []
        colours = []
        colour = 0
        p = cand
        while p:
            colour += 1
            avail = p
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                colours.append(colour)
                p ^= lsb
                avail &= ~lsb
                avail &= ~comp[v]
        for idx in range(len(order) - 1, -1, -1):
            if depth + colours[idx] <= best:
                return
            v = order[idx]
            nxt = cand & comp[v]
            if nxt:
                expand(depth + 1, nxt)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~BIT[v]

    expand(0, start)
    return best


def _solve_mask(adj, mask):
    """Minimum vertex cover size of the induced subgraph adj[mask]."""
    degs = {}
    x = mask
    total_deg = 0
    min_deg = 99
    while x:
        lsb = x & -x
        v = lsb.bit_length() - 1
        x ^= lsb
        d = (adj[v] & mask).bit_count()
        degs[v] = d
        total_deg += d
        if d < min_deg:
            min_deg = d
    k = mask.bit_count()
    if total_deg == 0:
        return 0
    if total_deg <= 10 * k:
        sides = _bipartite(adj, mask)
        if sides is not None:
            return _matching(adj, sides[0], sides[1])
    parts = _components(adj, mask)
    if len(parts) > 1:
        return sum(_solve_mask(adj, part) for part in parts)
    if min_deg <= 1:
        # A leaf's neighbour belongs to some minimum cover; an isolated
        # vertex to none. Peel both kinds, then solve what remains.
        cover = 0
        m = mask
        while True:
            changed = False
            x = m
            while x:
                lsb = x & -x
                v = lsb.bit_length() - 1
                x ^= lsb
                if not (m >> v) & 1:
                    continue
                near = adj[v] & m
                d = near.bit_count()
                if d == 0:
                    m &= ~lsb
                    changed = True
                elif d == 1:
                    cover += 1
                    m &= ~lsb
                    m &= ~near
                    changed = True
            if not changed:
                break
        if not m:
            return cover
        return cover + _solve_mask(adj, m)
    return k - _clique_mis(adj, mask, degs)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    i = 1
    for _ in range(nums[0]):
        n, m = nums[i], nums[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u, v = nums[i], nums[i + 1]
            i += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(_solve_mask(adj, (1 << n) - 1)))
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
