"""Exact minimum vertex cover size for a batch of small undirected graphs.

Reads the only ``<id>.in`` file in the input directory
(``MAKEFUN_INPUT_DIR``, default ``/input``) and writes one integer per
graph to ``<id>.out`` in the output directory (``MAKEFUN_OUTPUT_DIR``,
default ``/output``).  Input format: ``T`` then, per graph, ``N M``
followed by ``M`` edge lines ``u v`` (edges may repeat, either way round).

Method: minimum vertex cover = N - (maximum independent set size).
Each graph is split into connected components with bitmask BFS, which
also 2-colours the component.  Bipartite components are solved exactly
by Koenig's theorem (size - maximum matching, greedy matching first,
then augmenting paths).  Other components are relabelled by decreasing
degree and go to a bitmask branch-and-bound maximum-independent-set
search: degree-0/1 reductions, degree-2 folding, a min-degree greedy
lower bound, a greedy clique-cover upper bound at every node (which
closes dense graphs immediately), and branching on a maximum-degree
vertex (take it, or drop it).
"""

import os
import sys

BITS = [1 << i for i in range(64)]


def greedy_matching_size(adj, left, right):
    """Maximum matching size in a bipartite graph given by colour masks.

    A greedy pass matches most vertices in dense graphs; Kuhn's
    augmenting-path search then finishes the rest exactly.
    """
    match_r = {}  # right vertex -> left vertex
    free_right = right
    unmatched = []
    m = left
    while m:
        lsb = m & -m
        u = lsb.bit_length() - 1
        m ^= lsb
        cand = adj[u] & free_right
        if cand:
            v = (cand & -cand).bit_length() - 1
            match_r[v] = u
            free_right ^= BITS[v]
        else:
            unmatched.append(u)
    size = len(match_r)

    def augment(u, seen):
        cand = adj[u] & right
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            if v in seen:
                continue
            seen.add(v)
            if v not in match_r or augment(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    for u in unmatched:
        if augment(u, set()):
            size += 1
    return size


def greedy_independent(adj, p):
    """Min-degree greedy independent set size (a lower bound)."""
    count = 0
    while p:
        best_v = -1
        best_d = 65
        m = p
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & p).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
                if d <= 1:
                    break
        count += 1
        p &= ~(adj[best_v] | BITS[best_v])
    return count


def clique_cover_bound(adj, p, limit):
    """Greedy partition into cliques; the count bounds any independent set.

    Aborts as soon as the count passes ``limit``: the caller only needs
    to know whether the bound can prune, so a weak bound stays cheap.
    Vertices are relabelled by decreasing degree, so taking the lowest
    set bit first grows each clique from a high-degree vertex.
    """
    cliques = 0
    while p:
        cliques += 1
        if cliques > limit:
            return cliques
        cand = p
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            p ^= lsb
            cand &= adj[v]
    return cliques


def relabel(adj, p, verts, degs):
    """Renumber the vertices of p as 0..k-1 by decreasing degree."""
    order = sorted(range(len(verts)), key=degs.__getitem__, reverse=True)
    pos = [0] * len(adj)
    for i, idx in enumerate(order):
        pos[verts[idx]] = i
    adj2 = [0] * len(verts)
    for i, idx in enumerate(order):
        mm = adj[verts[idx]] & p
        mask = 0
        while mm:
            lsb = mm & -mm
            mask |= BITS[pos[lsb.bit_length() - 1]]
            mm ^= lsb
        adj2[i] = mask
    return adj2, (1 << len(verts)) - 1


def max_independent(adj, p):
    """Exact maximum independent set size of the subgraph induced by p."""
    verts = []
    degs = []
    m = p
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        verts.append(v)
        degs.append((adj[v] & p).bit_count())
    # Relabelling iterates every edge, so it only pays on larger,
    # sparser components, where degree order strengthens the bound.
    if len(verts) > 12 and sum(degs) <= len(verts) * len(verts) // 2:
        adj, p = relabel(adj, p, verts, degs)
    best = greedy_independent(adj, p)

    def search(adj, p, cur):
        nonlocal best
        # Reductions, from one degree scan per round: degree-0 vertices
        # are free, leaves can always be taken (with their neighbour
        # removed), and a degree-2 vertex is folded (below).
        while True:
            leaves = []
            deg2 = -1
            deg2_nb = 0
            branch_v = -1
            branch_d = -1
            m = p
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nb = adj[v] & p
                d = nb.bit_count()
                if d == 0:
                    cur += 1
                    p ^= lsb
                elif d == 1:
                    leaves.append((v, nb))
                elif d == 2 and deg2 < 0:
                    deg2 = v
                    deg2_nb = nb
                if d > branch_d:
                    branch_d = d
                    branch_v = v
            if leaves:
                # Take leaves one by one; a leaf whose neighbour was
                # already removed is isolated now and still taken, and
                # a leaf already removed (the other end of a single
                # edge) is skipped.  Each take is safe in the graph
                # current at that moment.
                for v, nb in leaves:
                    if p >> v & 1:
                        cur += 1
                        p &= ~(BITS[v] | nb)
                continue
            if deg2 >= 0:
                a = (deg2_nb & -deg2_nb).bit_length() - 1
                b = (deg2_nb ^ BITS[a]).bit_length() - 1
                if adj[a] >> b & 1:
                    # Triangle: some optimum contains the degree-2
                    # vertex (swap it in for a or b if needed).
                    cur += 1
                    p &= ~(BITS[deg2] | deg2_nb)
                    continue
                # Folding: replace the degree-2 vertex and its two
                # non-adjacent neighbours a, b by one vertex (reusing
                # the degree-2 vertex's bit) joined to every neighbour
                # of a or b.  The optimum grows by exactly one.
                new_nb = ((adj[a] | adj[b]) & p) & ~(BITS[deg2] | deg2_nb)
                adj2 = adj[:]
                adj2[deg2] = new_nb
                mm = p & ~deg2_nb
                while mm:
                    lsb = mm & -mm
                    v = lsb.bit_length() - 1
                    mm ^= lsb
                    if v == deg2:
                        continue
                    if new_nb >> v & 1:
                        adj2[v] |= BITS[deg2]
                    else:
                        adj2[v] &= ~BITS[deg2]
                search(adj2, p & ~deg2_nb, cur + 1)
                return
            break
        if not p:
            if cur > best:
                best = cur
            return
        if cur + p.bit_count() <= best:
            return
        if clique_cover_bound(adj, p, best - cur) <= best - cur:
            return
        # Branch on a maximum-degree vertex: take it or drop it.
        search(adj, p & ~(adj[branch_v] | BITS[branch_v]), cur + 1)
        search(adj, p ^ BITS[branch_v], cur)

    search(adj, p, 0)
    return best


def cover_size(n, adj):
    """Minimum vertex cover size: sum over connected components."""
    remaining = (1 << n) - 1
    answer = 0
    while remaining:
        # Bitmask BFS: discover one component and try to 2-colour it.
        seed = remaining & -remaining
        colour_a = seed
        colour_b = 0
        frontier = seed
        frontier_is_a = True
        bipartite = True
        seen = seed
        while frontier:
            neigh = 0
            m = frontier
            while m:
                lsb = m & -m
                neigh |= adj[lsb.bit_length() - 1]
                m ^= lsb
            if bipartite:
                same = colour_a if frontier_is_a else colour_b
                if neigh & same:
                    bipartite = False
            new = neigh & ~seen
            seen |= new
            if bipartite:
                if frontier_is_a:
                    colour_b |= new
                else:
                    colour_a |= new
            frontier = new
            frontier_is_a = not frontier_is_a
        remaining &= ~seen
        size = seen.bit_count()
        if size == 1:
            continue  # isolated vertex: never in a minimum cover
        if bipartite:
            # Koenig: cover = maximum matching.  Match from the
            # smaller colour class to keep the search short.
            if colour_a.bit_count() <= colour_b.bit_count():
                answer += greedy_matching_size(adj, colour_a, colour_b)
            else:
                answer += greedy_matching_size(adj, colour_b, colour_a)
        else:
            answer += size - max_independent(adj, seen)
    return answer


def solve(data):
    nums = iter(map(int, data.split()))
    try:
        t = next(nums)
    except StopIteration:
        return b""
    out = []
    for _ in range(t):
        n = next(nums)
        m = next(nums)
        adj = [0] * n
        for _ in range(m):
            u = next(nums)
            v = next(nums)
            adj[u] |= BITS[v]
            adj[v] |= BITS[u]
        out.append(str(cover_size(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if not names:
        # Local sample check only; grading always mounts an input file.
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))
        return
    name = sorted(names)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        result = solve(fh.read())
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "wb") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
