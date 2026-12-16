"""Exact minimum vertex cover sizes for a batch of small graphs.

Reads the batch from the single file in /input and writes one answer per
graph to the matching file in /output (falling back to stdin/stdout when
there is no /input file, which is how the public sample is checked).

Method, per connected component (vertices are bits of a Python int):
  * a greedy independent set (lowest degree first) gives a lower bound on
    the maximum independent set, and a greedy clique cover gives an upper
    bound; when they meet the component is solved at the root;
  * sparse components are checked for bipartiteness and, when bipartite,
    solved exactly by Koenig's theorem via a maximum matching;
  * sparse irregular components use a branch-and-bound on the independent
    set with leaf reduction and the clique-cover bound;
  * everything else uses a Tomita-style maximum-clique search (MCS) on the
    complement graph with a greedy colouring bound.
The cover size is the component size minus the independence number.
"""

import os
import sys

BIT = [1 << i for i in range(40)]
# Vertex numbers, N and T are all at most 64, so their tokens can be
# translated through this table instead of int(); M alone uses int().
TOK = {str(i).encode(): i for i in range(65)}


def bipartite_cover(adj, mask):
    """Maximum matching size if the component is bipartite, else -1."""
    left = []
    rest = mask
    while rest:
        seed = rest & -rest
        left.append(seed.bit_length() - 1)
        frontier = seed
        seen = seed
        colour = 0
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                f ^= b
                nxt |= adj[b.bit_length() - 1]
            nxt &= mask
            if nxt & frontier:
                return -1
            new = nxt & ~seen
            colour ^= 1
            if colour == 0:
                f = new
                while f:
                    b = f & -f
                    left.append(b.bit_length() - 1)
                    f ^= b
            seen |= new
            frontier = new
        rest &= ~seen
    match_r = [-1] * 40

    def augment(u, vis):
        nb = adj[u] & mask
        while nb:
            b = nb & -nb
            w = b.bit_length() - 1
            nb ^= b
            if vis[w]:
                continue
            vis[w] = True
            if match_r[w] < 0 or augment(match_r[w], vis):
                match_r[w] = u
                return True
        return False

    size = 0
    left.sort(key=lambda v: (adj[v] & mask).bit_count())
    for u in left:
        if augment(u, [False] * 40):
            size += 1
    return size


def independence_number(adj, mask):
    """Exact size of a maximum independent set inside mask."""
    n = mask.bit_count()
    degs = {}
    deg_sum = 0
    min_deg = 99
    m = mask
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        d = (adj[v] & mask).bit_count()
        degs[v] = d
        deg_sum += d
        if d < min_deg:
            min_deg = d
    avg_deg = deg_sum / n

    # Greedy independent set, lowest degree first: the incumbent.
    taken = 0
    best = 0
    for v in sorted(degs, key=degs.get):
        if not adj[v] & taken:
            taken |= BIT[v]
            best += 1

    # Greedy clique cover: an upper bound on the independence number.
    cover = 0
    m = mask
    while m:
        cover += 1
        c = m
        while c:
            b = c & -c
            m &= ~b
            c &= adj[b.bit_length() - 1]
    if cover <= best:
        return best

    if avg_deg <= 7:
        matching = bipartite_cover(adj, mask)
        if matching >= 0:
            return n - matching

    if avg_deg <= 6 and min_deg <= 3:
        # Sparse and irregular: branch on a highest-degree vertex, with
        # leaf reduction and the clique-cover bound at every node.
        def search(mask, cur):
            nonlocal best
            while True:
                if not mask:
                    if cur > best:
                        best = cur
                    return
                m = mask
                branch_v = -1
                branch_d = -1
                leaf = -1
                leaf_nb = 0
                while m:
                    b = m & -m
                    v = b.bit_length() - 1
                    m ^= b
                    nb = adj[v] & mask
                    d = nb.bit_count()
                    if d <= 1:
                        leaf = v
                        leaf_nb = nb
                        break
                    if d > branch_d:
                        branch_d = d
                        branch_v = v
                if leaf >= 0:
                    # Some optimum contains the leaf (or the isolated
                    # vertex); taking it removes it and its neighbour.
                    cur += 1
                    mask &= ~(BIT[leaf] | leaf_nb)
                    continue
                break
            bound = 0
            m = mask
            while m:
                bound += 1
                c = m
                while c:
                    b = c & -c
                    m &= ~b
                    c &= adj[b.bit_length() - 1]
            if cur + bound <= best:
                return
            v = branch_v
            search(mask & ~(BIT[v] | adj[v]), cur + 1)
            search(mask & ~BIT[v], cur)

        search(mask, 0)
        return best

    # Maximum clique in the complement graph, MCS style: candidates are
    # greedily coloured (colour classes are cliques of the original graph)
    # and the colour numbers bound what a branch can still reach.
    cadj = [0] * 40
    m = mask
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        cadj[v] = mask & ~adj[v] & ~b

    def colour_sort(cands):
        order = []
        bounds = []
        colour = 0
        uncoloured = cands
        while uncoloured:
            colour += 1
            avail = uncoloured
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                bounds.append(colour)
                uncoloured &= ~b
                avail &= ~b
                avail &= ~cadj[v]
        return order, bounds

    if avg_deg <= 12 and min_deg <= 4:
        # Root colouring in degree order (lowest original degree first)
        # tightens the bound on medium-density irregular graphs.
        classes = []
        paired = []
        for v in sorted(degs, key=degs.get):
            for k, cm in enumerate(classes):
                if not cm & cadj[v]:
                    classes[k] = cm | BIT[v]
                    paired.append((k + 1, v))
                    break
            else:
                classes.append(BIT[v])
                paired.append((len(classes), v))
        paired.sort()
        bounds = [b for b, v in paired]
        order = [v for b, v in paired]
    else:
        order, bounds = colour_sort(mask)
    if bounds and bounds[-1] <= best:
        return best

    def expand(depth, cands, order, bounds):
        nonlocal best
        for i in range(len(order) - 1, -1, -1):
            if depth + bounds[i] <= best:
                return
            v = order[i]
            new_cands = cands & cadj[v]
            if new_cands:
                expand(depth + 1, new_cands, *colour_sort(new_cands))
            elif depth + 1 > best:
                best = depth + 1
            cands &= ~BIT[v]

    expand(0, mask, order, bounds)
    return best


def cover_size(n, adj):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= BIT[v]
    total = 0
    rest = active
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                f ^= b
                nxt |= adj[b.bit_length() - 1]
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest &= ~comp
        total += comp.bit_count() - independence_number(adj, comp)
    return total


def solve_data(data):
    tok = data.split()
    if not tok:
        return []
    answers = []
    i = 1
    for _ in range(TOK[tok[0]]):
        n = TOK[tok[i]]
        m = int(tok[i + 1])
        i += 2
        adj = [0] * n
        seg = tok[i:i + 2 * m]
        i += 2 * m
        for a, b in zip(seg[0::2], seg[1::2]):
            u = TOK[a]
            v = TOK[b]
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(cover_size(n, adj))
    return answers


def main():
    names = []
    try:
        names = sorted(os.listdir("/input"))
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        answers = solve_data(data)
        out_name = name[:-2] + "out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "wb") as fh:
            fh.write(("\n".join(map(str, answers)) + "\n").encode())
    else:
        answers = solve_data(sys.stdin.buffer.read())
        sys.stdout.write("\n".join(map(str, answers)) + "\n")


main()
