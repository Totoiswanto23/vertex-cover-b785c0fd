"""Exact minimum vertex cover size for a batch of small graphs.

Minimum vertex cover = N - (maximum independent set size), so the solver
computes alpha(G) exactly and subtracts.  Two exact kernels share the work:

* sparse / medium graphs: branch-and-reduce maximum independent set over
  Python-int bitmasks.  Vertices of degree 0 or 1 are taken into the
  independent set outright (a leaf's parent can always be swapped for the
  leaf), a degree-2 vertex inside a triangle is taken too, disconnected
  remainders are split, and otherwise we branch on a highest-degree vertex
  (take it, or drop it), with memoisation on the reduced mask.
* dense graphs: maximum clique on the complement graph with a greedy
  colouring bound (Tomita-style MCQ), which is far faster when alpha is
  small.

Input: the single file in $MAKEFUN_INPUT_DIR (default /input), answers to
the matching .out file in $MAKEFUN_OUTPUT_DIR (default /output).  With no
input file present, falls back to stdin/stdout so the public sample check
``python3 main.py < sample.txt`` also works.
"""

import os
import sys


def alpha_mis(adj, mask):
    """Maximum independent set size of the subgraph induced by mask."""
    memo = {}

    def rec(mask):
        add = 0
        # Reductions: degree 0/1 vertices (and degree-2 in a triangle)
        # can always be taken into some maximum independent set.
        while mask:
            m = mask
            reduced = False
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                if not mask & lsb:
                    continue
                nb = adj[v] & mask
                d = nb.bit_count()
                if d == 0:
                    add += 1
                    mask ^= lsb
                    reduced = True
                elif d == 1:
                    add += 1
                    mask &= ~(lsb | nb)
                    reduced = True
                elif d == 2:
                    a = (nb & -nb).bit_length() - 1
                    b = (nb ^ (1 << a)).bit_length() - 1
                    if adj[a] >> b & 1:
                        # Triangle: some optimum contains v itself.
                        add += 1
                        mask &= ~(lsb | nb)
                        reduced = True
            if not reduced:
                break
        if not mask:
            return add
        hit = memo.get(mask)
        if hit is not None:
            return add + hit
        # Split disconnected remainders: alpha adds over components.
        lsb = mask & -mask
        comp = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & mask & ~comp
            comp |= frontier
        if comp != mask:
            val = rec(comp) + rec(mask ^ comp)
            memo[mask] = val
            return add + val
        # Branch on a highest-degree vertex: take it, or drop it.
        m = mask
        best_v = 0
        best_d = -1
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & mask).bit_count()
            if d > best_d:
                best_d = d
                best_v = v
        bit = 1 << best_v
        incl = 1 + rec(mask & ~(bit | adj[best_v]))
        excl = rec(mask ^ bit)
        val = incl if incl > excl else excl
        memo[mask] = val
        return add + val

    return rec(mask)


def alpha_clique(adj, n):
    """Maximum independent set size via max clique on the complement."""
    full = (1 << n) - 1
    cadj = [full ^ adj[v] ^ (1 << v) for v in range(n)]
    best = 0

    def colour_sort(p):
        # Greedy colouring of the candidate set p (complement graph):
        # returns vertices in colour order with their colour numbers,
        # so colour[i] bounds any clique inside order[:i + 1].
        order = []
        colours = []
        colour = 0
        rest = p
        while rest:
            colour += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                colours.append(colour)
                rest ^= lsb
                # Same colour class = clique in G: keep only neighbours
                # of v in G (non-neighbours in the complement, v excluded).
                avail &= adj[v]
        return order, colours

    def expand(size, p):
        nonlocal best
        order, colours = colour_sort(p)
        for i in range(len(order) - 1, -1, -1):
            if size + colours[i] <= best:
                return
            v = order[i]
            new_p = p & cadj[v]
            if new_p:
                expand(size + 1, new_p)
            elif size + 1 > best:
                best = size + 1
            p ^= 1 << v

    expand(0, full)
    return best


def solve_one(adj, n):
    """Minimum vertex cover size of one graph, component by component.

    Splitting first matters: the complement-clique kernel is excellent on a
    connected medium/dense component but catastrophic on a disjoint union
    (its colouring bound cannot see that alpha adds over components),
    while the branch-and-reduce kernel loves leaves and sparse parts.
    """
    alive = 0
    for v in range(n):
        if adj[v]:
            alive |= 1 << v
    cover = 0
    while alive:
        lsb = alive & -alive
        comp = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & alive & ~comp
            comp |= frontier
        alive ^= comp
        verts = []
        c = comp
        deg_sum = 0
        min_deg = n
        while c:
            b = c & -c
            v = b.bit_length() - 1
            verts.append(v)
            deg = adj[v].bit_count()
            deg_sum += deg
            if deg < min_deg:
                min_deg = deg
            c ^= b
        k = len(verts)
        if k == 2:
            cover += 1
            continue
        if deg_sum == k * (k - 1):
            cover += k - 1
            continue
        # Kernel choice, tuned on N=40 suites: complement clique wins on
        # medium/dense components and on leaf-free sparse ones (regular
        # graphs); branch-and-reduce wins where leaves/paths abound
        # (trees, sparse random, bipartite with low average degree).
        if deg_sum >= 5 * k or (min_deg >= 3 and deg_sum >= 3 * k):
            # Relabel by ascending degree: the clique kernel's greedy
            # colouring then starts from the highest complement-degree
            # vertices, which tightens its bound.
            verts.sort(key=lambda v: adj[v].bit_count())
            pos = [-1] * n
            for i, v in enumerate(verts):
                pos[v] = i
            sub = [0] * k
            for i, v in enumerate(verts):
                m = adj[v]
                sm = 0
                while m:
                    b = m & -m
                    sm |= 1 << pos[b.bit_length() - 1]
                    m ^= b
                sub[i] = sm
            alpha = alpha_clique(sub, k)
        else:
            alpha = alpha_mis(adj, comp)
        cover += k - alpha
    return cover


BIT = tuple(1 << i for i in range(40))


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    idx = 1
    out = []
    for _ in range(nums[0]):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        chunk = nums[idx:idx + 2 * m]
        idx += 2 * m
        for u, v in zip(chunk[::2], chunk[1::2]):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        out.append(solve_one(adj, n))
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        answers = solve_batch(data)
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
        try:
            os.makedirs(out_dir, exist_ok=True)
        except OSError:
            pass
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        with open(out_path, "w") as fh:
            fh.write("\n".join(map(str, answers)) + "\n")
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            answers = solve_batch(data)
            sys.stdout.write("\n".join(map(str, answers)) + "\n")


if __name__ == "__main__":
    main()
