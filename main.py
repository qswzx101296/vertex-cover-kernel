"""Exact minimum vertex cover for small graphs (N <= 40).

Minimum vertex cover = N - maximum independent set (MIS).

Two exact engines, chosen by density:
  * Sparse graphs: bitmask branch-and-bound for MIS with kernelization
    (isolated-vertex and leaf reductions), connected-component splitting,
    branching on a maximum-degree vertex, and memoization on the mask.
  * Dense graphs: maximum clique on the complement graph (Tomita-style
    branch-and-bound with a greedy coloring bound), which is the same
    problem because a clique in the complement is an independent set in
    the original graph.

Input : the only file in /input/<id>.in   (MAKEFUN_INPUT_DIR overrides)
Output: /output/<id>.out                 (MAKEFUN_OUTPUT_DIR overrides)
Format: T, then per graph "N M" followed by M lines "u v".
Output: one exact minimum vertex-cover size per line.
"""

import os
import sys

sys.setrecursionlimit(10000)


# --------------------------------------------------------------------------
# Sparse engine: exact MIS size by branch-and-bound on a vertex mask.
# adj[v] is the neighbour bitmask of v (no self bit).
# --------------------------------------------------------------------------

def mis_sparse(adj, n):
    memo = {}

    def solve(mask):
        # Kernelization loop: isolated vertices and leaves are decided
        # for free.  An isolated vertex is always taken; for a leaf v
        # with neighbour u some maximum independent set contains v, so
        # take v and drop both v and u.
        taken = 0
        while mask:
            m = mask
            reduced = False
            while m:
                bit = m & -m
                v = bit.bit_length() - 1
                m ^= bit
                nbrs = adj[v] & mask
                if not nbrs:                      # isolated
                    taken += 1
                    mask ^= bit
                    reduced = True
                elif nbrs & (nbrs - 1) == 0:     # leaf
                    taken += 1
                    mask &= ~(bit | nbrs)
                    reduced = True
                    break                         # degrees changed; rescan
            if not reduced:
                break
        if not mask:
            return taken

        hit = memo.get(mask)
        if hit is not None:
            return taken + hit

        # Split into connected components; solve each separately.
        seed = mask & -mask
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                bit = f & -f
                f ^= bit
                nxt |= adj[bit.bit_length() - 1]
            frontier = nxt & mask & ~comp
            comp |= frontier
        if comp != mask:
            total = solve(comp) + solve(mask & ~comp)
            memo[mask] = total
            return taken + total

        # Branch on a maximum-degree vertex v:
        #   take v  -> 1 + solve(mask without v and its neighbours)
        #   skip v  -> solve(mask without v)
        best_v = -1
        best_deg = -1
        m = mask
        while m:
            bit = m & -m
            v = bit.bit_length() - 1
            m ^= bit
            deg = (adj[v] & mask).bit_count()
            if deg > best_deg:
                best_deg = deg
                best_v = v
        bit = 1 << best_v
        with_v = 1 + solve(mask & ~(bit | adj[best_v]))
        without_v = solve(mask & ~bit)
        total = with_v if with_v >= without_v else without_v
        memo[mask] = total
        return taken + total

    return solve((1 << n) - 1)


# --------------------------------------------------------------------------
# Dense engine: maximum clique on the complement graph.
# cadj[v] is the complement neighbour bitmask of v (within all vertices).
# Tomita branch-and-bound: greedy coloring gives an upper bound per vertex.
# --------------------------------------------------------------------------

def max_clique(cadj_in, n):
    # Renumber vertices by complement degree, descending.  The coloring
    # below always takes the lowest set bit first, so high-degree
    # vertices get colored first and the bound comes out tighter.
    order0 = sorted(range(n), key=lambda v: -cadj_in[v].bit_count())
    pos = [0] * n
    for new, old in enumerate(order0):
        pos[old] = new
    cadj = [0] * n
    for new, old in enumerate(order0):
        mask = cadj_in[old]
        new_mask = 0
        while mask:
            bit = mask & -mask
            mask ^= bit
            new_mask |= 1 << pos[bit.bit_length() - 1]
        cadj[new] = new_mask

    # Greedy lower bound: grow a clique from each of the highest-degree
    # start vertices, always extending with a maximum-degree candidate.
    # A strong incumbent is what makes the coloring bound prune.
    best = 0
    full = (1 << n) - 1
    for start in range(min(n, 16)):
        cand = cadj[start]
        size = 1
        while cand:
            pick = -1
            pick_deg = -1
            c = cand
            while c:
                bit = c & -c
                v = bit.bit_length() - 1
                c ^= bit
                deg = (cadj[v] & cand).bit_count()
                if deg > pick_deg:
                    pick_deg = deg
                    pick = v
            size += 1
            cand &= cadj[pick]
        if size > best:
            best = size
            if best == n:
                return best

    def expand(depth, cand):
        nonlocal best
        # Greedy coloring of cand: order[] lists vertices grouped by
        # color class, colors[i] is the color number of order[i].
        order = []
        colors = []
        append_v = order.append
        append_c = colors.append
        rest = cand
        color = 0
        while rest:
            color += 1
            avail = rest
            while avail:
                bit = avail & -avail
                v = bit.bit_length() - 1
                append_v(v)
                append_c(color)
                rest ^= bit
                avail &= ~bit
                avail &= ~cadj[v]     # same color => non-adjacent here
        # Visit in reverse color order; prune when the coloring bound
        # cannot beat the incumbent.
        for i in range(len(order) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = order[i]
            new_cand = cand & cadj[v]
            if new_cand:
                expand(depth + 1, new_cand)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~(1 << v)

    expand(0, full)
    return best


def min_vertex_cover(n, adj):
    if n == 0:
        return 0
    degree_sum = 0
    for v in range(n):
        degree_sum += adj[v].bit_count()
    # Very sparse: MIS branch-and-bound with leaf kernelization wins.
    # Anything denser: maximum clique on the complement, whose coloring
    # bound prunes far better once the average degree passes ~3.5.
    if 2 * degree_sum <= 7 * n:
        alpha = mis_sparse(adj, n)
    else:
        full = (1 << n) - 1
        cadj = [full & ~adj[v] & ~(1 << v) for v in range(n)]
        alpha = max_clique(cadj, n)
    return n - alpha


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(os.listdir(in_dir))
    name = names[0]
    for cand in names:
        if cand.endswith(".in"):
            name = cand
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = iter(map(int, data.split()))
    t = next(nums, 0)
    out_lines = []
    for _ in range(t):
        n = next(nums)
        m = next(nums)
        adj = [0] * n
        forced = 0          # vertices with a self-loop must be in the cover
        forced_mask = 0
        for _ in range(m):
            u = next(nums)
            v = next(nums)
            if u == v:
                forced_mask |= 1 << u
            else:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        if forced_mask:
            # Remove forced vertices (and their incident edges); the rest
            # of the graph still needs its own minimum cover.
            keep = [v for v in range(n) if not (forced_mask >> v) & 1]
            remap = {old: new for new, old in enumerate(keep)}
            sub_adj = [0] * len(keep)
            for old in keep:
                mask = adj[old] & ~forced_mask
                new_mask = 0
                while mask:
                    bit = mask & -mask
                    mask ^= bit
                    new_mask |= 1 << remap[bit.bit_length() - 1]
                sub_adj[remap[old]] = new_mask
            forced = forced_mask.bit_count()
            answer = forced + min_vertex_cover(len(keep), sub_adj)
        else:
            answer = min_vertex_cover(n, adj)
        out_lines.append(str(answer))
    stem = name[:-3] if name.endswith(".in") else name
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
        fh.write("\n".join(out_lines))
        if out_lines:
            fh.write("\n")


if __name__ == "__main__":
    main()
