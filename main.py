#!/usr/bin/env python3
"""Sokoban Blitz: fewest-push solver (make.fun entry).

Reads a batch from stdin: first line T, then per level a line "R C"
followed by R lines of C chars ('#' wall, '.' floor, 'G' goal, 'B' box,
'P' player, '*' box on goal, '+' player on goal). Writes one integer
per line: the exact minimum number of box pushes to place every box
onto a goal, or -1 if unsolvable.

Method: A* over push space (state = box bitmask + player cell) with the
admissible Hungarian-assignment heuristic (min-cost matching of boxes to
goals on min push distances; one push moves one box one cell, so the
matching cost can drop by at most 1 per push), plus exact deadlock
pruning: static dead squares via reverse push-BFS from the goals,
recursive freeze deadlocks, and dynamic 2x2 box/wall blocks with no
goal. Standard library only; pure CPU work, no sleeping.
"""

import sys
from collections import deque
from heapq import heappush, heappop

INF = 1 << 30
DIRS = ((-1, 0), (1, 0), (0, -1), (0, 1))


def solve_one(R, C, rows):
    N = R * C
    ALL = (1 << N) - 1
    walls = 0
    goals_mask = 0
    boxes_mask = 0
    player = -1
    for r in range(R):
        row = rows[r]
        base = r * C
        for c in range(C):
            ch = row[c]
            i = base + c
            if ch == '#':
                walls |= 1 << i
            elif ch == 'G':
                goals_mask |= 1 << i
            elif ch == 'B':
                boxes_mask |= 1 << i
            elif ch == 'P':
                player = i
            elif ch == '*':
                goals_mask |= 1 << i
                boxes_mask |= 1 << i
            elif ch == '+':
                goals_mask |= 1 << i
                player = i

    n_boxes = bin(boxes_mask).count('1')
    n_goals = bin(goals_mask).count('1')
    if n_boxes > n_goals:
        return -1
    if boxes_mask & ~goals_mask == 0:
        return 0

    # Column masks for bit-parallel flood fill.
    not_first_col = 0
    not_last_col = 0
    for i in range(N):
        if i % C != 0:
            not_first_col |= 1 << i
        if i % C != C - 1:
            not_last_col |= 1 << i

    # Per-goal min distances (plain BFS ignoring boxes) for the
    # Hungarian heuristic, and min distance to any goal.
    goal_cells = []
    m = goals_mask
    while m:
        lb = m & -m
        m ^= lb
        goal_cells.append(lb.bit_length() - 1)
    dist_to_goal = []  # dist_to_goal[g][cell]
    for g in goal_cells:
        d = [INF] * N
        d[g] = 0
        dq = deque((g,))
        while dq:
            i = dq.popleft()
            nd = d[i] + 1
            r, c = divmod(i, C)
            if r > 0:
                j = i - C
                if not (walls >> j) & 1 and d[j] == INF:
                    d[j] = nd
                    dq.append(j)
            if r < R - 1:
                j = i + C
                if not (walls >> j) & 1 and d[j] == INF:
                    d[j] = nd
                    dq.append(j)
            if c > 0:
                j = i - 1
                if not (walls >> j) & 1 and d[j] == INF:
                    d[j] = nd
                    dq.append(j)
            if c < C - 1:
                j = i + 1
                if not (walls >> j) & 1 and d[j] == INF:
                    d[j] = nd
                    dq.append(j)
        dist_to_goal.append(d)

    # Static dead squares: reverse push-BFS from the goals. A box at x
    # can have come from y = x - d only if the player could stand at
    # y + d to push it, i.e. y + d is not a wall. Cells outside this
    # live set can never hold a box that reaches a goal (covers corner
    # and wall-line deadlocks, which plain distance BFS misses).
    live = goals_mask
    dq = deque(goal_cells)
    while dq:
        x = dq.popleft()
        r, c = divmod(x, C)
        for dr, dc in DIRS:
            yr, yc = r + dr, c + dc
            if not (0 <= yr < R and 0 <= yc < C):
                continue
            y = yr * C + yc
            if (walls >> y) & 1 or (live >> y) & 1:
                continue
            pr, pc = r + 2 * dr, c + 2 * dc
            if not (0 <= pr < R and 0 <= pc < C):
                continue
            if (walls >> (pr * C + pc)) & 1:
                continue
            live |= 1 << y
            dq.append(y)
    if boxes_mask & ~live:
        return -1

    def hungarian(mask):
        """Min-cost matching of the boxes in mask to distinct goals.

        Returns INF when no finite matching exists (then the state is
        dead: some boxes share too few reachable goals). Cost is in
        pushes; admissible because one push moves one box one cell.
        """
        bx = []
        mm = mask
        while mm:
            lb = mm & -mm
            mm ^= lb
            bx.append(lb.bit_length() - 1)
        n = len(bx)
        # cost[i][j] = distance from box i to goal j
        cost = [[dist_to_goal[j][b] for j in range(n_goals)]
                for b in bx]
        # Hungarian (emaxx), n rows <= m cols, 1-indexed potentials.
        u = [0] * (n + 1)
        v = [0] * (n_goals + 1)
        p = [0] * (n_goals + 1)
        way = [0] * (n_goals + 1)
        for i in range(1, n + 1):
            p[0] = i
            j0 = 0
            minv = [INF] * (n_goals + 1)
            used = [False] * (n_goals + 1)
            while True:
                used[j0] = True
                i0 = p[j0]
                delta = INF
                j1 = 0
                ci = cost[i0 - 1]
                ui0 = u[i0]
                for j in range(1, n_goals + 1):
                    if not used[j]:
                        cur = ci[j - 1] - ui0 - v[j]
                        if cur < minv[j]:
                            minv[j] = cur
                            way[j] = j0
                        if minv[j] < delta:
                            delta = minv[j]
                            j1 = j
                if delta >= INF // 2:
                    return INF
                for j in range(n_goals + 1):
                    if used[j]:
                        u[p[j]] += delta
                        v[j] -= delta
                    else:
                        minv[j] -= delta
                j0 = j1
                if p[j0] == 0:
                    break
            while j0:
                j1 = way[j0]
                p[j0] = p[j1]
                j0 = j1
        return -v[0]

    def frozen_dead(mask):
        """True if some box not on a goal is frozen: it cannot be pushed
        in any direction, treating walls and already-frozen boxes as
        blockers (fixpoint; sound because frozen boxes never move)."""
        frozen = 0
        while True:
            grew = False
            m = mask
            while m:
                lb = m & -m
                m ^= lb
                b = lb.bit_length() - 1
                if (goals_mask >> b) & 1 or (frozen >> b) & 1:
                    continue
                r, c = divmod(b, C)
                block = walls | frozen
                left = c == 0 or (block >> (b - 1)) & 1
                right = c == C - 1 or (block >> (b + 1)) & 1
                up = r == 0 or (block >> (b - C)) & 1
                down = r == R - 1 or (block >> (b + C)) & 1
                if left and right and up and down:
                    frozen |= lb
                    grew = True
            if not grew:
                return False
            # A box became frozen; repeat so its neighbours may follow.
            # Deadness is decided by the final fixpoint: re-scan.
            m = mask & ~goals_mask
            dead = False
            while m:
                lb = m & -m
                m ^= lb
                if (frozen >> (lb.bit_length() - 1)) & 1:
                    dead = True
                    break
            if dead:
                return True

    def dead_2x2(mask, moved):
        """True if the box just moved to `moved` forms a dead 2x2 block
        (all four cells walls/boxes, no goal)."""
        r, c = divmod(moved, C)
        occ = walls | mask
        for tr in (r - 1, r):
            if tr < 0 or tr >= R - 1:
                continue
            for tc in (c - 1, c):
                if tc < 0 or tc >= C - 1:
                    continue
                base = tr * C + tc
                cells = (base, base + 1, base + C, base + C + 1)
                if any((goals_mask >> i) & 1 for i in cells):
                    continue
                if all((occ >> i) & 1 for i in cells):
                    if any((mask >> i) & 1 for i in cells):
                        return True
        return False

    def flood(start, mask):
        """Bit-parallel flood fill of the player's reachable cells."""
        free = ALL & ~walls & ~mask
        reach = 1 << start
        while True:
            nxt = reach
            nxt |= (reach << 1) & not_first_col & free
            nxt |= (reach >> 1) & not_last_col & free
            nxt |= (reach << C) & free
            nxt |= (reach >> C) & free
            if nxt == reach:
                return reach
            reach = nxt

    def canon_player(cell, mask):
        """Canonical player cell: the lowest cell of the player's
        reachable region. States with the same boxes and the player
        anywhere in the same region are equivalent (flooding from any
        cell of the region yields the same region), so keying on this
        merges them and cuts the state space."""
        reach = flood(cell, mask)
        return (reach & -reach).bit_length() - 1

    # A* over pushes. Heuristic cached per box layout (it does not
    # depend on the player position).
    h_cache = {}

    def heuristic(mask):
        h = h_cache.get(mask)
        if h is None:
            h = hungarian(mask)
            h_cache[mask] = h
        return h

    h0 = heuristic(boxes_mask)
    if h0 >= INF:
        return -1
    player = canon_player(player, boxes_mask)
    heap = [(h0, 0, boxes_mask, player)]
    best = {(boxes_mask, player): 0}

    while heap:
        f, g, mask, p = heappop(heap)
        if best.get((mask, p), INF) != g:
            continue
        if mask & ~goals_mask == 0:
            return g

        reach = flood(p, mask)
        ng = g + 1
        occ = walls | mask
        m = mask
        while m:
            lb = m & -m
            m ^= lb
            b = lb.bit_length() - 1
            r, c = divmod(b, C)
            for dr, dc in DIRS:
                br, bc = r - dr, c - dc
                tr, tc = r + dr, c + dc
                if not (0 <= br < R and 0 <= bc < C):
                    continue
                if not (0 <= tr < R and 0 <= tc < C):
                    continue
                behind = br * C + bc
                target = tr * C + tc
                if (occ >> target) & 1:
                    continue
                if not (reach >> behind) & 1:
                    continue
                if not (live >> target) & 1:
                    continue
                new_mask = mask ^ lb ^ (1 << target)
                if dead_2x2(new_mask, target):
                    continue
                if frozen_dead(new_mask):
                    continue
                cp = canon_player(b, new_mask)
                key = (new_mask, cp)
                if best.get(key, INF) <= ng:
                    continue
                h = heuristic(new_mask)
                if h >= INF:
                    continue
                best[key] = ng
                heappush(heap, (ng + h, ng, new_mask, cp))

    return -1


def main():
    data = sys.stdin.buffer.read().decode().split()
    if not data:
        return
    it = iter(data)
    t = int(next(it))
    out = []
    for _ in range(t):
        r = int(next(it))
        c = int(next(it))
        rows = [next(it) for _ in range(r)]
        out.append(str(solve_one(r, c, rows)))
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))


if __name__ == "__main__":
    main()
