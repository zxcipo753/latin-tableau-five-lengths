"""Physical permutation and type checks for the outer frame and rectangle projection."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product

from five_price_probe import canonical_weight
from staircase_subdivisions import band_certificates, price_rays, transpose
from verify_rectangle_filter import new_prices


def boards(n):
    for lengths in combinations_with_replacement(range(n + 1), n):
        board = tuple(x for x in reversed(lengths) if x)
        if board:
            yield board


def tail(board, rows, cols):
    return tuple(length - cols for length in board[rows:] if length > cols)


def matching_number(board):
    return min(i + length for i, length in enumerate((*board, 0)))


@lru_cache(maxsize=None)
def union_profile(board):
    if not board:
        return (0,)
    cuts = [(r + c, sum(max(0, width - c) for width in board[r:]))
            for r in range(len(board) + 1) for c in range(board[0] + 1)]
    return tuple(min(k * cost + rest for cost, rest in cuts)
                 for k in range(max(len(board), board[0]) + 1))


def admissible(profile, parts):
    total = 0
    for j, size in enumerate(parts, 1):
        total += size
        if total > profile[min(j, len(profile) - 1)]:
            return False
    return total == profile[-1]


def partitions(total, bound):
    if not total:
        yield ()
    for first in range(min(total, bound), 0, -1):
        for rest in partitions(total - first, first):
            yield (first, *rest)


def check_padding(counts):
    for d in boards(4):
        profile = union_profile(d)
        valid = [p for p in partitions(sum(d), matching_number(d)) if admissible(profile, p)]
        for r, c in product(range(len(d) + 1), range(d[0] + 1)):
            t = tail(d, r, c)
            frame = sum(d) - sum(t)
            for p in valid:
                pad = sum(min(q, r + c) for q in p) - frame
                residual = tuple(q - r - c for q in p if q > r + c)
                assert pad >= 0 and admissible(union_profile(t), residual + (1,) * pad)
                counts['padded types'] += 1


def bits(entries):
    return sum(1 << i for i in entries)


def prefix_mask(k):
    return (1 << k) - 1


def check_rect(d, q, perms, b, t, counts):
    B, L = min(b, q), min(t, q)
    covers = [(i, j, i + j - q) for i in range(q + 1) for j in range(q + 1)
              if i == q or min(d[i], q) <= j]
    row_ok = [m for m in range(1 << B)
              if all((m & prefix_mask(i)).bit_count() <= cap for i, j, cap in covers if j >= L)]
    col_ok = [m for m in range(1 << L)
              if all((m & prefix_mask(j)).bit_count() <= cap for i, j, cap in covers if i >= B)]
    # Materialize *every* partial assignment visible in some physical permutation.
    actual = {}
    full_hits = []
    def pack(pairs):
        return bits(i * q + j for i, j in pairs)
    for perm in perms:
        hits = tuple((i, j) for i, j in enumerate(perm) if i < b and j < t)
        full_hits.append(hits)
        for k in range(len(hits) + 1):
            for sub in combinations(hits, k):
                actual.setdefault(pack(sub), set()).add(len(hits))
    K = max(map(len, full_hits))
    k0 = max(0, B + L - q)
    generated = set()
    for x in row_ok:
        for y in col_ok:
            k = x.bit_count()
            if k != y.bit_count():
                continue
            rows = [i for i in range(B) if x & (1 << i)]
            cols = [j for j in range(L) if y & (1 << j)]
            for perm in permutations(cols):
                key = pack(zip(rows, perm))
                generated.add(key)
                assert key in actual
                if k >= k0:
                    assert k in actual[key]
                counts['specified bijections'] += 1
    assert generated == set(actual)
    # Lexicographic minimum list of indices implements the increasing greedy basis.
    def earliest(masks, size):
        return min(tuple(i for i in range(size) if m & (1 << i))
                   for m in masks if m.bit_count() == K)
    rows, cols = earliest(row_ok, B), earliest(col_ok, L)
    def weight(i, j):
        return (b + 1 - i) * (t + 2 - j) + max(0, b + t - 2 * i - j)
    direct = max(sum(weight(i, j) for i, j in hits) for hits in full_hits)
    assignment = max(sum(weight(i, j) for i, j in zip(rows, perm)) for perm in permutations(cols))
    assert assignment == direct
    counts['weighted rectangle optima'] += 1
    def Kxy(x, y):
        if not x or not y:
            return 0
        return min(q, x, y, x + y + matching_number(tail(d, x, y)) - q)
    for a, s in product(range(b + 1), range(t + 1)):
        min_band = min(sum(i >= a and j >= s for i, j in hits) for hits in full_hits)
        max_elbow = max(sum(i < a or j < s for i, j in hits) for hits in full_hits)
        joint = Kxy(a, t) + Kxy(b, s)
        assert min_band == max(0, k0 - joint) and max_elbow == min(K, joint)
        counts['band and elbow pairs'] += 1


def check_permutations(counts):
    for d in boards(5):
        H, W = len(d), d[0]
        for q in range(1, matching_number(d) + 1):
            perms = [p for p in permutations(range(q)) if all(j < d[i] for i, j in enumerate(p))]
            permitted = set(perms)
            for r, c in product(range(H + 1), range(W + 1)):
                size = max(0, q - r - c)
                if not size:
                    antidiagonal = tuple(reversed(range(q)))
                    assert antidiagonal in permitted and all(i < r or j < c for i, j in enumerate(antidiagonal))
                    counts['frame attachments'] += 1
                    continue
                for inner in permutations(range(size)):
                    if not all(c + j < d[r + i] for i, j in enumerate(inner)):
                        continue
                    glued = tuple(q - 1 - i if i < r or i >= q - c else c + inner[i-r]
                                  for i in range(q))
                    assert glued in permitted
                    counts['frame attachments'] += 1
            perm_masks = [bits(i * q + j for i, j in enumerate(p)) for p in perms]
            cells = prefix_mask(q * q)
            rect_maxima = {}
            for b in range(H + 1):
                for s in range(W + 1):
                    cross1 = bits(i * q + j for i in range(q) for j in range(q) if i < b or j < s)
                    for a in range(b + 1):
                        for t in range(s, W + 1):
                            cross2 = bits(i * q + j for i in range(q) for j in range(q)
                                          if i < a or j < t)
                            mask = cross1 & cross2 & cells
                            if mask not in rect_maxima:
                                rect_maxima[mask] = max((mask & m).bit_count() for m in perm_masks)
                            x, y = sorted((b + s, a + t))
                            assert rect_maxima[mask] == min(q, x) + min(q, y + matching_number(tail(d, b, t))) - q
                            counts['two-cross optima'] += 1
            for b in range(1, H + 1):
                for t in range(1, d[b - 1] + 1):
                    check_rect(d, q, perms, b, t, counts)


def register():
    r = 5
    rays = price_rays(r)[2]
    prior = (set(band_certificates(r)) | set(new_prices(r)) |
             {d for d in rays if min(d) >= 0 or max(d) <= 0})
    old = rays - prior
    frame = set()
    for d in old:
        u = canonical_weight(r, d)
        maximum = max(u.values())
        if all(u[0, j] == maximum for j in range(r)) or all(u[i, 0] == maximum for i in range(r)):
            frame.add(d)
    def classes(values):
        return {min(d, transpose(r, d)) for d in values}
    assert (len(old), len(classes(old))) == (99, 59)
    assert len(frame) == 9 and len(classes(frame)) == 5
    assert (len(old - frame), len(classes(old - frame))) == (90, 54)
    arms = set()
    for d in old - frame:
        u = canonical_weight(r, d)
        for b, t in product(range(2, r + 1), repeat=2):
            if not r <= b + t <= r + 1:
                continue
            if all(value == int((i == 0 and j < t) or (i < b and j == 0))
                   for (i,j), value in u.items()):
                arms.add(d)
    assert classes(arms) == {(-1, 0, 1, 0, 0, 1), (-1, 0, 1, 1, 0, 0)}
    remaining = old - frame - arms
    assert len(arms) == 3 and (len(remaining), len(classes(remaining))) == (87, 52)
    binary = {d for d in remaining if max(canonical_weight(r, d).values()) == 1}
    assert binary == {(0, -1, 1, -1, 1, 1)}
    print('New frame directions up to transpose:', sorted(classes(frame)))
    print('New L directions up to transpose:', sorted(classes(arms)))
    print('Totals:', len(rays) - len(remaining), 'proved,', len(remaining),
          'directed tests left in', len(classes(remaining)), 'classes. Binary:', sorted(binary))
    return remaining


if __name__ == '__main__':
    counts = Counter()
    register()
    check_padding(counts)
    check_permutations(counts)
    print('Exact physical checks:', dict(counts))
