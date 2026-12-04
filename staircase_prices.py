"""Exact price hyperplanes and rays for the triangular block diagrams.

The NumPy part only uses small signed integers. It enumerates exterior
products for r up to five and identifies each nonzero vector modulo scaling.
"""
import argparse
from collections import Counter, defaultdict
from itertools import combinations, permutations, accumulate


def coordinates(r):
    return tuple((i, j) for i in range(1, r) for j in range(1, r-i))


def diagrams(r):
    def extend(lengths, previous):
        if len(lengths) == r:
            yield lengths
            return
        bound = min(previous, r-len(lengths))
        for length in range(bound+1):
            yield from extend((*lengths, length), length)
    yield from extend((), r)


def cycles(r):
    """Signed change of each free prefix around every simple even cycle."""
    free = coordinates(r)
    result = {}

    def walk(rows, cols):
        first, last = rows[0], rows[-1]
        for col in range(1, r+2-last):
            if col in cols:
                continue
            column_path = (*cols, col)
            if len(rows) > 1 and first+col <= r+1 and column_path[0] < col:
                positive = tuple(zip(rows, column_path))
                negative = tuple(zip((*rows[1:], first), column_path))
                vector = tuple(sum(i <= a and j <= b for i,j in positive)
                               - sum(i <= a and j <= b for i,j in negative)
                               for a,b in free)
                if next(v for v in vector if v) < 0:
                    vector = tuple(-v for v in vector)
                assert vector not in result
                result[vector] = 2*len(rows)
            for row in range(first+1, r+2-col):
                if row not in rows:
                    walk((*rows, row), column_path)

    for start in range(1, r+1):
        walk((start,), ())
    return result


def arrangement(r):
    import numpy as np
    if r not in (3, 4, 5):
        raise ValueError('The bounded integer implementation supports r = 3,4,5.')
    normals = np.array(sorted(cycles(r)), dtype=np.int64)
    dimension = normals.shape[1]
    if dimension == 1:
        return [1], np.ones((1, 1), dtype=np.int64)
    coordinates = tuple(range(dimension))
    bases = normals
    counts = [len(normals)]
    for k in range(2, dimension):
        previous = {t:i for i,t in enumerate(combinations(coordinates,k-1))}
        targets = list(combinations(coordinates,k))
        representatives = set()
        for v in normals:
            columns = []
            for t in targets:
                terms = [(-1)**i*v[j]*bases[:, previous[t[:i]+t[i+1:]]]
                         for i,j in enumerate(t) if v[j]]
                col = sum(terms) if terms else np.zeros(len(bases), dtype=np.int64)
                columns.append(col)
            wedge = np.stack(columns, axis=1)
            wedge = wedge[np.any(wedge, axis=1)]
            first = wedge[np.arange(len(wedge)), np.argmax(wedge != 0, axis=1)]
            divisor = np.gcd.reduce(abs(wedge), axis=1)*np.sign(first)
            wedge //= divisor[:, None]
            representatives.update(map(tuple, wedge.tolist()))
        bases = np.array(sorted(representatives), dtype=np.int64)
        counts.append(len(bases))
    # For a codimension-one space, signed complementary minors give a normal.
    lines = bases[:, ::-1]*np.array([(-1)**j for j in range(dimension)])
    first = lines[np.arange(len(lines)), np.argmax(lines != 0, axis=1)]
    lines *= np.sign(first)[:, None]
    return counts, lines


def price_penalties(d, r):
    by_position = dict(zip(coordinates(r), d))
    def suffix_penalty(entries):
        return -min(accumulate(reversed(entries), initial=0))
    rows = [suffix_penalty([by_position[i,j] for j in range(1,r-i)])
            for i in range(1,r)]
    cols = [suffix_penalty([by_position[i,j] for i in range(1,r-j)])
            for j in range(1,r)]
    return tuple((*rows,*cols))


def check_ideal_penalties(r):
    groups = defaultdict(set)
    for z in diagrams(r):
        def u(i,j):
            return int(j <= z[i-1])
        d = tuple(u(i,j)-u(i+1,j)-u(i,j+1)+u(i+1,j+1)
                  for i,j in coordinates(r))
        rows = [u(i,r-i)-u(i+1,r-i) for i in range(1,r)]
        cols = [u(r-j,j)-u(r-j,j+1) for j in range(1,r)]
        groups[d].add(tuple((*rows,*cols)))
    for d, penalties in groups.items():
        smallest = tuple(map(min,zip(*penalties)))
        assert price_penalties(d,r) == smallest and smallest in penalties
    return len(groups)


def check_band_formulas():
    """Enumerate physical rank permutations rather than invoking a flow solver."""
    checked = opposite = 0
    for diagram in diagrams(5):
        if not diagram[0]:
            continue
        h = sum(n > 0 for n in diagram)
        w = diagram[0]
        for q in range(1, min(h,w)+1):
            matchings = [perm for perm in permutations(range(1,q+1))
                         if all(j <= diagram[i] for i,j in enumerate(perm))]
            if not matchings:
                continue
            for b in range(1,h+1):
                for t in range(1,diagram[b-1]+1):
                    tail = [max(0,n-t) for n in diagram[b:]]
                    nu = min(i+n for i,n in enumerate((*tail,0)))
                    for a in range(b):
                        for s in range(t):
                            supply = max(sum(a < i <= b and s < j <= t
                                             for i,j in enumerate(p,1)) for p in matchings)
                            clip = lambda k: min(q,k)
                            assert supply == min(clip(b)-clip(a),clip(t)-clip(s),b+t+nu-q)
                            alpha = min(a,s)
                            beta = max(a,s)+min(b-a,t-s)
                            gamma = max(b+s,a+t)+nu
                            assert clip(a)+clip(s)+supply+q == sum(map(clip,(alpha,beta,gamma)))
                            checked += 1
                            if len(set(diagram[a:b])) != 1:
                                continue
                            col_heights = [sum(row >= j for row in diagram)
                                           for j in range(s+1,t+1)]
                            if len(set(col_heights)) != 1:
                                continue
                            width, height = diagram[a], col_heights[0]
                            least = min(sum(a < i <= b and s < j <= t
                                            for i,j in enumerate(p,1)) for p in matchings)
                            value = clip(b)+clip(t)-least
                            assert value == min(clip(b)+clip(t),a+s+clip(width)+clip(height)-q)
                            alpha = min(b,t,a+s)
                            alpha_beta = min(b+t,a+s+width,a+s+height)
                            gamma = a+s+width+height-alpha_beta
                            assert q+value == clip(alpha)+clip(alpha_beta-alpha)+clip(gamma)
                            opposite += 1
    return checked, opposite


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bands', action='store_true')
    args = parser.parse_args()
    for r, expected in [(3,[1]), (4,[7,9]), (5,[39,517,2785,5675,3023])]:
        counts, lines = arrangement(r)
        assert counts == expected
        print(f'r={r}: cycle lengths {dict(sorted(Counter(cycles(r).values()).items()))}, '
              f'subspace counts {counts}, directed tests {2*len(lines)}')
    normal_counts = [check_ideal_penalties(r) for r in range(2,10)]
    assert normal_counts == [1,3,11,39,136,475,1672,5937]
    print('ideal normal counts for r=2 through 9:',normal_counts)
    if args.bands:
        print('band checks against physical permutations:', check_band_formulas())


if __name__ == '__main__':
    main()
