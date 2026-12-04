"""Common support fans from matchings on group subgraphs, using exact arithmetic.

All matrix entries and all price coordinates are integers. Array products
use small bounded integers for r <= 5. Ranks are computed with Python integers.
"""
from collections import Counter
from functools import reduce
from itertools import combinations, permutations
from math import gcd

import numpy as np

from staircase_prices import arrangement, coordinates, price_penalties


def integer_rank(vectors):
    pivots = {}
    for row in vectors:
        row = list(row)
        for index, pivot in sorted(pivots.items()):
            if row[index]:
                a,b = pivot[index],row[index]
                row = [a*x-b*y for x,y in zip(row,pivot)]
                divisor = reduce(gcd,row)
                if divisor:
                    row = [x//divisor for x in row]
        if any(row):
            first = next(j for j,v in enumerate(row) if v)
            pivots[first] = row
    return len(pivots)


def matching_polytopes(r, free):
    for k in range(2,r+1):
        for rows in combinations(range(1,r+1),k):
            for cols in combinations(range(1,r+1),k):
                points = []
                for targets in permutations(cols):
                    if all(i+j <= r+1 for i,j in zip(rows,targets)):
                        points.append(tuple(sum(i<=a and j<=b for i,j in zip(rows,targets))
                                            for a,b in free))
                if len(points) > 1:
                    yield points


def price_rays(r):
    _, lines = arrangement(r)
    directions = np.concatenate((lines,-lines))
    free = coordinates(r)
    equalities = [[] for d in directions]
    n_polytopes = 0
    for points in matching_polytopes(r,free):
        n_polytopes += 1
        values = directions @ np.array(points,dtype=np.int64).T
        optimal = values == values.max(axis=1)[:,None]
        for i,j in combinations(range(len(points)),2):
            difference = tuple(a-b for a,b in zip(points[i],points[j]))
            for idx in np.flatnonzero(optimal[:,i] & optimal[:,j]):
                equalities[idx].append(difference)
    ranks = [integer_rank(rows) for rows in equalities]
    assert max(ranks) == len(free)-1
    rays = directions[np.array(ranks) == len(free)-1]
    return n_polytopes, Counter(ranks), {tuple(map(int,d)) for d in rays}


def band_certificates(r):
    free = coordinates(r)
    result = {}

    def register(u, tag):
        d = tuple(u(i,j)-u(i+1,j)-u(i,j+1)+u(i+1,j+1) for i,j in free)
        vertical = [u(i,r-i)-u(i+1,r-i) for i in range(1,r)]
        horizontal = [u(r-j,j)-u(r-j,j+1) for j in range(1,r)]
        if tuple((*vertical,*horizontal)) == price_penalties(d,r):
            result.setdefault(d,[]).append(tag)

    for a in range(r):
        for b in range(a+1,r+1):
            for s in range(r):
                for t in range(s+1,r+2-b):
                    def band(i,j):
                        return int(a < i <= b and s < j <= t)
                    register(lambda i,j:band(i,j)+int(i<=a)+int(j<=s),
                             ('positive',a,b,s,t))
                    if b == a+1 and t == s+1:
                        register(lambda i,j:-band(i,j)+int(i<=b)+int(j<=t),
                                 ('negative',a,b,s,t))
    return result


def transpose(r,d):
    by_cell = dict(zip(coordinates(r),d))
    return tuple(by_cell[j,i] for i,j in coordinates(r))


def main():
    for r, expected in [(4,(8,12,12,0)),(5,(43,136,35,61))]:
        n, ranks, rays = price_rays(r)
        known = band_certificates(r)
        settled = {d for d in rays if d in known or min(d)>=0 or max(d)<=0}
        remaining = rays-settled
        reps = {min(d,transpose(r,d)) for d in remaining}
        assert {transpose(r,d) for d in rays} == rays
        assert (n,len(rays),len(settled),len(reps)) == expected
        print(f'r={r}: {n} matching polytopes, {len(rays)} directed rays, '
              f'{len(settled)} proved by bands and one-sign tests, '
              f'{len(remaining)} beyond those two families ({len(reps)} up to transposition)')
        print('tie ranks:',dict(sorted(ranks.items())))


if __name__ == '__main__':
    main()
