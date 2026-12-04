"""Compare the rectangle reduction, ring quotas and level-set obstruction with permutations."""
from collections import Counter
from itertools import combinations_with_replacement, permutations

from staircase_subdivisions import band_certificates, coordinates, price_penalties, price_rays, transpose


def new_prices(r):
    """Require the physical weight to have the exact minimal boundary charges."""
    result = {}
    free = coordinates(r)
    def register(weight, name):
        d = tuple(weight(i,j)-weight(i+1,j)-weight(i,j+1)+weight(i+1,j+1) for i,j in free)
        rows = tuple(weight(i,r-i)-weight(i+1,r-i) for i in range(1,r))
        cols = tuple(weight(r-j,j)-weight(r-j,j+1) for j in range(1,r))
        if rows+cols == price_penalties(d,r):
            result.setdefault(d,set()).add(name)
    for b in range(2,r+1):
        for t in range(2,r+2-b):
            register(lambda i,j:int((i <= b-1 and j <= t) or (i <= b and j <= t-1)),
                     'uniform-center L')
            for a in range(1,b):
                for s in range(1,t):
                    register(lambda i,j:int(i <= b and j <= t)+int(i <= a or j <= s),
                             'rectangle and cross')
    return result


def check_filters():
    counts = Counter()
    for inc in combinations_with_replacement(range(6),5):
        d = tuple(n for n in reversed(inc) if n)
        if not d:
            continue
        for q in range(1,min(len(d),d[0])+1):
            permitted = [perm for perm in permutations(range(q))
                         if all(j < d[i] for i,j in enumerate(perm))]
            if not permitted:
                break
            for b in range(1,len(d)+1):
                for t in range(1,d[b-1]+1):
                    tail = [max(0,n-t) for n in d[b:]]
                    z = min(i+n for i,n in enumerate([*tail,0]))
                    mb,mt = min(q,b),min(q,t)
                    k = min(mb,mt,b+t+z-q)
                    # Reversed row thresholds give all southeast filters in the rectangle.
                    for inc_hole in combinations_with_replacement(range(mt+1),mb):
                        hole = tuple(reversed(inc_hole))
                        target = max(sum(i<mb and j<mt and j>=hole[i] for i,j in enumerate(p))
                                     for p in permitted)
                        cover = min(mb-i+mt-hole[i-1] if i else mb
                                    for i in range(mb+1))
                        assert target == min(k,cover)
                        counts['all southeast filters'] += 1
                    for a in range(b):
                        for s in range(t):
                            def value(p):
                                return sum(int(i<b and j<t)+int(i<a or j<s)
                                           for i,j in enumerate(p))
                            x,y,v = sorted((b,t,a+s))
                            assert q+max(map(value,permitted)) == sum(min(q,i) for i in (x,y,v+z))
                            counts['rectangular rings'] += 1
                    # A genuinely multivalued increasing cost with nonconstant second differences.
                    def cost(i,j):
                        return (i+1)*(j+1)+(i+2*j)**2//3
                    direct = max(sum(cost(i,j) for i,j in enumerate(p) if i<b and j<t)
                                 for p in permitted)
                    window = max(sum(cost(mb-k+i, mt-k+j) for i,j in enumerate(p))
                                 for p in permutations(range(k)))
                    assert direct == window
                    counts['weighted assignment windows'] += 1
    return counts


def main():
    print('Physical permutation comparisons:', dict(check_filters()))
    w = ((2,2,1),(2,1,0),(1,0,0))
    pairs = {tuple(sum(w[i][j]>=t for i,j in enumerate(p)) for t in (1,2))
             for p in permutations(range(3))}
    assert pairs == {(1,1),(2,1),(2,2),(3,0)}
    print('Two levels on the size-three matching:', sorted(pairs))
    r=5
    rays=price_rays(r)[2]
    old=band_certificates(r)
    prior={d for d in rays if d in old or min(d)>=0 or max(d)<=0}
    additional={d:tags for d,tags in new_prices(r).items() if d in rays-prior}
    remaining = rays-prior-set(additional)
    classes={min(d,transpose(r,d)) for d in remaining}
    assert set(additional)=={(-1,1,0,1,0,0),(-1,0,0,0,1,0)}
    assert len(remaining)==99 and len(classes)==59
    print('Additional directed prices:', sorted((d,sorted(tags)) for d,tags in additional.items()))
    print('Five groups:', len(prior)+len(additional),'covered,',len(remaining),
          'left in',len(classes),'transpose classes')


if __name__ == '__main__':
    main()
