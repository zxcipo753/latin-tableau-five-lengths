"""Integer assignment duals for all sizes of the five-group Ferrers diagrams."""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
from math import comb, gcd
from pathlib import Path
from random import Random

from five_open_cone import slope_floor
from five_price_probe import canonical_weight, marginal_prices
from staircase_subdivisions import price_rays


def minimal_potentials(cost):
    n = len(cost)
    result = []
    for inc in combinations_with_replacement(range(cost[0][0]+1),n):
        row = inc[::-1]
        col = tuple(max(0,max(cost[i][j]-row[i] for i in range(n-j))) for j in range(n))
        least_row = tuple(max(0,max(v-col[j] for j,v in enumerate(line))) for line in cost)
        if row == least_row:
            result.append(row+col)
    assert result
    return result


def catalogue():
    r = 5
    profiles, systems, prices = {}, {}, []
    systems_by_cost = {}
    for d in sorted(price_rays(r)[2]):
        u = canonical_weight(r,d)
        g = slope_floor(r,u)
        ids = []
        for p in range(g,max(u.values())+1):
            cost = tuple(tuple(max(0,u[i,j]-p) for j in range(r-i)) for i in range(r))
            if cost not in systems_by_cost:
                choices = tuple(profiles.setdefault(v,len(profiles)) for v in minimal_potentials(cost))
                systems_by_cost[cost] = systems.setdefault(choices,len(systems))
            ids.append(systems_by_cost[cost])
        prices.append((g,tuple(u[i,j] for i in range(r) for j in range(r-i)),tuple(ids)))
    return list(profiles), list(systems), prices


def check(data):
    profiles, systems, prices = data
    rng = Random(203962)
    comparisons = 0
    for _ in range(32):
        side = tuple(rng.randint(1,22) for i in range(10))
        evaluated = [sum(x*y for x,y in zip(side,v)) for v in profiles]
        opt = [min(evaluated[j] for j in ids) for ids in systems]
        for g,flat,ids in prices:
            entries = iter(flat)
            weight = {(i,j):next(entries) for i in range(5) for j in range(5-i)}
            pieces = marginal_prices(side[:5],side[5:],weight)
            actual = [s for length,s in pieces for _ in range(length)]
            knots = [opt[i]-opt[j] for i,j in zip(ids,ids[1:])]
            assert all(0 <= k <= len(actual) for k in knots)
            predicted = [g+sum(k >= q for k in knots) for q in range(1,len(actual)+1)]
            assert predicted == actual, (side,flat,predicted,actual)
            comparisons += len(actual)
    return comparisons


def independent_template_counts():
    def ways(n, k):
        return comb(n-1,k-1) if n>=k else 0

    def mobius(n):
        if n==1:
            return 1
        return -sum(mobius(i) for i in range(1,n) if n%i==0)

    counts=[]
    for W in range(5,15):
        square=0
        tall=0
        for strip in range(1,W-3):
            for H in range(W,2*W-strip):
                g=gcd(gcd(W,H),strip)
                primitive=sum(mobius(e)*ways((W-strip)//e,4)*ways(H//e,5)
                              for e in range(1,g+1) if g%e==0)
                if H==W:
                    square+=primitive
                else:
                    tall+=primitive
        diagonal=sum(mobius(e)*ways(W//e,5) for e in range(1,W+1) if W%e==0)
        assert (square+diagonal)%2==0
        counts.append(tall+(square+diagonal)//2)
    assert counts==[56,1119,9825,55210,232565,799266,2359973,6190451,14778335,32633500]
    return counts


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',type=Path)
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    data=catalogue()
    profiles,systems,prices=data
    print('Dual potentials, distinct systems, directions:',len(profiles),len(systems),len(prices))
    if args.check:
        print('Exact marginal-price comparisons with independent augmentations:',check(data))
        print('Independent primitive count by reduced width:',independent_template_counts())
    if args.write:
        with args.write.open('w') as f:
            print(len(profiles),file=f)
            for v in profiles:
                print(*v,file=f)
            print(len(systems),file=f)
            for ids in systems:
                print(len(ids),*ids,file=f)
            print(len(prices),file=f)
            for g,cost,ids in prices:
                print(g,*cost,len(ids),*ids,file=f)


if __name__=='__main__':
    main()
