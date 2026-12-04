"""Exact cardinality-matching prices on a grouped Ferrers graph.

The cover probe tests a sufficient inequality which can be strictly stronger
than the desired one. Fluid slack uses the exact rank envelope instead.
"""
from fractions import Fraction
from itertools import accumulate, permutations
from random import Random
from pathlib import Path
import argparse
import sys

from staircase_prices import coordinates, price_penalties
from staircase_subdivisions import price_rays, transpose

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from dilation_certificate import boundary


def canonical_weight(r, d):
    free = coordinates(r)
    penalties = price_penalties(d,r)
    row, col = penalties[:r-1],penalties[r-1:]
    values = {}
    for i in range(1,r+1):
        for j in range(1,r+2-i):
            base = sum(v for v,(a,b) in zip(d,free) if a>=i and b>=j)
            values[i-1,j-1] = base+sum(row[i-1:])+sum(col[j-1:])
    smallest = min(values.values())
    return {cell:v-smallest for cell,v in values.items()}


def marginal_prices(heights,widths,weight):
    """Successive longest augmentations give the whole concave weight curve."""
    n = len(heights)
    source,sink = 2*n,2*n+1
    adj = [[] for _ in range(2*n+2)]

    def edge(i,j,cap,price):
        adj[i].append([j,len(adj[j]),cap,price])
        adj[j].append([i,len(adj[i])-1,0,-price])

    for i,cap in enumerate(heights):
        edge(source,i,cap,0)
    for j,cap in enumerate(widths):
        edge(n+j,sink,cap,0)
    total = min(sum(heights),sum(widths))
    for (i,j),price in weight.items():
        edge(i,n+j,total,price)
    pieces = []
    while True:
        distance = [None]*len(adj)
        prev = [None]*len(adj)
        distance[source] = 0
        for _ in range(len(adj)-1):
            changed = False
            for i,exits in enumerate(adj):
                if i==sink or distance[i] is None:
                    continue
                for k,(j,_,room,p) in enumerate(exits):
                    if j==source or not room:
                        continue
                    score = distance[i]+p
                    if distance[j] is None or score>distance[j]:
                        distance[j] = score
                        prev[j] = (i,k)
                        changed = True
            if not changed:
                break
        if prev[sink] is None:
            break
        j = sink
        path = []
        while j!=source:
            i,k = prev[j]
            path.append((i,k))
            assert len(path)<len(adj)
            j = i
        amount = min(adj[i][k][2] for i,k in path)
        for i,k in path:
            j,rev,_,_ = adj[i][k]
            adj[i][k][2] -= amount
            adj[j][rev][2] += amount
        slope = distance[sink]
        if pieces and pieces[-1][1]==slope:
            pieces[-1] = (pieces[-1][0]+amount,slope)
        else:
            assert not pieces or pieces[-1][1]>slope
            pieces.append((amount,slope))
    return pieces


def weighted_knots(pieces):
    knots = []
    endpoint = 0
    for (length,slope),(_,next_slope) in zip(pieces,pieces[1:]):
        endpoint += length
        knots.append((endpoint,slope-next_slope))
    return pieces[-1][1],knots


def cover_area(h,w,budget):
    """Maximal covered area. On each linear prefix band the area is convex."""
    n=len(h)
    H=[0,*accumulate(h)]
    W=[0,*accumulate(w)]
    size=sum(h[i]*w[j] for i in range(n) for j in range(n-i))
    candidates={x for x in (*H,*(budget-y for y in W)) if 0<=x<=budget}
    def tail(group,prefix,removed):
        return max(0,min(group,prefix-removed))
    return size-min(
        sum(tail(h[i],H[i+1],x)*tail(w[j],W[j+1],budget-x)
            for i in range(n) for j in range(n-i))
        for x in candidates)


def shape_test(h,w,prices):
    segments,_ = boundary(h,w)
    area=sum(h[i]*w[j] for i in range(len(h)) for j in range(len(h)-i))
    f_cache={}
    s_cache={}
    result={}
    for d,weight in prices:
        pieces=marginal_prices(h,w,weight)
        last,knots=weighted_knots(pieces)
        physical=sum(h[i]*w[j]*v for (i,j),v in weight.items())
        base=last*area-physical
        cover=base
        fluid=Fraction(base)
        for k,amount in knots:
            if k not in f_cache:
                f_cache[k]=cover_area(h,w,k)
                s_cache[k]=sum((b-a)*min(q,k) for a,b,q in segments)
                assert s_cache[k]>=f_cache[k]
            cover+=amount*f_cache[k]
            fluid+=amount*s_cache[k]
        result[d]=(cover,fluid)
    return result


def verify_costs():
    random=Random(203962)
    ntest=0
    n=5
    for _ in range(32):
        h=tuple(random.choice((1,1,2)) for _ in range(n))
        w=tuple(random.choice((1,1,2)) for _ in range(n))
        d=[random.randint(-2,2) for _ in coordinates(n)]
        weight=canonical_weight(n,d)
        pieces=marginal_prices(h,w,weight)
        last,knots=weighted_knots(pieces)
        rows=[i for i,count in enumerate(h) for _ in range(count)]
        cols=[j for j,count in enumerate(w) for _ in range(count)]
        for q in range(1,min(sum(h),sum(w))+1):
            answers=[sum(weight[rows[i],cols[j]] for i,j in enumerate(p))
                     for p in permutations(range(q))
                     if all((rows[i],cols[j]) in weight for i,j in enumerate(p))]
            if not answers:
                break
            assert max(answers)==last*q+sum(m*min(q,k) for k,m in knots)
            ntest+=1
    print('independent permutation checks:',ntest)


def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('--samples',type=int,default=32)
    args.add_argument('--permutations',action='store_true')
    opts=args.parse_args()
    if opts.permutations:
        verify_costs()
    r=5
    _,_,rays=price_rays(r)
    prices=[(d,canonical_weight(r,d)) for d in sorted(rays)]
    random=Random(203962)
    negative={}
    count=0
    for index in range(opts.samples):
        def sides():
            if index%3==0:
                return tuple(random.randint(1,7) for _ in range(r))
            if index%3==1:
                return tuple(random.randrange(1,160) for _ in range(r))
            return tuple(random.choice((1,2,5,15,50,150)) for _ in range(r))
        h,w=sides(),sides()
        scores=shape_test(h,w,prices)
        for d,(cover,fluid) in scores.items():
            count+=1
            if fluid<0:
                raise ValueError(('negative exact fluid slack',h,w,d,fluid))
            if cover<0:
                rep=min(d,transpose(r,d))
                if rep not in negative:negative[rep]=(h,w,d,cover,fluid)
    print('exact fluid inequalities:',count)
    print('ray classes on which the stronger pure-cover bound failed:',len(negative))
    if negative:
        print('first stronger-bound failure:',next(iter(negative.values())))


if __name__=='__main__':
    main()
