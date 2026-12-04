"""Find or check an all-dilations certificate for a specified Ferrers board.

The check mode needs only the Python standard library. The search mode uses SciPy.
A failure of search (including a timeout) has no mathematical interpretation.
"""
import argparse
import json
from fractions import Fraction
from itertools import accumulate
from math import ceil, floor, lcm
from pathlib import Path


def boundary(heights, widths):
    """Lower envelope of integral-capacity cuts on the grouped board at real times."""
    n = len(heights)
    assert n == len(widths) and all(v > 0 for v in (*heights, *widths))
    area = {(i, j): heights[i] * widths[j] for i in range(n) for j in range(n - i)}
    cuts = {}
    for i, h in enumerate([0, *accumulate(heights)]):
        for j, w in enumerate([0, *accumulate(widths)]):
            tail = sum(size for (r, c), size in area.items() if r >= i and c >= j)
            cuts[h+w] = min(tail, cuts.get(h+w, tail))
    slopes, starts = [], []
    for slope, intercept in sorted(cuts.items(), reverse=True):
        while slopes:
            last = slopes[-1]
            crossing = Fraction(intercept-cuts[last], last-slope)
            if crossing > starts[-1]:
                break
            slopes.pop()
            starts.pop()
        starts.append(crossing if slopes else Fraction(0))
        slopes.append(slope)
    assert slopes[-1] == 0
    return list(zip(starts[:-1], starts[1:], slopes[:-1])), list(area)


def late_groups(segments, t):
    """Distinct categories of unit slots: inside one phase, or spanning a knot."""
    groups = []
    for i, (left, right, slope) in enumerate(segments):
        count = floor(t*right)-ceil(t*left)
        assert count >= 0
        groups.append((count, t*slope))
        if (t*right).denominator > 1:
            fraction = t*right - floor(t*right)
            other = segments[i+1][2]
            q = t*(slope*fraction+other*(1-fraction))
            assert q.denominator == 1
            groups.append((1, int(q)))
    return groups


def small_groups(segments, t):
    groups = []
    for k in range(1, int(t*segments[-1][1])+1):
        q = sum(t*s*max(0, min(k,t*b)-max(k-1,t*a)) for a,b,s in segments)
        assert q.denominator == 1 and q > 0
        if groups and q == groups[-1][1]:
            groups[-1] = (groups[-1][0]+1, int(q))
        else:
            groups.append((1,int(q)))
    return groups


def margins(heights, widths, cells, t, groups):
    equal = [t*t*heights[i]*widths[j] for i,j in cells]
    equal.extend(count*q for count,q in groups)
    upper = [t*count*cap for count,_ in groups for cap in (*heights,*widths)]
    return equal+upper


def rows(cells, n, categories):
    """Each returned list gives indices having coefficient one in that margin."""
    m=len(cells)
    totals=[[g*m+i for g in range(categories)] for i in range(m)]
    for g in range(categories):
        totals.append(list(range(g*m,(g+1)*m)))
    capacity=[]
    for g in range(categories):
        for side in (0,1):
            for v in range(n):
                capacity.append([g*m+i for i,e in enumerate(cells) if e[side]==v])
    return totals,capacity


def certify(marg, eq, le, witness):
    nvars=max(k for row in eq for k in row)+1
    assert len(witness)==nvars and all(type(v) is int and v>=0 for v in witness)
    for i,row in enumerate(eq+le):
        actual=sum(witness[j] for j in row)
        assert (actual==marg[i] if i<len(eq) else actual<=marg[i])


def search(marg, eq, le, limit):
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import lil_matrix
    nvars=max(k for row in eq for k in row)+1
    mat=lil_matrix((len(marg), nvars))
    for i,row in enumerate(eq+le):
        mat[i,row]=1
    inf=np.inf
    con=LinearConstraint(mat.tocsc(), [*marg[:len(eq)],*([-inf]*len(le))], marg)
    res=milp(np.zeros(nvars), integrality=np.ones(nvars), bounds=Bounds(0,inf),
             constraints=con,options={'time_limit':limit,'mip_rel_gap':0})
    if res.x is None:
        raise RuntimeError(f'No certificate found: {res.message}')
    witness=[int(round(v)) for v in res.x]
    certify(marg,eq,le,witness)
    return witness


def tasks(heights,widths):
    segments,cells=boundary(heights,widths)
    period=lcm(*(b.denominator for _,b,_ in segments))
    threshold=max(1,*(ceil(1/(b-a)) for a,b,_ in segments))
    for t in range(1,threshold):
        groups=small_groups(segments,t)
        eq,le=rows(cells,len(heights),len(groups))
        yield f'small-{t}',margins(heights,widths,cells,t,groups),eq,le
    for base in range(threshold,threshold+period):
        data=[]
        for t in (base,base+period,base+2*period):
            groups=late_groups(segments,t)
            data.append(margins(heights,widths,cells,t,groups))
        eq,le=rows(cells,len(heights),len(late_groups(segments,base)))
        first=[b-a for a,b in zip(data[0],data[1],strict=True)]
        second=[c-2*b+a for a,b,c in zip(*data,strict=True)]
        for i,v in enumerate([data[0],first,second]):
            yield f'{base}-difference-{i}',v,eq,le


def run():
    p=argparse.ArgumentParser()
    p.add_argument('operation',choices=('find','check'))
    p.add_argument('file',type=Path)
    p.add_argument('--heights',type=int,nargs='+')
    p.add_argument('--widths',type=int,nargs='+')
    p.add_argument('--limit',type=float,default=10)
    args=p.parse_args()
    if args.operation=='check':
        doc=json.loads(args.file.read_text())
    else:
        doc=dict(heights=args.heights,widths=args.widths,witnesses={})
    checked=[]
    for key,marg,eq,le in tasks(doc['heights'],doc['widths']):
        if args.operation=='find':
            doc['witnesses'][key]=search(marg,eq,le,args.limit)
        certify(marg,eq,le,doc['witnesses'][key])
        checked.append(key)
    assert set(checked)==set(doc['witnesses'])
    if args.operation=='find':
        args.file.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('Verified for every positive integer dilation:',doc['heights'],doc['widths'],
          'using',len(checked),'integer vectors.')


if __name__=='__main__':
    run()
