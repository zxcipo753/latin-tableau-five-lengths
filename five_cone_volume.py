"""Independent normalized-volume audit for the capacity chambers."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
from math import prod
import gzip
import json
from pathlib import Path

from five_shape_cones import chambers, dot, price_data, wall_for
from five_price_probe import canonical_weight, marginal_prices
from staircase_subdivisions import price_rays, transpose
from verify_outer_frame import register


@lru_cache(maxsize=20000)
def simplex_volume(rays):
    """Volume relative to the standard 9-simplex, by exact elimination."""
    matrix = [list(row) for row in rays]
    n = len(matrix)
    previous = 1
    for k in range(n-1):
        if not matrix[k][k]:
            pivot = next((j for j in range(k+1,n) if matrix[j][k]), None)
            if pivot is None:
                raise ValueError('Singular projected simplex.')
            matrix[k],matrix[pivot] = matrix[pivot],matrix[k]
        pivot = matrix[k][k]
        for i in range(k+1,n):
            value = matrix[i][k]
            for j in range(k+1,n):
                num = matrix[i][j]*pivot-value*matrix[k][j]
                matrix[i][j],rem = divmod(num,previous)
                if rem:
                    raise ArithmeticError('Nonintegral Bareiss quotient.')
        previous = pivot
    determinant = abs(matrix[-1][-1])
    if not determinant:
        raise ValueError('Singular projected simplex.')
    return Fraction(determinant,prod(sum(v) for v in rays))


def cone_volume(cone):
    pairs=cone.generators
    rayset=tuple(v for v,_ in pairs)
    walls=[sum(1<<i for i,(_,mask) in enumerate(pairs) if mask>>j & 1)
           for j in range(cone.walls)]

    @lru_cache(maxsize=None)
    def triangulate(face,dim):
        if face.bit_count()==dim:
            return (face,)
        if face.bit_count()<dim:
            raise ValueError('A facet has too few vertices.')
        candidates={face & wall for wall in walls}-{0,face}
        facets=[s for s in candidates if not any(s!=t and s & t==s for t in candidates)]
        # Coning away from the most incident vertex limits the number of pieces.
        vertices=[1<<i for i in range(len(pairs)) if face>>i & 1]
        pivot=max(vertices,key=lambda v:sum(bool(v & f) for f in facets))
        result=tuple(pivot | simplex for f in facets if not pivot & f
                     for simplex in triangulate(f,dim-1))
        if not result:
            raise ValueError('Empty triangulation.')
        return result

    simplices=triangulate((1<<len(pairs))-1,10)
    volumes=[simplex_volume(tuple(sorted(v for j,v in enumerate(rayset) if mask>>j & 1)))
             for mask in simplices]
    return sum(volumes),len(volumes)


def audit(direction):
    _,lists=price_data(direction)
    total=Fraction(0);pieces=simplices=0
    values={}
    for cone,knots in chambers(lists):
        for v in cone.rays():
            if v not in values:
                opt=[min(dot(form,v) for form in level) for level in lists]
                values[v]=tuple(y-x for x,y in zip(opt,opt[1:]))
            if tuple(dot(k,v) for k in knots)!=values[v]:
                raise ValueError('A generator lies outside its price chamber.')
        vol,ns=cone_volume(cone)
        total+=vol;pieces+=1;simplices+=ns
    if total!=1:
        raise ValueError(f'Normalized volume {total} for {direction}.')
    return direction,pieces,simplices


def audit_certificate(item):
    """Recompute matching slopes separately, and conserve volume at every physical split."""
    direction,records=item
    _,systems=price_data(direction)
    weights=canonical_weight(5,direction)
    maximum=max(weights.values())
    def check_split(cone,node):
        if 'cut' not in node and 'wall' not in node:
            return 0
        form=node['wall'] if 'wall' in node else wall_for(*node['cut'])
        opposite=tuple(-a for a in form)
        children=[cone.restrict(f) for f in (form,opposite)]
        for child,f in zip(children,(form,opposite)):
            if child is None or any(dot(f,v)<0 for v in child.rays()):
                raise ValueError('A child crosses its claimed wall.')
        if sum(cone_volume(child)[0] for child in children)!=cone_volume(cone)[0]:
            raise ValueError('A physical subdivision loses or duplicates volume.')
        return 1+sum(check_split(child,w) for child,w in zip(children,node['children']))
    nc=ns=0
    for i,(cone,knots) in enumerate(chambers(systems)):
        v=tuple(map(sum,zip(*cone.rays())))
        aug=marginal_prices(v[:5],v[5:],weights)
        for level,form in enumerate(knots):
            expected=sum(n for n,slope in aug if slope>=maximum-level)
            if dot(form,v)!=expected:
                raise ValueError('Grouped augmentation and chamber dual disagree.')
        nc+=1
        ns+=check_split(cone,records[i])
    if nc!=len(records):
        raise ValueError('Incomplete chamber list.')
    return nc,ns


if __name__=='__main__':
    args=ArgumentParser(description=__doc__)
    args.add_argument('--jobs',type=int,default=1)
    args.add_argument('--binary',action='store_true')
    args.add_argument('--all-prices',action='store_true',help='Audit the entire five-length price catalogue.')
    args.add_argument('--certificate',type=Path,help='Audit physical subdivisions and matching slopes from an archive.')
    opts=args.parse_args()
    if opts.binary:
        ds=[(0,-1,1,-1,1,1)]
    else:
        catalogue=price_rays(5)[2] if opts.all_prices else register()
        ds=sorted({min(d,transpose(5,d)) for d in catalogue})
    with ProcessPoolExecutor(max_workers=opts.jobs) as pool:
        out=list(pool.map(audit,ds))
        if opts.certificate:
            with gzip.open(opts.certificate,'rt') as src:
                archive=json.load(src)
            extra=list(pool.map(audit_certificate,[(d,archive[','.join(map(str,d))]) for d in ds]))
            print('Matching curves at chamber interiors:',sum(x for x,y in extra),
                  'physical wall volume equalities:',sum(y for x,y in extra))
    print('Unit normalized volume for',len(out),'prices;',
          sum(n for _,n,_ in out),'chambers;',sum(m for _,_,m in out),'simplices.')
