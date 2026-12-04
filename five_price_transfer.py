"""Exact witnesses that transfer already established matching-price inequalities."""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import lcm

from five_price_probe import canonical_weight
from five_shape_cones import dot

CELLS = tuple((i,j) for i in range(5) for j in range(5-i))


def source_weight(name):
    if name == 'zero':
        return (0,)*15
    if isinstance(name,str) and name in {f'{axis}{i}' for axis in 'rc' for i in range(4)}:
        coord = 0 if name[0]=='r' else 1
        return tuple(int(c[coord]<=int(name[1])) for c in CELLS)
    if len(name)!=6 or any(type(i) is not int for i in name):
        raise ValueError('Invalid source direction.')
    weight = canonical_weight(5,tuple(name))
    return tuple(weight[c] for c in CELLS)


def target_potentials(knots):
    totals=[(0,)*10]
    for knot in knots:
        totals.append(tuple(a+b for a,b in zip(totals[-1],knot)))
    return totals


def verify_transfer(rays,knots,allowance,certificate):
    den=certificate['scale'];shift=certificate['shift']
    sources=certificate['sources'];levels=certificate['duals']
    if type(den) is not int or den<=0 or type(shift) is not int or len(levels)!=len(knots)+1:
        raise ValueError('Malformed price-transfer scaling or levels.')
    weights=[]
    for label,coefficient in sources:
        if type(coefficient) is not int or coefficient<0:
            raise ValueError('Negative or nonintegral transfer coefficient.')
        weights.append((source_weight(label),coefficient))
    top=max(allowance)
    target=tuple(top-a for a in allowance)
    for level,(duals,optimal) in enumerate(zip(levels,target_potentials(knots))):
        if len(duals)!=len(weights):
            raise ValueError('Incomplete shifted matching dual.')
        for v,(w,coefficient) in zip(duals,weights):
            if len(v)!=11 or any(type(x) is not int for x in v) or min(v[:10])<0:
                raise ValueError('Invalid vertex potentials.')
            if any(v[i]+v[5+j]+v[10]<coefficient*x for (i,j),x in zip(CELLS,w)):
                raise ValueError('A matching dual does not cover its source.')
        totals=tuple(map(sum,zip(*duals))) if duals else (0,)*11
        if totals[10]+shift>den*(top-level):
            raise ValueError('Source slopes exceed the target slope.')
        if any(dot(totals[:10],v)>den*dot(optimal,v) for v in rays):
            raise ValueError('Source potentials exceed the target dual.')
    surplus=[shift-den*x+sum(g*w[e] for w,g in weights) for e,x in enumerate(target)]
    for s,t in combinations_with_replacement(range(len(rays)),2):
        a,b=rays[s],rays[t]
        mixed=[a[i]*b[5+j]+(b[i]*a[5+j] if s!=t else 0) for i,j in CELLS]
        if dot(surplus,mixed)<0:
            raise ValueError('Transfer loses physical demand on this cone.')
    return 1,len(rays)*(len(rays)+1)//2


def find_transfer(rays,knots,allowance,labels):
    """Numerical discovery followed by exact reconstruction over the integers."""
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    target=tuple(max(allowance)-a for a in allowance)
    top=max(target)
    sources=[source_weight(label) for label in labels]
    size=len(sources)
    duals=target_potentials(knots)
    def variable(p,j,i):
        return size+1+11*(p*size+j)+i
    nv=1+size+len(duals)*size*11
    rows=[];cols=[];values=[];rhs=[]
    def upper(terms,bound):
        row=len(rhs);rhs.append(bound)
        for j,value in terms:
            if value:
                rows.append(row);cols.append(j);values.append(value)
    for a,b in combinations_with_replacement(range(len(rays)),2):
        x,y=rays[a],rays[b]
        area=[x[i]*y[5+j]+(y[i]*x[5+j] if a!=b else 0) for i,j in CELLS]
        if any(area):
            upper([(size,-sum(area))]+[(j,-dot(area,w)) for j,w in enumerate(sources)],-dot(area,target))
    bounds=[(0,None)]*size+[(None,None)]+[(0,None)]*(nv-size-1)
    for p,dual in enumerate(duals):
        for j,w in enumerate(sources):
            slope=variable(p,j,10);bounds[slope]=(None,None)
            for (r,c),weight in zip(CELLS,w):
                upper([(j,weight),(slope,-1),(variable(p,j,r),-1),(variable(p,j,5+c),-1)],0)
        upper([(size,1)]+[(variable(p,j,10),1) for j in range(size)],top-p)
        for v in rays:
            upper([(variable(p,j,i),x) for j in range(size) for i,x in enumerate(v) if x],dot(v,dual))
    mat=coo_matrix((values,(rows,cols)),shape=(len(rhs),nv)).tocsc()
    obj=np.zeros(nv);obj[:size]=1
    sol=linprog(obj,A_ub=mat,b_ub=rhs,bounds=bounds,method='highs')
    if not sol.success:
        return None
    for cap in (100,10000,1000000):
        fr=[Fraction(float(x)).limit_denominator(cap) for x in sol.x]
        den=lcm(*(x.denominator for x in fr))
        ints=[int(x*den) for x in fr]
        active=[j for j in range(size) if ints[j]]
        inactive=[j for j in range(size) if not ints[j]]
        levels=[]
        for p in range(len(duals)):
            line=[ints[variable(p,j,0):variable(p,j,0)+11] for j in active]
            line.append([sum(ints[variable(p,j,i)] for j in inactive) for i in range(11)])
            levels.append(line)
        encoded=[[labels[j],ints[j]] for j in active]
        if any(any(p[-1]) for p in levels):
            encoded.append(['zero',0])
        else:
            for p in levels:p.pop()
        node={'scale':den,'shift':ints[size],'sources':encoded,'duals':levels}
        try:
            verify_transfer(rays,knots,allowance,node)
        except ValueError:
            continue
        return {'transfer':node}
    return None
