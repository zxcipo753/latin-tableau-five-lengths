"""Search for cumulative-budget witnesses; only exact replay certifies a cone."""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import lcm

from five_shape_cones import dot


def positions(rays,levels):
    return [(p,s,i) for p in range(levels) for s,v in enumerate(rays)
            for i,size in enumerate(v) if size]


def check_probabilities(rays,knots,allowance,node):
    scale,entries=node['scale'],node['selection']
    indices=positions(rays,len(knots))
    if (type(scale) is not int or scale<=0 or len(entries)!=len(indices)
        or any(type(v) is not int or not 0<=v<=scale for v in entries)):
        raise ValueError('Invalid fractional vertex selection.')
    values=dict(zip(indices,entries))
    for s,v in enumerate(rays):
        slack=0
        for p,k in enumerate(knots):
            slack += scale*dot(k,v)-sum(size*values[p,s,i] for i,size in enumerate(v) if size)
            if slack<0:
                raise ValueError('Overspent cumulative budget.')
    cells=[(i,j) for i in range(5) for j in range(5-i)]
    def surplus(s,t):
        total=0
        for (i,j),allowed in zip(cells,allowance):
            area=rays[s][i]*rays[t][5+j]
            if area:
                missed=sum(max(0,scale-values[p,s,i]-values[p,t,5+j]) for p in range(len(knots)))
                total+=area*(scale*allowed-missed)
        return total
    for s,t in combinations_with_replacement(range(len(rays)),2):
        if surplus(s,t)+(0 if s==t else surplus(t,s))<0:
            raise ValueError('Negative polarized coverage coefficient.')
    return 1,len(rays)*(len(rays)+1)//2


def find_shared_probabilities(rays,knots,allowance):
    """First try the same probability for a group on every generator."""
    import numpy as np
    from scipy.optimize import linprog
    levels=len(knots)
    cells=[(i,j) for i in range(5) for j in range(5-i)]
    width=25*levels
    matrix=[];bounds=[]
    def row():
        matrix.append(np.zeros(width));return matrix[-1]
    for v in rays:
        budget=0
        for p,k in enumerate(knots):
            line=row();budget+=dot(k,v)
            for earlier in range(p+1):line[25*earlier:25*earlier+10]=v
            bounds.append(budget)
    for p in range(levels):
        for e,(i,j) in enumerate(cells):
            line=row();line[25*p+i]=line[25*p+5+j]=line[25*p+10+e]=-1
            bounds.append(-1)
    for s,t in combinations_with_replacement(range(len(rays)),2):
        a,b=rays[s],rays[t]
        area=[a[i]*b[5+j]+(b[i]*a[5+j] if s!=t else 0) for i,j in cells]
        line=row()
        for p in range(levels):line[25*p+10:25*p+25]=area
        bounds.append(dot(area,allowance))
    ans=linprog(np.zeros(width),A_ub=np.array(matrix),b_ub=bounds,bounds=(0,1),method='highs')
    if not ans.success:return None
    raw=[ans.x[25*p+i] for p,s,i in positions(rays,levels)]
    return reconstruct(rays,knots,allowance,raw)


def find_probabilities(rays,knots,allowance):
    simple=find_shared_probabilities(rays,knots,allowance)
    if simple:return simple
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    levels=len(knots)
    keys=positions(rays,levels)
    ends={k:i for i,k in enumerate(keys)}
    rows=[];cols=[];coeff=[];rhs=[]
    def inequality(terms,bound):
        i=len(rhs)
        rhs.append(bound)
        for j,val in terms:
            rows.append(i);cols.append(j);coeff.append(val)
    next_var=len(ends)
    for s,v in enumerate(rays):
        prefix=[]
        budget=0
        for p,k in enumerate(knots):
            budget+=dot(k,v)
            prefix.extend((ends[p,s,i],size) for i,size in enumerate(v) if size)
            inequality(prefix,budget)
    cells=[(i,j) for i in range(5) for j in range(5-i)]
    for s,t in combinations_with_replacement(range(len(rays)),2):
        mixed=[];limit=0
        orientations=[(s,t)] if s==t else [(s,t),(t,s)]
        for a,b in orientations:
            for (i,j),allowed in zip(cells,allowance):
                area=rays[a][i]*rays[b][5+j]
                if not area:continue
                limit+=allowed*area
                for p in range(levels):
                    y=next_var;next_var+=1
                    inequality([(y,-1),(ends[p,a,i],-1),(ends[p,b,5+j],-1)],-1)
                    mixed.append((y,area))
        if mixed:inequality(mixed,limit)
    mat=coo_matrix((coeff,(rows,cols)),shape=(len(rhs),next_var)).tocsc()
    ans=linprog(np.zeros(next_var),A_ub=mat,b_ub=rhs,bounds=(0,1),method='highs')
    if not ans.success:return None
    return reconstruct(rays,knots,allowance,ans.x[:len(keys)])


def reconstruct(rays,knots,allowance,raw):
    for bound in (100,10000,1000000):
        values=[Fraction(float(x)).limit_denominator(bound) for x in raw]
        den=lcm(*(v.denominator for v in values))
        node={'scale':den,'selection':[int(v*den) for v in values]}
        try:check_probabilities(rays,knots,allowance,node)
        except ValueError:continue
        return node
    return None
