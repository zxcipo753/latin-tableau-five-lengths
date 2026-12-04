"""Find prefix covers and replay the complete five-length price certificate.

Replay regenerates all capacity chambers, checks polarized covers and shifted
matching duals, and validates the ordering of all price dependencies.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache, reduce
import gzip
from itertools import combinations, combinations_with_replacement
from math import gcd
import json
from pathlib import Path
import subprocess
import time

from five_shape_cones import candidate_walls, chambers, dot, price_data, wall_for
from five_fractional_covers import check_probabilities
from five_price_transfer import verify_transfer
from staircase_subdivisions import price_rays, transpose
from verify_outer_frame import register


def key(direction):
    return ','.join(map(str,direction))


def branches(cone, i, j):
    form = wall_for(i,j)
    out = (cone.restrict(form),cone.restrict(tuple(-x for x in form)))
    if None in out:
        raise ValueError('A certificate split must have two full-dimensional children.')
    return out


def split_generators(rays, i, j):
    """Compare two nonnegative coefficients in a representation by these rays."""
    if not (0 <= i < j < len(rays)):
        raise ValueError('Invalid pair of generators.')
    combined = tuple(x+y for x,y in zip(rays[i],rays[j]))
    divisor = reduce(gcd,combined)
    combined = tuple(x//divisor for x in combined)
    return [tuple(sorted((set(rays)-{rays[k]}) | {combined})) for k in (i,j)]


class Finder:
    def __init__(self, binary, allowance, budgets):
        self.binary, self.allowance, self.budgets = binary, allowance, budgets
        self.solve = lru_cache(maxsize=512)(self.ask)

    def ask(self, rays, cap, work):
        levels = len(self.budgets)
        header = [len(rays),levels,cap,work,*self.allowance]
        for ray in rays:
            header.extend(ray)
            header.extend(dot(form,ray) for form in self.budgets)
        self.binary.stdin.write(' '.join(map(str,header))+'\n')
        self.binary.stdin.flush()
        words = self.binary.stdout.readline().split()
        if words == ['skip']:
            return None
        if not words or words[0] != 'yes' or len(words) != 1+levels*len(rays):
            raise RuntimeError('Unexpected cover-finder response.')
        return {'r':list(map(int,words[1:]))}

    def discover(self, cone, depth):
        rays = cone.rays()
        found = self.solve(rays,256,100)
        if found:
            return found
        found = self.solve(rays,1400,500)
        if found or depth == 0:
            return found
        candidates = []
        for i,j in candidate_walls(cone):
            children = branches(cone,i,j)
            leaves = [self.solve(c.rays(),256,80) for c in children]
            if all(leaves):
                return {'cut':[i,j], 'children':leaves}
            candidates.append((sum(v is None for v in leaves), i,j,children,leaves))
        for _,i,j,children,leaves in sorted(candidates,key=lambda e:e[:3]):
            for p in range(2):
                if leaves[p] is None:
                    leaves[p]=self.discover(children[p],depth-1)
                    if leaves[p] is None:
                        break
            if all(leaves):
                return {'cut':[i,j], 'children':leaves}
        return None

    def small_obstructions(self, rays):
        """Reduce a failed search to small sets that guide the next split."""
        obstructions = []
        for order in (rays,rays[::-1],sorted(rays,key=lambda v:(sum(v),v)),
                      sorted(rays,key=lambda v:(-sum(v),v))):
            trial = list(order)
            for ray in order:
                subset = tuple(sorted(v for v in trial if v != ray))
                if len(subset) >= 2 and self.solve(subset,256,60) is None:
                    trial = list(subset)
            result = tuple(sorted(trial))
            if result not in obstructions:
                obstructions.append(result)
        return obstructions

    def subdivide_generators(self, rays, depth):
        found = self.solve(rays,512,120)
        if found or not depth:
            return found
        obstructions = self.small_obstructions(rays)
        priority = {}
        for group in obstructions:
            for a,b in combinations(group,2):
                priority[a,b] = sum(a in g and b in g for g in obstructions)
        trials = []
        for a,b in sorted(priority,key=lambda v:(-priority[v],sum(v[0])+sum(v[1])))[:8]:
            i,j = rays.index(a),rays.index(b)
            children = split_generators(rays,i,j)
            leaves = [self.solve(c,512,120) for c in children]
            if all(leaves):
                return {'pair':[i,j],'children':leaves}
            trials.append((i,j,children,leaves))
        for i,j,children,leaves in trials[:3]:
            for p in range(2):
                if leaves[p] is None:
                    leaves[p] = self.subdivide_generators(children[p],depth-1)
                    if not leaves[p]:
                        break
            if all(leaves):
                return {'pair':[i,j],'children':leaves}
        return None


def discover_one(args):
    direction,binary,directory,depth=args
    path=directory/(key(direction)+'.json.gz')
    partial=directory/(key(direction)+'.partial.gz')
    if path.is_file():
        return key(direction),'previous'
    start=time.monotonic()
    allow,lists=price_data(direction)
    saved=[]
    if partial.is_file():
        with gzip.open(partial,'rt') as f:
            saved=json.load(f)
    witnesses=[]
    with subprocess.Popen([binary],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True) as client:
        try:
            for idx,(cone,knots) in enumerate(chambers(lists)):
                if idx<len(saved) and saved[idx] is not None:
                    witnesses.append(saved[idx])
                else:
                    find=Finder(client,allow,knots)
                    witnesses.append(find.discover(cone,depth))
                    find.solve.cache_clear()
        finally:
            client.stdin.close()
    missing=witnesses.count(None)
    target=partial if missing else path
    tmp=target.with_suffix('.tmp')
    with gzip.open(tmp,'wt') as f:json.dump(witnesses,f,separators=(',',':'))
    tmp.replace(target)
    return key(direction),len(witnesses),missing,round(time.monotonic()-start,2)


def verify_leaf(rays, knots, allowance, splits):
    levels=len(knots)
    if len(splits)!=len(rays)*levels:
        raise ValueError('Witness has the wrong shape.')
    tails=[]
    for s,v in enumerate(rays):
        entries=[]
        for p,k in enumerate(knots):
            budget=dot(k,v)
            r=splits[s*levels+p]
            if type(r) is not int or not 0<=r<=min(sum(v[:5]),budget):
                raise ValueError('Invalid row prefix.')
            c=min(sum(v[5:]),budget-r)
            row=[]; col=[]; accumulated=0
            for size in v[:5]:
                row.append(max(size-r,0))
                r=max(0,r-size)
            for size in v[5:]:
                accumulated+=max(size-c,0)
                col.append(accumulated)
                c=max(0,c-size)
            entries.append((row,col))
        tails.append(entries)
    cells=[(i,j,n) for (i,j),n in zip(((i,j) for i in range(5) for j in range(5-i)),allowance) if n]
    def surplus(s,t):
        a,b=rays[s],rays[t]
        bound=sum(n*a[i]*b[5+j] for i,j,n in cells)
        for (r,_),(_,c) in zip(tails[s],tails[t]):
            bound-=r[0]*c[4]+r[1]*c[3]+r[2]*c[2]+r[3]*c[1]+r[4]*c[0]
        return bound
    for s,t in combinations_with_replacement(range(len(rays)),2):
        value=surplus(s,t)
        if s!=t:
            value+=surplus(t,s)
        if value<0:
            raise ValueError(f'Negative quadratic coefficient at rays {s},{t}.')
    return (1,len(rays)*(len(rays)+1)//2)


def verify_generators(rays,knots,allowance,node):
    if set(node)=={'transfer'}:
        return verify_transfer(rays,knots,allowance,node['transfer'])
    if set(node)=={'scale','selection'}:
        return check_probabilities(rays,knots,allowance,node)
    if set(node)=={'r'}:
        return verify_leaf(rays,knots,allowance,node['r'])
    if set(node)!={'pair','children'} or len(node['children'])!=2:
        raise ValueError('Incomplete coefficient subdivision.')
    cones=split_generators(rays,*node['pair'])
    counts=[verify_generators(c,knots,allowance,w) for c,w in zip(cones,node['children'])]
    return tuple(map(sum,zip(*counts)))


def verify_tree(cone,knots,allowance,node):
    if any(k in node for k in ('r','pair','selection','transfer')):
        return verify_generators(cone.rays(),knots,allowance,node)
    if set(node) not in ({'cut','children'},{'wall','children'}) or len(node['children'])!=2:
        raise ValueError('Incomplete certificate tree.')
    if 'wall' in node:
        form=node['wall']
        if len(form)!=10 or any(type(a) is not int for a in form):
            raise ValueError('Invalid homogeneous wall.')
        children=(cone.restrict(form),cone.restrict(tuple(-x for x in form)))
        if None in children:
            raise ValueError('Degenerate homogeneous wall split.')
    else:
        i,j=node['cut']
        if not (0<=i<j<10):
            raise ValueError('Invalid coordinate comparison.')
        children=branches(cone,i,j)
    counts=[verify_tree(c,knots,allowance,w) for c,w in zip(children,node['children'])]
    return tuple(map(sum,zip(*counts)))


def verify_one(item):
    direction,witnesses,allow_partial=item
    allow,lists=price_data(direction)
    nc=leaves=pairs=0
    missing=[]
    for idx,(cone,knots) in enumerate(chambers(lists)):
        nc+=1
        if witnesses[idx] is None and allow_partial:
            missing.append(idx)
        else:
            a,b=verify_tree(cone,knots,allow,witnesses[idx])
            leaves+=a;pairs+=b
    if not nc or nc!=len(witnesses):
        raise ValueError('Missing or extra chamber witness.')
    return key(direction),nc,leaves,pairs,missing


def verify_dependencies(archive,remaining):
    """A transfer may cite only an earlier whole-orthant inequality."""
    catalogue=price_rays(5)[2]
    established=set(catalogue)-remaining
    def reads(node):
        if node is None:
            return set()
        if 'transfer' in node:
            return {tuple(label) for label,coeff in node['transfer']['sources']
                    if coeff and isinstance(label,list)}
        return set().union(*(reads(w) for w in node.get('children',[])))
    groups={tuple(map(int,k.split(','))):(None not in seq,set().union(*(reads(w) for w in seq)))
            for k,seq in archive.items()}
    while groups:
        ready=[d for d,(complete,deps) in groups.items() if deps<=established]
        if not ready:
            raise ValueError('Circular, unknown or unproved global transfer premise.')
        for d in ready:
            complete,_=groups.pop(d)
            if complete:
                established.update((d,transpose(5,d)))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='mode',required=True)
    find=sub.add_parser('find');find.add_argument('finder',type=Path);find.add_argument('directory',type=Path)
    find.add_argument('--depth',type=int,default=1);find.add_argument('--jobs',type=int,default=1)
    find.add_argument('--prices',nargs='*')
    find.add_argument('--all-prices',action='store_true',help='Include the full 136-direction price catalogue.')
    check=sub.add_parser('check');check.add_argument('archive',type=Path);check.add_argument('--jobs',type=int,default=1)
    check.add_argument('--allow-partial',action='store_true',help='List missing chambers explicitly and check every supplied witness.')
    check.add_argument('--subset',action='store_true',help='Check a subset of the catalogue and report any missing directions.')
    check.add_argument('--assume-earlier-prices',action='store_true',help='Use the 49 previous analytic price theorems as premises.')
    args=p.parse_args()
    all_prices=(not args.assume_earlier_prices) if args.mode=='check' else args.all_prices
    remaining=price_rays(5)[2] if all_prices else register()
    required={min(d,transpose(5,d)) for d in remaining}
    if args.mode=='find':
        args.directory.mkdir(parents=True,exist_ok=True)
        wanted={tuple(map(int,d.split(','))) for d in args.prices} if args.prices else required
        if not wanted<=required:raise ValueError('Unknown price.')
        work=[(d,args.finder.resolve(),args.directory,args.depth) for d in sorted(wanted)]
        worker=discover_one
    else:
        with gzip.open(args.archive,'rt') as f:archive=json.load(f)
        present={tuple(map(int,d.split(','))) for d in archive}
        work=[(tuple(map(int,d.split(','))),v,args.allow_partial) for d,v in archive.items()]
        if not present<=required or (not args.subset and present!=required):
            raise ValueError('Archive does not match the requested price catalogue.')
        verify_dependencies(archive,remaining)
        worker=verify_one
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        results=[f.result() for f in as_completed([pool.submit(worker,a) for a in work])]
    for line in sorted(results):
        if args.mode=='check':
            direction,n,leaves,pairs,missing=line
            print(direction,n,leaves,pairs,*(('missing',missing) if missing else ()))
        else:
            print(*line)
    if args.mode=='check':
        complete={tuple(map(int,r[0].split(','))) for r in results if not r[4]}
        directed={d for rep in complete for d in (rep,transpose(5,rep))}
        print('Complete representatives',len(complete),'certified directed',len(directed),'total proved',
              136-len(remaining-directed),'directed still open',len(remaining-directed))
        print('Chambers/verified/leaves/quadratic coefficients',sum(r[1] for r in results),
              sum(r[1]-len(r[4]) for r in results),sum(r[2] for r in results),sum(r[3] for r in results))


if __name__=='__main__':
    main()
