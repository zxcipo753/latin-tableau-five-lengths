"""Exact full-dimensional capacity cones of a grouped matching price."""
from dataclasses import dataclass
from functools import reduce
from itertools import combinations
from math import gcd

from five_cover_catalogue import minimal_potentials
from five_open_cone import slope_floor
from five_price_probe import canonical_weight


def dot(a, b):
    return sum(i*j for i, j in zip(a, b))


def difference(a, b):
    return tuple(i-j for i, j in zip(a, b))


@dataclass(frozen=True)
class Cone:
    # Each generator carries the bit mask of the input walls containing it.
    generators: tuple
    walls: int

    @staticmethod
    def orthant(dim):
        rays = tuple((tuple(int(i == j) for j in range(dim)), ((1 << dim)-1) ^ (1 << i))
                     for i in range(dim))
        return Cone(rays, dim)

    def restrict(self, form):
        """Intersect with form >= 0, omitting pieces with empty interior."""
        if not any(form):
            return self
        vals = [dot(ray, form) for ray, _ in self.generators]
        pos = [i for i, val in enumerate(vals) if val > 0]
        neg = [i for i, val in enumerate(vals) if val < 0]
        if not pos:
            return None
        if not neg:
            return self
        bit = 1 << self.walls
        kept = [(ray, mask | (bit if val == 0 else 0))
                for (ray, mask), val in zip(self.generators, vals) if val >= 0]
        dim = len(form)
        for i in pos:
            a, ma = self.generators[i]
            for j in neg:
                b, mb = self.generators[j]
                common = ma & mb
                if common.bit_count() < dim-2:
                    continue
                if any(k != i and k != j and mask & common == common
                       for k, (_, mask) in enumerate(self.generators)):
                    continue
                crossing = tuple(vals[i]*v - vals[j]*u for u, v in zip(a, b))
                g = reduce(gcd, crossing)
                kept.append((tuple(v//g for v in crossing), common | bit))
        return Cone(tuple(kept), self.walls + 1)

    def rays(self):
        return tuple(sorted(v for v, _ in self.generators))


def price_data(direction):
    weight = canonical_weight(5, direction)
    top = max(weight.values())
    floor = slope_floor(5, weight)
    choices = []
    for p in range(top, floor-1, -1):
        shifted = tuple(tuple(max(0,weight[i,j]-p) for j in range(5-i)) for i in range(5))
        choices.append(tuple(minimal_potentials(shifted)))
    return tuple(top-weight[i,j] for i in range(5) for j in range(5-i)), choices


def chambers(lists):
    """Select a minimizing potential at each threshold, retaining all open pieces."""
    def visit(cone, level, previous, budgets):
        if level == len(lists):
            yield cone, budgets
            return
        for candidate in lists[level]:
            child = cone
            for other in lists[level]:
                if other != candidate:
                    child = child.restrict(difference(other, candidate))
                    if child is None:
                        break
            if child is not None:
                knots = budgets + (difference(candidate, previous),) if previous is not None else budgets
                yield from visit(child, level+1, candidate, knots)
    yield from visit(Cone.orthant(10), 0, None, ())


def wall_for(i, j):
    return tuple(int(k == i)-int(k == j) for k in range(10))


def candidate_walls(cone):
    rays = cone.rays()
    cuts = []
    for i, j in combinations(range(10), 2):
        positive = sum(v[i] > v[j] for v in rays)
        negative = sum(v[i] < v[j] for v in rays)
        if positive and negative:
            cuts.append((positive+negative, -min(positive,negative), i, j))
    return [(i,j) for _,_,i,j in sorted(cuts)]
