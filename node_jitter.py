"""Certify positivity of interpolatory formulas on independently moving nodes."""
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import prod


@dataclass(frozen=True)
class Margin:
    """Exact minimum signed numerator, a minimizing corner and weight there."""
    index: int
    numerator: Fraction
    corner: tuple[Fraction, ...]
    corner_weight: Fraction
    lower_bound: Fraction | None


def _number(x):
    if type(x) not in (int, str, Fraction):
        raise TypeError("pass plain integers, Fraction objects or rational strings")
    return Fraction(x)


def _eval(roots, moments):
    # Coefficients in ascending order. Multiply by (X - root) in place.
    p = [Fraction(1)]
    for root in roots:
        p.append(Fraction(0))
        for j in range(len(p)-1, 0, -1):
            p[j] = p[j-1] - root*p[j]
        p[0] *= -root
    return sum(a*b for a,b in zip(p,moments))


def _validate(moments, n):
    q = tuple(map(_number,moments))
    if not n or len(q) != n:
        raise ValueError("need one power moment per node, starting with mass")
    return q


def weights(nodes, moments):
    """Return all signed interpolatory weights; nodes need not be sorted."""
    xs = tuple(map(_number,nodes))
    ms = _validate(moments,len(xs))
    if len(set(xs)) != len(xs):
        raise ValueError("repeated nodes")
    out = []
    for i,x in enumerate(xs):
        rest = xs[:i]+xs[i+1:]
        out.append(_eval(rest,ms)/prod(x-y for y in rest))
    return tuple(out)


def certify(intervals, moments, *, budget=500000):
    """Return per-index exact sign tests; reject excessive corner counts."""
    spans = tuple((_number(a),_number(b)) for a,b in intervals)
    n = len(spans)
    ms = _validate(moments,n)
    if any(a>b for a,b in spans):
        raise ValueError("reversed interval")
    if any(b>=c for (_,b),(c,_) in zip(spans,spans[1:])):
        raise ValueError("intervals must be strictly separated and ordered")
    if type(budget) is not int or budget < 1:
        raise ValueError("budget must be a positive integer")
    ends = tuple((a,) if a==b else (a,b) for a,b in spans)
    total = prod(map(len,ends))
    if sum(total//len(pair) for pair in ends)>budget:
        raise ValueError("corner budget exceeded")
    out=[]
    for i,(a,b) in enumerate(spans):
        sign = (-1)**(n-1-i)
        value,roots=min((sign*_eval(ys,ms),ys)
                        for ys in product(*(ends[:i]+ends[i+1:])))
        xs=roots[:i]+(a,)+roots[i:]
        w=value/prod(abs(a-y) for y in roots)
        bound = None
        if value >= 0:
            bound=value/prod(max(abs(a-d),abs(b-c))
                             for c,d in spans[:i]+spans[i+1:])
        out.append(Margin(i,value,xs,w,bound))
    return tuple(out)
