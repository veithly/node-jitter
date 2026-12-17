# Node jitter

Do interpolatory quadrature weights stay positive if each sample location
moves independently within its own closed interval? This exact test finds a
counterexample corner or proves the sign for every real choice of nodes.

Python 3.10+, standard library only. Supply n strictly ordered, disjoint
intervals and n rational power moments starting at order zero. Use integers,
rational strings or Fraction objects, not floats. For uniform probability on
the unit interval, the first two moments are 1 and 1/2:

    >>> from node_jitter import certify, weights
    >>> boxes = [(0, "1/4"), ("3/4", 1)]
    >>> report = certify(boxes, [1, "1/2"])
    >>> [m.lower_bound for m in report]
    [Fraction(1, 4), Fraction(1, 4)]
    >>> weights([0, "3/4"], [1, "1/2"])
    (Fraction(1, 3), Fraction(2, 3))
    >>> bad = certify(boxes, [1, "1/8"])[1]
    >>> bad.corner_weight < 0
    True
    >>> weights(bad.corner, [1, "1/8"])[1] == bad.corner_weight
    True

For each node i integrate its Lagrange polynomial. Its denominator has
fixed sign. After adjusting for this sign, its numerator is affine in each
of the *other* nodes separately and independent of i's location. Its exact
minimum is therefore attained at a corner. Margin.numerator is this minimum;
positive means strictly positive weights, zero means a zero is attained,
negative gives an actual negative weight at Margin.corner. The corner need
not minimize the weight itself. For nonnegative numerators lower_bound
divides by an upper bound on the absolute denominator; otherwise it is None.

The corner test uses at most n times 2^(n-1) evaluations, each quadratic
in n in rational arithmetic. Singleton intervals reduce the count. The
default budget is 500000 evaluations; increase it explicitly for larger
jobs. This is a sign test, not a certification of quadrature error beyond
the supplied moments or existence of a measure representing them.

Run python -B -m unittest -q and python -B -m doctest README.md node_jitter.py.
MIT license.
