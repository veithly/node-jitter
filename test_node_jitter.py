"""Independent exact checks by power moments and discrete extremization."""
from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random
import unittest

from node_jitter import certify, weights


class Tests(unittest.TestCase):
    def test_one_node(self):
        for x in [-1,0,1]:
            self.assertEqual(weights([4],[x]),(x,))
            m,=certify([(-1,3)],[x])
            self.assertEqual((m.numerator,m.corner_weight),(x,x))
            self.assertEqual(m.lower_bound,None if x<0 else x)

    def test_simpson(self):
        xs=(1,0,-1)
        ms=[2,0,Q(2,3)]
        self.assertEqual(weights(xs,ms),(Q(1,3), Q(4,3), Q(1,3)))
        for box in certify([(-1,-1),(0,0),(1,1)],ms):
            self.assertEqual(box.corner_weight,box.lower_bound)
            self.assertGreater(box.numerator,0)

    def test_weights_reproduction(self):
        rng=Random(21)
        for n in range(1,9):
            for _ in range(12):
                xs=[Q(x,7) for x in rng.sample(range(-70,70),n)]
                ms=[Q(rng.randrange(-20,20),13) for _ in xs]
                ws=weights(iter(xs),iter(ms))
                for j,b in enumerate(ms):
                    self.assertEqual(sum(w*x**j for w,x in zip(ws,xs)),b)

    def test_exhaustive_grid(self):
        rng=Random(55)
        for n in range(2,5):
            spans=[(4*i-1,4*i+1) for i in range(n)]
            for _ in range(8):
                base=[4*i+rng.choice([-1,0,1]) for i in range(n)]
                mass=[rng.randrange(0,5) for _ in base]
                ms=[sum(w*x**j for w,x in zip(mass,base)) for j in range(n)]
                rep=certify(spans,ms)
                mins=[None]*n
                for xs in product(*(range(a,b+1) for a,b in spans)):
                    values=weights(xs,ms)
                    for i,entry in enumerate(rep):
                        w=values[i]
                        num=w*prod(abs(xs[i]-xs[j]) for j in range(n) if j!=i)
                        if mins[i] is None or num<mins[i]:
                            mins[i]=num
                        if entry.lower_bound is not None:
                            self.assertGreaterEqual(w,entry.lower_bound)
                for i,entry in enumerate(rep):
                    self.assertEqual(entry.numerator,mins[i])
                    self.assertEqual(entry.corner_weight,weights(entry.corner,ms)[i])

    def test_boundary_and_counterexample(self):
        spans=[(0,1),(2,3)]
        self.assertEqual(certify(spans,[1,1])[1].numerator,0)
        neg=certify(spans,[1,Q(1,3)])[1]
        self.assertLess(neg.corner_weight,0)
        self.assertIsNone(neg.lower_bound)
        self.assertEqual(neg.corner_weight,weights(neg.corner,[1,Q(1,3)])[1])

    def test_validation(self):
        for xs,ms in [([],[]),([(0,1)],[]),([(0,1),(1,2)],[1,1]),
                      ([(0,4),(2,3)],[1,1]),([(2,0)],[1])]:
            with self.assertRaises(ValueError):
                certify(xs,ms)
        with self.assertRaises(ValueError):
            weights([1,1],[1,0])
        for bad in [1.0,False,None]:
            with self.assertRaises(TypeError):
                weights([bad],[1])

    def test_budget(self):
        self.assertEqual(len(certify([(1,2),(3,3)],[1,2],budget=3)),2)
        for b in [True,0,2]:
            with self.assertRaises(ValueError):
                certify([(1,2),(3,3)],[1,2],budget=b)


if __name__=="__main__":
    unittest.main()
