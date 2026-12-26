"""Integration checks for the AC release."""
import random
import unittest
from fractions import Fraction as F
from rc_port_audit.ac import certify_exact, certify_large, reduce_ac, reduce_ticer
from benchmark_ac import synthetic


class IntegrationTests(unittest.TestCase):
    def test_reduction_scope_with_multiple_pins(self):
        a = (3, [(1, 2, 2), (2, 3, 3), (3, 0, 50)], [(2, 0, "1e-13")])
        for pins, status in [([1, 3], "PASS"), ([1, 2, 3], "IDENTITY_FALLBACK")]:
            with self.subTest(pins=pins):
                out = reduce_ac(a, pins, 6_300_000_000, "0.10")
                self.assertEqual(out["status"], status)
                self.assertEqual(out["scope"], "driving-point")
                self.assertEqual(out["certificate"]["scope"], out["scope"])

    def test_random_trees_against_polynomial_oracle(self):
        rng = random.Random(512)
        fast_pass = 0
        for j in range(48):
            n = rng.randint(3, 7)
            r = [(i, rng.randrange(1,i),rng.randint(1,100)) for i in range(2,n+1)]
            a = n,r+[(n,0,50)],[(i,0,F(rng.randint(1,30),10**12)) for i in range(1,n+1)]
            p = [1,n]
            b = reduce_ticer(a,p,lambda a,b:dict(status='PASS'))['net']
            hi = (10**5,10**8,10**10)[j%3]
            tol = F(1,10)
            fast = certify_large(a,b,hi,tol)['status']
            if fast!='INCONCLUSIVE':
                self.assertEqual(fast,certify_exact(a,b,0,hi,tol)['status'])
                fast_pass += fast=='PASS'
            out=reduce_ac(a,p,hi,tol)
            self.assertEqual(certify_exact(a,out['net'],0,hi,tol)['status'],'PASS')
            self.assertEqual(len(set(out['ports'])),2)
        self.assertGreater(fast_pass,0)

    def test_input_and_identity(self):
        a=(2,[(1,2,1),(2,0,50)],[(0,2,1)])
        self.assertEqual(reduce_ac(a,[1,2],1,0)['status'],'IDENTITY_FALLBACK')
        for val in (True,0.2,-1):
            with self.assertRaises((ValueError,TypeError)):
                reduce_ac(a,[1,2],1,val)
        with self.assertRaises(ValueError):
            reduce_ac((2,a[1],[(1,2,1)]),[1,2],1,0)

    def test_iterators_and_load(self):
        _,a,p=synthetic(9)
        b=reduce_ac((9,iter(a[1]),iter(a[2])),p,10**6,'0.1')
        self.assertEqual(b['status'],'PASS')
        self.assertEqual(b['net'][0],2)
        self.assertEqual(sum(x for _,_,x in b['net'][2]),F(1,10**13))
        self.assertEqual(b['ports'],[1,2])

    def test_identity_and_high_exponent(self):
        _,a,p=synthetic(20)
        self.assertEqual(certify_large(a,a,10**22,0)['upper'],0)
        with self.assertRaises(ValueError):
            certify_large(a,a,'1e999999999',1)
        with self.assertRaises(ValueError):
            certify_large((10**12,[],[]),a,1,1)
