"""Finite regression checks for the separation examples, not an infinite proof."""
from fractions import Fraction as Q
from certificate import certify

def star(s):
    q = s*s
    t = Q(1,100*s)
    ports = list(range(1,q+1))
    ra = [(0,1,Q(1,s))]
    rb = ra.copy()
    ca = [(i,0,2*t) for i in ports]
    cb = [(1,0,2*q*t)]
    for i in ports[1:]:
        h = i+q-1
        ra.extend([(1,h,Q(1,2)),(h,i,Q(1,2))])
        ca.append((h,0,4*t))
        rb.append((1,i,1))
        cb.append((i,0,4*t))
    return (2*q-1,ra,ca),(q,rb,cb),ports,ports

def run(make, indices, tol):
    for i in indices:
        a,b,p,q = make(i)
        ans = certify(a,b,p,q,1,tol)
        if ans['status'] != 'PASS' or ans['upper'] > tol: raise AssertionError(ans)
        print(make.__name__,i,len(p),a[0],b[0],format(float(ans['upper']),'.10g'))



def shunts(k):
    n = k*k
    ports = list(range(1,n+1))
    rb = [(1,0,Q(1,k**3))]+[(1,i,1) for i in ports[1:]]
    ra = rb+[(1,i+n,Q(1,100)) for i in ports]
    ca = [(i,0,1) for i in range(1,2*n+1)]
    cb = [(1,0,1+n)]+[(i,0,1) for i in ports[1:]]
    return (2*n,ra,ca),(n,rb,cb),ports,ports

def check_comparisons():
    # Squared lower bound on the weighted projection product at the endpoint.
    for k in (2, 3, 4, 5, 8, 12, 16):
        n = k*k
        d2 = (k**3 + Q(n-1,2))**2 + Q(3*n+1,2)**2
        lower2 = (Q(99,100)*n*(n+1))**2 * Q(n+1,2) / (10001*d2)
        if lower2 <= Q(1,50)**2:
            raise AssertionError((n,lower2))
    for s in (3, 4, 5, 8, 12, 16):
        if Q(94,100)*Q(s*s-1,100*s) <= Q(1,50):
            raise AssertionError(s)

if __name__=='__main__':
    check_comparisons()
    run(star,[3,4,5,8,12,16],Q(1,50))
    run(shunts,[2,3,4,5,8,12,16],Q(1,50))
