from fractions import Fraction as F
from math import isqrt

def T(A): return [list(r) for r in zip(*A)]
def ex(A): return [[F(x) for x in r] for r in A]
def eye(n): return [[F(i==j) for j in range(n)] for i in range(n)]
def mul(A,B):
    Q=T(B)
    return [[sum((x*y for x,y in zip(r,c) if x and y),F(0))
             for c in Q] for r in A]
def lin(A,B,s=1):
    return [[x+s*y for x,y in zip(p,q)] for p,q in zip(A,B)]
def tr(A): return sum(A[i][i] for i in range(len(A)))
def su(q):                       # rational upper bound on sqrt(q)
    if q==0: return F(0)
    n,d=q.numerator,q.denominator
    return F(isqrt((n*d)<<80)+1,d<<40)
def emb(A):
    z=[F(0)]*len(A[0])
    return [r+z for r in A]+[z+r for r in A]
def jm(A):                       # j times an embedded matrix
    m=len(A)//2
    return [[-x for x in r] for r in A[m:]]+[r[:] for r in A[:m]]
def nu(A): return su(sum(x*x for r in A for x in r)/2)

def rref(M,cols):
    A=[r[:] for r in M]; p=[]
    for k in range(cols):
        i=len(p)
        q=next((q for q in range(i,len(A)) if A[q][k]),None)
        if q is None: continue
        A[i],A[q]=A[q],A[i]; d=A[i][k]; A[i]=[x/d for x in A[i]]
        for m in range(len(A)):
            f=A[m][k]
            if m!=i and f: A[m]=[x-f*y for x,y in zip(A[m],A[i])]
        p.append(k)
    return A,p
def solve(A,B):
    n=len(A); R,p=rref([a+b for a,b in zip(A,B)],n)
    if len(p)<n: raise ZeroDivisionError("singular")
    return [r[n:] for r in R]
def basis(M):                    # complement columns, then kernel
    n=len(M[0]); A,p=rref(M,n); I=eye(n); cols=[I[k] for k in p]
    for k in range(n):
        if k not in p:
            v=I[k][:]
            for i,j in enumerate(p): v[j]=-A[i][k]
            cols.append(v)
    return T(cols),len(p)
def psd(A,strict=False):         # exact symmetric elimination
    A=[r[:] for r in A]; n=len(A)
    for k in range(n):
        d=A[k][k]
        if d<0 or (d==0 and (strict or any(A[k][k:]))): return False
        if d:
            for i in range(k+1,n):
                f=A[i][k]/d
                if f: A[i]=[x-f*y for x,y in zip(A[i],A[k])]
    return True
def within(M,c):                 # exact ||M||_2 <= c
    if c<0: return False
    G=mul(T(M),M); n=len(G)
    return psd([[c*c*(i==j)-G[i][j] for j in range(n)]
                for i in range(n)])

def check(t):
    G,C,B=map(ex,t); n=len(G); p=len(B[0])
    for M,m in ((G,n),(C,n),(B,p)):
        if len(M)!=n or any(len(r)!=m for r in M):
            raise ValueError("shape")
    if G!=T(G) or C!=T(C): raise ValueError("not symmetric")
    if not psd(G,True) or not psd(C): raise ValueError("definiteness")
    if p==0 or basis(B)[1]<p: raise ValueError("rank B")
    return G,C,B

def point(t,c,lo):
    G,C,B=t; A=lin(G,jm(C),c); X=solve(A,B); V=mul(C,X)
    Z1=[[-x for x in r] for r in jm(mul(T(B),solve(A,V)))]
    Q=mul(T(V),solve(lin(G,C,lo),V)); q=su(tr(Q)/2)
    return (mul(T(B),X),Z1,
            lambda W: F(3,2)*q*su(tr(mul(T(W),mul(Q,W)))/2))

def cell(a,b,ends,tol):
    A0,A1,ra=a; B0,B1,rb=b; I=eye(len(A0))
    W=solve(A0,I); S=mul(B0,W); E=lin(S,I,-1)
    if not within(E,tol): return "FAIL"
    N=mul(A1,W); D=lin(mul(B1,W),mul(S,N),-1)
    h=max(map(abs,ends)); r=ra(W); f=h*nu(N)+h*h*r
    if f<1:
        e=(h*h*(rb(W)+nu(S)*r)+h*nu(D)*f)/(1-f)
        if all(within(lin(E,D,d),tol-e) for d in ends): return "PASS"
    return "SPLIT"

def sand(M,N):                   # N (N'MN)^-1 N'
    if not N[0]: return [[F(0)]*len(N) for _ in N]
    return mul(N,solve(mul(T(N),mul(M,N)),T(N)))
def limits(t):
    G,C,B=t; Q,r=basis(C)
    P=sand(G,[x[r:] for x in Q]); K=sand(C,[x[:r] for x in Q])
    GP=mul(G,P); H=lin(B,mul(GP,B),-1); S=lin(G,mul(GP,G),-1)
    return mul(T(B),mul(P,B)),K,H,mul(S,mul(K,H))
def tail(l,U,r):
    D,K,H,V=l; HK=mul(T(H),K); J0=mul(HK,H); J1=mul(HK,V)
    U1=[[x if k<r else F(0) for k,x in enumerate(u)] for u in U]
    U0=lin(U,U1,-1); gV=su(tr(mul(T(V),mul(K,V)))); gH=su(tr(J0))
    return (emb(lin(mul(D,U1),mul(J0,U0))),
            jm(emb(lin(mul(J1,U0),mul(J0,U1),-1))),
            lambda W: gV*(gH*nu(mul(emb(U1),W))+gV*nu(mul(emb(U0),W))))

def certify(a,b,hi,tol,limit=5000):
    """hi=None means [0,infinity). Returns (status, evidence)."""
    a,b=check(a),check(b); tol=F(tol)
    if len(a[2][0])!=len(b[2][0]): raise ValueError("ports")
    if tol<0 or (hi is not None and F(hi)<0): raise ValueError("range")
    if hi is None:
        la,lb=limits(a),limits(b); U,r=basis(la[0])
        if any(any(x[r:]) for x in mul(lb[0],U)):
            return "FAIL","unbounded as w->infinity"
        ya,yb=tail(la,U,r),tail(lb,U,r)
        queue=[("f",F(0),F(1)),("t",F(0),F(1))]
    else: queue=[("f",F(0),F(hi))]
    a,b=[tuple(map(emb,t)) for t in (a,b)]; done=0
    for k,lo,up in queue:
        if done>=limit: return "INCONCLUSIVE",(k,lo,up)
        done+=1
        if k=="t":
            v=cell(ya,yb,(F(0),up),tol)
            if v=="FAIL": return "FAIL","limit w=infinity"
            if v=="SPLIT": queue+=[("f",1/up,4/up),("t",F(0),up/4)]
        else:
            c=(lo+up)/2; v=cell(point(a,c,lo),point(b,c,lo),(lo-c,up-c),tol)
            if v=="FAIL": return "FAIL",c
            if v=="SPLIT": queue+=[("f",lo,c),("f",c,up)]
    return "PASS",done

def proj(t,V):
    G,C,B=map(ex,t); V=ex(V)
    return mul(T(V),mul(G,V)),mul(T(V),mul(C,V)),mul(T(V),B)

if __name__=="__main__":
    g,c,hi,tol=1e-3,1e-12,6300000000,F(1,10)
    G=[[4*g,-g,-g,-g],[-g,2*g,0,0],[-g,0,g,0],[-g,0,0,g]]
    C=[[c,0,0,0],[0,0,0,0],[0,0,1.1*c,0],[0,0,0,.9*c]]
    a=(G,C,[[1,0],[0,1],[0,0],[0,0]])
    # merge unequal leaves, in a dense basis: 4 -> 3 states, 2 ports
    V=mul(ex([[1,0,0],[0,1,0],[0,0,1],[0,0,1]]),
          ex([[1,1,0],[0,1,1],[1,0,1]]))
    good=proj(a,V); bad=proj(a,[[1,0],[0,1],[0,0],[0,0]])
    dense=proj(a,[[1,1,0,0],[0,1,1,0],[0,0,1,1],[0,0,0,1]])
    s=F(20,21); X,Y,B=map(ex,a)
    scaled=([[s*x for x in r] for r in X],[[s*x for x in r] for r in Y],B)
    r0=([[1]],[[0]],[[1]]); r1=([[1]],[[c]],[[1]])
    tests=[("projected",a,good,hi,tol,"PASS"),
           ("projected inf",a,good,None,tol,"PASS"),
           ("dense basis",dense,good,hi,tol,"PASS"),
           ("bad projection",a,bad,hi,tol,"FAIL"),
           ("band ok",r0,r1,hi,tol,"PASS"),
           ("limit fails",r0,r1,None,tol,"FAIL"),
           ("unbounded",r1,r0,None,tol,"FAIL")]
    for name,p,q,w,e,want in tests:
        got=certify(p,q,w,e); print(name,got); assert got[0]==want
    assert certify(a,scaled,hi,F(1,20),15)[0]=="INCONCLUSIVE"  # tie
    try: certify(([[1,2],[2,1]],[[0,0],[0,0]],[[1],[0]]),r0,1,tol)
    except ValueError: pass
    else: raise AssertionError("indefinite G accepted")
