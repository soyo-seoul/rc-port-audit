"""Numerical diagnostics only. Peak singular values are sampled lower estimates."""
from t_data import HI,csv
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
def impedance(net,ports,w):
    n,r,c=net
    ii,jj,v=[],[],[]
    for es,scale in [(r,False),(c,True)]:
        for u,t,x in es:
            g=1j*w*float(x) if scale else 1/float(x)
            for i,j,z in [(u,u,g),(t,t,g),(u,t,-g),(t,u,-g)]:
                if i and j:ii.append(i-1);jj.append(j-1);v.append(z)
    A=coo_matrix((np.array(v,dtype=complex),(ii,jj)),shape=(n,n)).tocsc()
    idx=np.array(ports)-1
    rhs=np.zeros((n,len(idx)),dtype=complex,order='F')
    rhs[idx,np.arange(len(idx))]=1
    return splu(A,permc_spec='NATURAL' if n<50 else 'COLAMD').solve(rhs)[idx,:]
def obs(row,w):
    a,b,p,q=(row[x] for x in 'abpq')
    Z=impedance(a,p,w)
    D=impedance(b,q,w)-Z
    return np.linalg.norm(np.linalg.solve(Z.T,D.T),2)
