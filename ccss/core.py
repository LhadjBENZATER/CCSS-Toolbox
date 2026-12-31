"""MMV sparse spectrum recovery using a common unit-column dictionary."""
from dataclasses import dataclass
import numpy as np

@dataclass
class Estimate:
    """Raw coefficients, nonzero row indices, and per-iteration diagnostics."""
    x: np.ndarray
    support: np.ndarray
    trace: list

def _matrix(x, name):
    x = np.asarray(x)
    if (x.ndim != 2 or min(x.shape) < 1 or x.dtype.kind not in 'iufc'
            or not np.isfinite(x).all()):
        raise ValueError(f'{name} must be a finite nonempty numeric matrix')
    return x.astype(np.complex128, copy=False)

def _int(x, lo, hi, name='k'):
    if isinstance(x, (bool, np.bool_)) or not isinstance(x, (int,np.integer)) or not lo <= x <= hi:
        raise ValueError(f'{name} must be an integer in [{lo}, {hi}]')
    return int(x)

def _check(A,Y,k):
    A,Y=_matrix(A,'A'),_matrix(Y,'Y')
    if A.shape[0] != Y.shape[0]:
        raise ValueError('A and Y require the same number of rows')
    if not np.allclose(np.linalg.norm(A,axis=0),1,atol=1e-8,rtol=1e-7):
        raise ValueError('A must have unit-norm columns')
    return A,Y,_int(k,1,min(A.shape[0],A.shape[1]-1))

def _desc(x):
    return np.argsort(-x, kind='stable')

def vds(Y):
    """Leave-one-out mixing. Outputs share noise for L>2."""
    Y=_matrix(Y,'Y')
    L=Y.shape[1]
    if L<2:
        raise ValueError('VDS requires at least two receivers')
    return Y @ ((np.ones((L,L))-np.eye(L))/(L-1))

def topk(X,k):
    """Fixed-cardinality mask for ranking. May fill zero ties by lower bin index."""
    X=_matrix(X,'X')
    k=_int(k,1,X.shape[0]-1)
    mask=np.zeros(len(X),bool)
    mask[_desc(np.sum(abs(X)**2,axis=1))[:k]]=True
    return mask

def metrics(truth,estimate):
    """Bin metrics for Boolean masks. Pd and Pf require both classes in truth."""
    a,b=np.asarray(truth),np.asarray(estimate)
    if a.ndim!=1 or a.shape!=b.shape or a.dtype!=bool or b.dtype!=bool or a.all() or not a.any():
        raise ValueError('Use equal-length Boolean vectors with both true and false truth bins')
    tp,fp,fn=[int(z.sum()) for z in (a&b,~a&b,a&~b)]
    return dict(tp=tp,fp=fp,fn=fn,pd=tp/int(a.sum()),pf=fp/int((~a).sum()),
                f1=2*tp/(2*tp+fp+fn),exact=int(np.array_equal(a,b)))

def somp(A,Y,k):
    """SOMP, or OMP for a single receiver. Select by l2 correlation norm."""
    A,Y,k=_check(A,Y,k)
    x=np.zeros((A.shape[1],Y.shape[1]),complex)
    r=Y.copy()
    chosen,history=[],[]
    for _ in range(k):
        if np.linalg.norm(r)<1e-10:
            break
        energy=np.sum(abs(A.conj().T@r)**2,axis=1)
        energy[chosen]=-np.inf
        j=int(np.argmax(energy))
        if energy[j]<=0:
            break
        chosen.append(j)
        x[chosen]=np.linalg.lstsq(A[:,chosen],Y,rcond=None)[0]
        r=Y-A[:,chosen]@x[chosen]
        history.append(dict(admitted=[j],union=sorted(chosen),residual=float(np.linalg.norm(r))))
    return Estimate(x,np.flatnonzero(np.any(x!=0,axis=1)),history)

def mrmp(A,Y,k,bk=0.65,a=0.7):
    """Adapted from LhadjBENZATER's fct_MRMP.m. See THIRD_PARTY.md.

    Scale correlation magnitudes per receiver. Pool individual entries in
    column-major order, not row norms. Prune per receiver after fitting.
    """
    A,Y,k=_check(A,Y,k)
    if not 0<bk<=1 or not 0<a<1:
        raise ValueError('Require 0 < bk <= 1 and 0 < a < 1')
    n,L=A.shape[1],Y.shape[1]
    x=np.zeros((n,L),complex)
    s=np.array([],dtype=int)
    history=[]
    r=Y.copy()
    pool=max(1,int(np.floor(bk*k+0.5)))  # MATLAB rounds positive halves up
    for _ in range(k):
        c=abs(A.conj().T@r)
        c/=np.max(c,axis=0,keepdims=True)+np.finfo(float).eps
        scores=c.ravel(order='F')
        idx=_desc(scores)[:pool]
        admitted=np.unique(idx[scores[idx]>a] % n)
        joint=np.union1d(s,admitted)
        if not joint.size:
            break  # identical empty residual update would be repeated
        x.fill(0)
        x[joint]=np.linalg.lstsq(A[:,joint],Y,rcond=None)[0]
        for col in range(L):
            remove=_desc(abs(x[:,col]))[k:]
            x[remove,col]=0
        s=np.flatnonzero(np.any(x!=0,axis=1))
        r=Y-A[:,s]@x[s]
        history.append(dict(admitted=admitted.tolist(),union=s.tolist(),
                            residual=float(np.linalg.norm(r))))
        if np.linalg.norm(r)<1e-10 or len(s)>=k:
            break
    return Estimate(x,s,history)

def generate(seed=2027,n=128,m=64,k=6,receivers=4):
    """Draw A, common unit-amplitude spectrum x, and unit-power complex noise."""
    n=_int(n,2,1_000_000,'n')
    m=_int(m,1,n,'m')
    k=_int(k,1,min(m,n-1))
    receivers=_int(receivers,1,10000,'receivers')
    rng=np.random.default_rng(seed)
    A=rng.standard_normal((m,n))
    A/=np.linalg.norm(A,axis=0)
    x=np.zeros(n,complex)
    x[rng.choice(n,k,replace=False)]=np.exp(2j*np.pi*rng.random(k))
    w=(rng.standard_normal((m,receivers))+1j*rng.standard_normal((m,receivers)))/np.sqrt(2)
    return A,x,w
