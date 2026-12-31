"""Numerical and policy checks. No network access or measured data required."""
import unittest
import numpy as np
from ccss import mrmp,somp,vds,generate,metrics,topk
from ccss.pilot import observe,sweep,summary,CASES

def oracle(A,Y,k,bk,a):
    """Small independent transcription using least-squares pseudoinverse."""
    X=np.zeros((A.shape[1],Y.shape[1]),complex)
    S=set()
    for _ in range(k):
        corr=abs(A.conj().T@(Y-A@X))
        scores=corr/(corr.max(0)+np.finfo(float).eps)
        ranking=[(scores[i,j],i) for j in range(scores.shape[1]) for i in range(len(X))]
        ranking.sort(key=lambda p:-p[0])
        S.update(i for v,i in ranking[:max(1,int(bk*k+.5))] if v>a)
        if not S: continue
        ids=sorted(S)
        X[ids]=np.linalg.pinv(A[:,ids])@Y
        for row in X.T:
            order=sorted(range(len(X)),key=lambda i:-abs(row[i]))
            row[order[k:]]=0
        S=set(np.nonzero(X)[0])
        if len(S)>=k or np.linalg.norm(Y-A@X)<1e-10:
            break
    return X

class Core(unittest.TestCase):
    def test_noiseless_complex(self):
        A=np.diag(np.exp(1j*np.arange(10)))
        X=np.zeros((10,3),complex)
        X[[2,6,8]]=(np.array([1j,2+1j,-.5])[:,None])
        for solve in [mrmp,somp]:
            est=solve(A,A@X,3)
            np.testing.assert_allclose(est.x,X,atol=1e-12)
            np.testing.assert_array_equal(est.support,[2,6,8])
    def test_complex_dictionary(self):
        A=np.array([[1,1],[1j,-1j]])/np.sqrt(2)
        for solve in (somp,mrmp):
            self.assertEqual(solve(A,A[:,1:],1).support.tolist(),[1])
    def test_scale_and_swap(self):
        Y=np.arange(30).reshape(10,3)+1j
        np.testing.assert_allclose(vds(Y)[:,1], (Y[:,0]+Y[:,2])/2)
        np.testing.assert_allclose(vds(Y[:,:2]),Y[:,[1,0]])
    def test_noise_covariance(self):
        B=vds(np.eye(4))
        np.testing.assert_allclose(B.T.conj()@B,(np.eye(4)+2*np.ones((4,4)))/9)
    def test_phase(self):
        y=np.array([1j,2.0,3j])[:,None]
        X=y*np.array(CASES['aligned'])
        Z=y*np.array(CASES['balanced'])
        np.testing.assert_allclose(vds(X),X)
        np.testing.assert_allclose(vds(Z),-Z/3)
    def test_mrmp_oracle(self):
        for seed in range(8):
            A,x,w=generate(seed,32,20,5,3)
            Y=observe(A,x,w,[1,1j,-1],1)
            for bk,a in ((.65,.7),(.5,.8),(1,.2)):
                for V in (Y,vds(Y)):
                    np.testing.assert_allclose(mrmp(A,V,5,bk,a).x,oracle(A,V,5,bk,a),atol=1e-10)
    def test_union(self):
        Y=np.zeros((8,2));Y[0]=[1,1];Y[2,0]=.5;Y[3,1]=.5
        r=mrmp(np.eye(8),Y,2,bk=1)
        self.assertEqual(r.support.tolist(),[0,2,3])
        self.assertEqual(topk(r.x,2).sum(),2)
        self.assertEqual(list(np.count_nonzero(r.x,axis=0)),[2,2])
    def test_zero(self):
        for solver in [mrmp,somp]:
            est=solver(np.eye(5),np.zeros((5,2)),2)
            self.assertFalse(est.support.size)
            self.assertEqual(np.flatnonzero(topk(est.x,2)).tolist(),[0,1])
    def test_generator(self):
        A,x,w=generate(33)
        np.testing.assert_allclose(np.linalg.norm(A,axis=0),1)
        self.assertEqual(np.count_nonzero(x),6)
        for B,C in zip((A,x,w),generate(33)):np.testing.assert_array_equal(B,C)
    def test_metrics(self):
        r=metrics(np.array([1,1,0,0,0],bool),np.array([1,0,0,1,0],bool))
        self.assertEqual((r['pd'],r['pf'],r['f1'],r['exact']),(.5,1/3,.5,0))
    def test_reject(self):
        for thunk in (lambda:vds(np.ones((3,1))),lambda:topk(np.ones((4,1)),4),
                      lambda:mrmp(np.eye(4),np.zeros((3,1)),1),
                      lambda:mrmp(np.eye(4),np.ones((4,1)),2,a=1),
                      lambda:somp(2*np.eye(4),np.ones((4,1)),1),
                      lambda:somp(np.eye(4),np.full((4,2),np.nan),1),
                      lambda:metrics(np.zeros(3,bool),np.ones(3,bool))):
            self.assertRaises(ValueError,thunk)
    def test_mat_fixture(self):
        try: from scipy.io import loadmat
        except ImportError: self.skipTest('scipy needed to read MAT fixture')
        from pathlib import Path
        from examples.make_fixture import build
        ref=loadmat(Path(__file__).resolve().parents[1]/'fixtures/shared.mat')
        for field,x in build().items():np.testing.assert_allclose(ref[field],x,atol=1e-10)
    def test_phase_pairing(self):
        a=list(sweep(17,3))
        self.assertEqual(len(a),144)
        self.assertEqual(a,list(sweep(17,3)))
        s=list(summary(a))
        self.assertEqual(len(s),24)
        for row in s:
            self.assertEqual(row['f1_raw'],row['pd_raw'])
            self.assertAlmostEqual(row['f1_vds']-row['f1_raw'],row['f1_delta'])
    def test_one_sensor(self):
        A,x,w=generate(12,24,18,1,1)
        np.testing.assert_allclose(somp(A,A@x[:,None],1).x[:,0],x,atol=1e-12)
if __name__=='__main__':unittest.main()
