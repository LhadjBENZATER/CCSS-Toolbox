"""Run as python -m examples.make_fixture. Requires scipy, only for MAT export."""
import numpy as np
from scipy.io import savemat
from ccss import generate, vds, mrmp, somp, topk
from ccss.pilot import observe, CASES

def build():
    A,x,w=generate(422,48,24,5,4)
    raw=observe(A,x,w,CASES['aligned'],-3)
    mixed=vds(raw)
    out=dict(A=A,Y=raw,Yv=mixed,K=5,truth=(x!=0)[:,None])
    for name,method in [('mrmp',mrmp),('somp',somp)]:
        for tag,Y in [('raw',raw),('vds',mixed)]:
            est=method(A,Y,5)
            out[f'{name}_{tag}']=est.x
            out[f'{name}_{tag}_mask']=topk(est.x,5)[:,None]
    return out

if __name__=='__main__':
    savemat('fixtures/shared.mat',build(),do_compression=True)
