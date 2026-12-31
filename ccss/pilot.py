"""Reproducible synthetic phase stress test. Run python -m ccss.pilot."""
import csv
from pathlib import Path
import argparse
import json
import sys
import numpy as np
from . import generate,mrmp,somp,vds,metrics,topk,__version__

SNR=(-15,-10,-5,0,5,10)
CASES={'aligned':[1,1,1,1],'balanced':[1,-1,1,-1]}
METHODS={'MRMP':mrmp,'SOMP':somp}
N,M,K,L=128,64,6,4

def observe(A,x,w,gains,snr):
    clean=(A@x)[:,None]*np.asarray(gains)[None,:]
    sigma=np.sqrt(np.mean(abs(clean)**2)*10**(-snr/10))
    return clean+sigma*w

def sweep(seed,trials):
    for i,child in enumerate(np.random.SeedSequence(seed).spawn(trials)):
        A,x,w=generate(child,N,M,K,L)
        truth=x!=0
        for case,gains in CASES.items():
            for snr in SNR:
                Y=observe(A,x,w,gains,snr)
                for mix,data in [(0,Y),(1,vds(Y))]:
                    for name,solve in METHODS.items():
                        est=solve(A,data,K)
                        yield dict(trial=i,case=case,snr_db=snr,solver=name,vds=mix,
                                   union_size=len(est.support),iterations=len(est.trace),
                                   **metrics(truth,topk(est.x,K)))

def summary(rows):
    """Paired deltas within trials. Each trial draws a fresh dictionary and support."""
    groups={}
    for r in rows:
        key=(r['case'],r['snr_db'],r['solver'],r['vds'])
        groups.setdefault(key,{})[r['trial']]=r
    for (case,snr,solver,mix),data in groups.items():
        if mix: continue
        together=groups[case,snr,solver,1]
        assert data.keys()==together.keys()
        out=dict(case=case,snr_db=snr,solver=solver,trials=len(data))
        for metric in ('pd','pf','f1','exact','union_size','iterations'):
            raw=np.array([data[i][metric] for i in data],float)
            virt=np.array([together[i][metric] for i in data],float)
            out[metric+'_raw']=float(raw.mean())
            out[metric+'_vds']=float(virt.mean())
            delta=virt-raw
            out[metric+'_delta']=float(delta.mean())
            out[metric+'_se']=float(delta.std(ddof=1)/np.sqrt(len(delta)))
        yield out

def save_csv(path,records):
    with path.open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)

def run(out,seed=20261231,trials=100):
    if trials<2: raise ValueError('At least two trials are needed for paired standard errors')
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    rows=list(sweep(seed,trials))
    stats=list(summary(rows))
    save_csv(out/'trials.csv',rows)
    save_csv(out/'summary.csv',stats)
    info=dict(version=__version__,python=sys.version.split()[0],numpy=np.__version__,
              rng='PCG64 via SeedSequence.spawn',seed=seed,trials=trials,
              n=N,m=M,k=K,receivers=L,snr_db=SNR,cases=CASES,bk=.65,a=.7,
              policy='top K row energies, ascending row index at ties',runs=len(rows))
    (out/'manifest.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf-8')
    for r in stats:
        if r['snr_db']==-5:
            print('{case:8s} {solver}: -5 dB, F1 {f1_raw:.3f} -> {f1_vds:.3f} (paired SE {f1_se:.3f})'.format(**r))
    return stats

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=Path('runs/pilot'))
    p.add_argument('--trials',type=int,default=100)
    p.add_argument('--seed',type=int,default=20261231)
    run(**vars(p.parse_args()))
