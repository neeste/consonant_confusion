import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from core import *
from scipy.optimize import minimize
Cs=[load(id,'u') for id in ids]; Y=[Yu[:,:,i] for i in range(40)]
def bias(C,lb):
    w=np.exp(np.r_[0,lb]); B=C*w[None,:,None]; return B/B.sum(1,keepdims=True)
def fitM(i,lb): C,sg=Cs[i]; return atpc(bias(C,lb),sg,pcf(Y[i]))[0]
def fit_group(tr, iters=3):
    lb=np.zeros(9)
    for _ in range(iters):
        Ms=[fitM(i,lb*0) for i in tr]  # base matrices at sigma fitted WITH current bias
        Cb=[]; 
        for i in tr:
            C,sg=Cs[i]; _,s=atpc(bias(C,lb),sg,pcf(Y[i])); Cb.append(atsg(C/C.sum(1,keepdims=True),sg,s))
        f=lambda l: -sum((Y[i]*np.log(np.maximum(bias(M[:,:,None],l)[:,:,0],1e-6))).sum() for i,M in zip(tr,Cb))
        lb=minimize(f,lb,method='Nelder-Mead',options=dict(maxiter=4000,xatol=1e-4,fatol=1e-6)).x
    return lb
def metrics(Ms):
    PM=np.array([np.diag(M) for M in Ms]); PY=np.array([np.diag(y)/y.sum(1) for y in Y])
    dc=lambda A: A-A.mean(0)-A.mean(1,keepdims=True)+A.mean()
    G=np.mean(Ms,0); Gy=np.mean([y/y.sum(1,keepdims=True) for y in Y],0)
    hd=np.mean([hd_rows(y,M).mean() for y,M in zip(Y,Ms)])
    he=np.mean([np.nanmean([np.sqrt(max(1-np.sqrt((np.delete(y[r],r)/max(np.delete(y[r],r).sum(),1e-9))*(np.delete(M[r],r)/np.delete(M[r],r).sum())).sum(),0)) if np.delete(y[r],r).sum()>0 else np.nan for r in range(10)]) for y,M in zip(Y,Ms)])
    return dict(MAE=np.abs(PM.mean(0)-PY.mean(0)).mean(), r_in=np.mean([corr(a,b) for a,b in zip(PM,PY)]), shape_r=corr(dc(PM).ravel(),dc(PY).ravel()),
        rowHD=hd, errHD=he, k_t=G[3,7], s_t=G[5,7], k_z=G[3,9], colT=G[:,7].sum(), colZ=G[:,9].sum(), k=G[3,3], s=G[5,5])
fmt=lambda d: ' '.join(f'{k} {v:.3f}' for k,v in d.items())
print('base      ',fmt(metrics([fitM(i,np.zeros(9)) for i in range(40)])))
lbA=fit_group(range(40)); print('group bias (all):',np.round(np.r_[0,lbA],2))
print('in-sample ',fmt(metrics([fitM(i,lbA) for i in range(40)])))
Ms=[fitM(i,fit_group([j for j in range(40) if j!=i],2)) for i in range(40)]
print('LOO       ',fmt(metrics(Ms)))
Gy=np.mean([y/y.sum(1,keepdims=True) for y in Y],0); print('measured   k_t %.3f s_t %.3f k_z %.3f colT %.3f colZ %.3f k %.3f s %.3f'%(Gy[3,7],Gy[5,7],Gy[3,9],Gy[:,7].sum(),Gy[:,9].sum(),Gy[3,3],Gy[5,5]))
