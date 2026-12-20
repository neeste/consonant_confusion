import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from core import *; from t1 import score, base
from scipy.stats import norm
_,T0=score(base)
def rep(name,tr):
    r,T=score(tr); d=T[:,0]-T0[:,0]
    print(f"{name:30s} HD {r['hd']:.4f} dHD {d.mean():+.4f} (SE {d.std(ddof=1)/np.sqrt(len(d)):.4f}) better {r['better']:2d} bias {r['bias']:+.3f} rmse {np.sqrt((T[:,2]**2).mean()):.3f} AUC {r['auc']:.3f}"); return T
def gen(fn):
    def tr(y,Mu,Ma):
        pd=np.diag(y)/y.sum(1); e=y-np.diag(np.diag(y)); zz=e.sum(1)==0; e[zz]=GUe[zz]; e=e/e.sum(1,keepdims=True)
        p1=np.clip(fn(pd,np.diag(Mu),np.diag(Ma)),0.005,0.995); P=e*(1-p1)[:,None]; np.fill_diagonal(P,p1); return P,p1
    return tr
rep('additive prob',gen(lambda p,u,a: p+(a-u)))
rep('probit',gen(lambda p,u,a: norm.cdf(norm.ppf(cl(p))+norm.ppf(cl(a))-norm.ppf(cl(u)))))
# error-rate ratio: q_a = q_u * (1-a)/(1-u)
rep('error ratio',gen(lambda p,u,a: 1-(1-p)*np.clip((1-a)/np.maximum(1-u,1e-3),0,5)))
# 'shrunk measured' logit: measured pd shrunk 5 trials toward model, then logit change (kdiag analog)
def kd(kap,k=1.0):
    def f(p,u,a): pp=(p*20+kap*u)/(20+kap); return il(lg(cl(pp))+k*(lg(cl(a))-lg(cl(u))))
    return f
rep('kdiag5',gen(kd(5))); rep('kdiag5 + x1.5',gen(kd(5,1.5)))
# LOO choice of k over grid for logit
ks=np.arange(0.5,2.51,0.25); TT={k:score(lambda y,Mu,Ma,k=k: base(y,Mu,Ma,k))[1] for k in ks}
H=np.array([TT[k][:,0] for k in ks]); ch=[ks[np.argmin(np.delete(H,i,1).mean(1))] for i in range(40)]
print('LOO chosen k:',sorted(set(ch)), 'LOO HD',np.mean([TT[c][i,0] for i,c in enumerate(ch)]))
