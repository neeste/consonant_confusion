import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from core import *; from t1 import score, base
_,T0=score(base)
def rep(name,tr):
    r,T=score(tr); d=T[:,0]-T0[:,0]
    print(f"{name:28s} HD {r['hd']:.4f} dHD {d.mean():+.4f} (SE {d.std(ddof=1)/np.sqrt(len(d)):.4f}) better {r['better']:2d} bias {r['bias']:+.3f} ben {r['ben']:+.3f} r {r['r']:.2f} AUC {r['auc']:.3f}")
def mig(g,eps=0.01,alpha=0.,src='Mu'):
    def tr(y,Mu,Ma):
        pd=np.diag(y)/y.sum(1); e=(y-np.diag(np.diag(y))).astype(float)
        Me=Mu-np.diag(np.diag(Mu)); Me=Me/np.maximum(Me.sum(1,keepdims=True),1e-12)
        Ae=Ma-np.diag(np.diag(Ma)); Ae=Ae/np.maximum(Ae.sum(1,keepdims=True),1e-12)
        e=e+alpha*(Me if src=='Mu' else Ae)
        zz=e.sum(1)==0; e[zz]=GUe[zz]; e=e/e.sum(1,keepdims=True)
        R=((Ae+eps)/(Me+eps))**g; np.fill_diagonal(R,0); e=e*R; e=e/e.sum(1,keepdims=True)
        p1=il(lg(cl(pd))+lg(cl(np.diag(Ma)))-lg(cl(np.diag(Mu)))); P=e*(1-p1)[:,None]; np.fill_diagonal(P,p1); return P,p1
    return tr
for k in [0.5,0.75,1.25,1.5,2]: rep(f'logit change x{k}',lambda y,Mu,Ma,k=k: base(y,Mu,Ma,k))
for g in [0.5,1.0]:
    for eps in [0.003,0.01,0.03]: rep(f'migrate g{g} eps{eps}',mig(g,eps))
for a in [1,2,4]: rep(f'err prior Mu a{a}',mig(0,alpha=a))
for a in [1,2,4]: rep(f'err prior Ma a{a}',mig(0,alpha=a,src='Ma'))
for a in [1,2]: rep(f'prior Mu a{a}+migrate g1',mig(1,0.01,alpha=a))
