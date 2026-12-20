import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from core import *; from t1 import score, base
import t1
def gen(fn):
    def tr(y,Mu,Ma):
        pd=np.diag(y)/y.sum(1); e=y-np.diag(np.diag(y)); zz=e.sum(1)==0; e[zz]=GUe[zz]; e=e/e.sum(1,keepdims=True)
        p1=np.clip(fn(pd,np.diag(Mu),np.diag(Ma)),0.005,0.995); P=e*(1-p1)[:,None]; np.fill_diagonal(P,p1); return P,p1
    return tr
# collect per-row predictions to do bootstrap of AUC
def rows(tr):
    sv=[];yv=[];uc=[];eid=[];H=[]
    for i,id in enumerate(ids):
        y=Yu[:,:,i]; ya=Ya[:,:,i]; C,sg=load(id,'u'); CA,_=load(id,'a')
        Mu,s=atpc(C,sg,pcf(y)); Mu=atsg(C,sg,s); Ma=atsg(CA,sg,s); P,p1=tr(y,Mu,Ma)
        na=ya.sum(1); pd=np.diag(y)/y.sum(1); yv+=list(((na-np.diag(ya))>=3)&(na>=9)); sv+=list(1-np.diag(P)); uc+=list(pd<=0.7); eid+=[i]*10; H.append(hd_rows(ya,P).mean())
    return np.array(sv),np.array(yv),np.array(uc),np.array(eid),np.array(H)
b=rows(lambda y,Mu,Ma: base(y,Mu,Ma))
rng=np.random.default_rng(1)
for cap in [2,3,5,10,1e9]:
    x=rows(gen(lambda p,u,a,cap=cap: 1-(1-p)*np.clip((1-a)/np.maximum(1-u,1e-3),0,cap)))
    d=[]
    for _ in range(2000):
        s=rng.integers(0,40,40); m=np.concatenate([np.where((b[3]==e)&b[2])[0] for e in s])
        d.append(auc(x[0][m],x[1][m])-auc(b[0][m],b[1][m]))
    m=b[2]; dh=x[4]-b[4]
    print(f"cap {cap:g}: AUC {auc(x[0][m],x[1][m]):.3f} dAUC [{np.percentile(d,2.5):+.3f}, {np.percentile(d,97.5):+.3f}]  HD {x[4].mean():.4f} dHD {dh.mean():+.4f} SE {dh.std(ddof=1)/np.sqrt(40):.4f}")
