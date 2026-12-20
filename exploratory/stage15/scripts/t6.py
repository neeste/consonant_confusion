# Personal-aid out-of-sample check of the error-ratio transform. Input: pa_counts.txt (id line then 10 rows).
import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from core import *
from t1 import base
P_ids=[];YP={}
L=[l.split() for l in open(sys.argv[1]) if l.strip()]
i=0
while i<len(L):
    id=L[i][0].replace('HP','HL'); YP[id]=np.array(L[i+1:i+11],float); P_ids.append(id); i+=11
def er(y,Mu,Ma):
    pd=np.diag(y)/y.sum(1); e=y-np.diag(np.diag(y)); zz=e.sum(1)==0; e[zz]=GUe[zz]; e=e/e.sum(1,keepdims=True)
    p1=np.clip(1-(1-pd)*np.clip((1-np.diag(Ma))/np.maximum(1-np.diag(Mu),1e-3),0,5),.005,.995); P=e*(1-p1)[:,None]; np.fill_diagonal(P,p1); return P,p1
def run(tr,cond):
    T=[];sv=[];yv=[];uc=[];eid=[]
    for id in P_ids:
        i=ids.index(id); y=Yu[:,:,i]; ya=YP[id] if cond=='p' else Ya[:,:,i]
        C,sg=load(id,'u'); CA,_=load(id,cond); Mu,s=atpc(C,sg,pcf(y)); Mu=atsg(C,sg,s); Ma=atsg(CA,sg,s); P,p1=tr(y,Mu,Ma)
        pd=np.diag(y)/y.sum(1); e=y-np.diag(np.diag(y)); zz=e.sum(1)==0; e[zz]=GUe[zz]; e=e/e.sum(1,keepdims=True); Pu=e*(1-pd)[:,None]; np.fill_diagonal(Pu,pd)
        T.append([hd_rows(ya,P).mean(),hd_rows(ya,Pu).mean(),pcf(ya)-p1.mean(),np.diag(Ma).mean()-np.diag(Mu).mean(),pcf(ya)-pcf(y)])
        na=ya.sum(1); yv+=list(((na-np.diag(ya))>=3)&(na>=9)); sv+=list(1-np.diag(P)); uc+=list(pd<=0.7); eid+=[len(T)-1]*10
    return np.array(T),np.array(sv),np.array(yv),np.array(uc),np.array(eid)
rng=np.random.default_rng(1)
for cond in ['p','a']:
    b=run(lambda y,Mu,Ma: base(y,Mu,Ma),cond); x=run(er,cond); n=len(P_ids); m=b[3]
    d=[]
    for _ in range(2000):
        s=rng.integers(0,n,n); k=np.concatenate([np.where((b[4]==e)&m)[0] for e in s]); d.append(auc(x[1][k],x[2][k])-auc(b[1][k],b[2][k]))
    for nm,r in [('logit (record)',b),('error ratio',x)]:
        T=r[0]; print(f"{cond} {nm:15s} n {n} HD {T[:,0].mean():.4f} (unaided {T[:,1].mean():.4f}) better {(T[:,0]<T[:,1]).sum()} bias {T[:,2].mean():+.3f} rmse {np.sqrt((T[:,2]**2).mean()):.3f} AUC {auc(r[1][m],r[2][m]):.3f}")
    dh=x[0][:,0]-b[0][:,0]; print(f"{cond} paired dHD {dh.mean():+.4f} SE {dh.std(ddof=1)/np.sqrt(n):.4f}  dAUC {auc(x[1][m],x[2][m])-auc(b[1][m],b[2][m]):+.3f} [{np.percentile(d,2.5):+.3f}, {np.percentile(d,97.5):+.3f}]")
