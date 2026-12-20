import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); from core import *
# base reproduction + aided transform variants
def score(trans, v='base'):
    T=[];sv=[];su=[];yv=[];uc=[]
    for i,id in enumerate(ids):
        y=Yu[:,:,i]; ya=Ya[:,:,i]; C,sg=load(id,'u',v); CA,_=load(id,'a',v)
        Mu,s=atpc(C,sg,pcf(y)); Mu=atsg(C,sg,s); Ma=atsg(CA,sg,s)
        P,p1=trans(y,Mu,Ma)
        pd=np.diag(y)/y.sum(1); e=y-np.diag(np.diag(y)); zz=e.sum(1)==0; e[zz]=GUe[zz]; e=e/e.sum(1,keepdims=True)
        Pu0=e*(1-pd)[:,None]; np.fill_diagonal(Pu0,pd)
        T.append([hd_rows(ya,P).mean(),hd_rows(ya,Pu0).mean(),pcf(ya)-p1.mean(),np.diag(Ma).mean()-np.diag(Mu).mean(),pcf(ya)-pcf(y)])
        na=ya.sum(1); yv+=list(((na-np.diag(ya))>=3)&(na>=9)); sv+=list(1-np.diag(P)); su+=list(1-pd); uc+=list(pd<=0.7)
    T=np.array(T); uc=np.array(uc); sv=np.array(sv)[uc]; yv=np.array(yv)[uc]; su=np.array(su)[uc]
    return dict(hd=T[:,0].mean(),hdu=T[:,1].mean(),better=(T[:,0]<T[:,1]).sum(),bias=T[:,2].mean(),ben=T[:,3].mean(),benm=T[:,4].mean(),r=corr(T[:,3],T[:,4]),auc=auc(sv,yv),aucu=auc(su,yv)),T
def base(y,Mu,Ma,k=1.0):
    pd=np.diag(y)/y.sum(1); e=y-np.diag(np.diag(y)); zz=e.sum(1)==0; e[zz]=GUe[zz]; e=e/e.sum(1,keepdims=True)
    p1=il(lg(cl(pd))+k*(lg(cl(np.diag(Ma)))-lg(cl(np.diag(Mu))))); P=e*(1-p1)[:,None]; np.fill_diagonal(P,p1); return P,p1
if __name__=='__main__':
    r,_=score(base); print({k:round(v,4) for k,v in r.items()})
