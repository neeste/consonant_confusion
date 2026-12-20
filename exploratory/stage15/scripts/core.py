import os, numpy as np, scipy.io as sio
from scipy.stats import rankdata
# QV_DATA: folder with s6_data.mat and sess_ccm.mat (template/data_current). QV_RUNS: unpacked stage 14 pbv_runs.tgz.
D=os.environ.get('QV_DATA','data_current')+'/'
RUNS=os.environ.get('QV_RUNS','pbv_runs')
E=sio.loadmat(D+'s6_data.mat',simplify_cells=True)['E']
CS=sio.loadmat(D+'sess_ccm.mat',simplify_cells=True); SID=list(CS['ids'])
ids=list(E['id']); Yu=E['Yu']; Ya=E['Ya']; GU=E['GU']
def featF(p):
    V=np.array([1,1,1,0,1,0,0,0,1,1]);M=np.array([0,0,0,0,2,1,1,0,1,1]);P=np.array([0,1,2,2,1,1,2,1,0,1]);F=np.zeros((10,10))
    for a in range(10):
        dv=V!=V[a];dm=M!=M[a];dp=P!=P[a]
        for x,o in enumerate([dv&~dm&~dp,dm&~dv&~dp,dp&~dv&~dm]):
            if o.any(): F[a,o]+=p[x]/o.sum()
        F[a,a]=1-F[a].sum()
    return F
FF=featF([0.02,0,0.02])
def load(id,c,v='base'):
    L=sio.loadmat(f'{RUNS}/pbv_{id}_{c}_{v}.mat',simplify_cells=True); C=L['CM'].astype(float)
    C=np.stack([C[:,:,k]@FF for k in range(C.shape[2])],2); return C,np.atleast_1d(L['sigma']).astype(float)
pcf=lambda M: np.trace(M)/M.sum()
def atpc(C,sg,t):
    ns=len(sg);p=np.array([pcf(C[:,:,k]) for k in range(ns)])
    if t>=p[0]: k,w=0,0.
    elif t<=p[-1]: k,w=ns-2,1.
    else: k=np.where(p>=t)[0][-1]; w=(p[k]-t)/(p[k]-p[k+1])
    M=(1-w)*C[:,:,k]+w*C[:,:,k+1]; return M/M.sum(1,keepdims=True), sg[k]+w*(sg[k+1]-sg[k])
def atsg(C,sg,s):
    s=min(max(s,sg[0]),sg[-1]); k=min(np.where(sg<=s)[0][-1],len(sg)-2); w=(s-sg[k])/(sg[k+1]-sg[k])
    M=(1-w)*C[:,:,k]+w*C[:,:,k+1]; return M/M.sum(1,keepdims=True)
def hd_rows(A,B):
    p=A/A.sum(1,keepdims=True); q=B/B.sum(1,keepdims=True); return np.sqrt(np.maximum(1-np.sqrt(p*q).sum(1),0))
lg=lambda p: np.log(p/(1-p)); il=lambda x:1/(1+np.exp(-x)); cl=lambda p: np.clip(p,.005,.995)
GUe=GU-np.diag(np.diag(GU)); GUe=GUe/GUe.sum(1,keepdims=True)
def auc(s,y):
    y=np.asarray(y,bool); r=rankdata(s); n1=y.sum(); n0=(~y).sum(); return (r[y].sum()-n1*(n1+1)/2)/(n1*n0)
def corr(a,b): return np.corrcoef(a,b)[0,1]
