"""Independent ray and warp replay for the reduced-resolution study."""
import csv
import argparse
import numpy as np
from scipy.io import loadmat
from scipy.sparse import csr_matrix
from prepare_mu_grid import ROOT
from functools import lru_cache

def projector(nt,drift,norm):
    """Pixel units. Clip against the image, sort grid crossings and sum chord lengths."""
    n=64; ns=100
    t=np.arange(nt)[:,None]*np.pi/nt
    s=np.sin(t); c=np.cos(t)
    off=np.arange(ns)[None,:]-49.5+drift
    ox=(s*off).ravel()[:,None]; oy=(c*off).ravel()[:,None]
    vx=np.repeat(c,ns,axis=0); vy=np.repeat(-s,ns,axis=0)
    vx[abs(vx)<1e-14]=0; vy[abs(vy)<1e-14]=0
    grid=np.arange(n+1)-n/2
    pieces=[]
    for origin,v in [(ox,vx),(oy,vy)]:
        pieces.append(np.divide(grid-origin,v,where=v!=0,out=np.full((len(ox),n+1),np.inf)))
    cuts=np.sort(np.hstack(pieces),axis=1)
    left,right=cuts[:,:-1],cuts[:,1:]
    with np.errstate(invalid='ignore'):
        dur=right-left
    row,k=np.where(np.isfinite(right)&(dur>1e-11))
    mid=.5*(left[row,k]+right[row,k])
    x=np.floor(ox[row,0]+mid*vx[row,0]+32).astype(int)
    y=np.floor(oy[row,0]+mid*vy[row,0]+32).astype(int)
    keep=(x>=0)&(x<n)&(y>=0)&(y<n)
    return csr_matrix((dur[row[keep],k[keep]]*(.02/n/norm),(row[keep],y[keep]*n+x[keep])),shape=(nt*ns,n*n))

def warp(images,d):
    """Cubic convolution written as products of separable distance kernels."""
    def kernel(s):
        a=abs(s)
        return np.where(a<=1,1-2.5*a**2+1.5*a**3,np.where(a<2,2-4*a+2.5*a**2-.5*a**3,0.))
    y,x=np.indices((64,64))
    x=x+d[:,:,0]; y=y+d[:,:,1]
    out=np.zeros_like(images)
    for a in (-1,0,1,2):
        i=np.floor(y).astype(int)+a
        for b in (-1,0,1,2):
            j=np.floor(x).astype(int)+b
            valid=(i>=0)&(i<64)&(j>=0)&(j<64)
            z=(kernel(x-j)*kernel(y-i))[valid,None]
            out[valid]+=images[i[valid],j[valid]]*z
    return out.reshape(-1,images.shape[-1])

@lru_cache(maxsize=3)
def nominal(nt,norm):
    return projector(nt,0,norm)

def verify(r,norm):
    y=r['y']; nt=len(y); A=nominal(nt,norm)
    gt=r['truth']; e={}
    def err(a,b):
        return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-10))
    e['clean_error']=err(projector(nt,r['drift'],norm)@gt.ravel(),r['clean'].ravel())
    for m in ('base','cubic','warp'):
        fit=r[m]; ims=np.stack([gt,fit['img'],fit['matched']],axis=-1)
        if m=='warp':
            pred=np.zeros((*y.shape,3))
            # MATLAB packs small integer arrays into uint8 in the MAT file.
            for j,rows in enumerate(r['groups'].astype(np.intp).T-1):
                ij=(100*rows[:,None]+np.arange(100)).ravel()
                pred[rows]=(A[ij]@warp(ims,fit['d'][:,:,:,j])).reshape(-1,100,3)
        else:
            B=projector(nt,fit['u'],norm) if m=='cubic' else A
            pred=(B@ims.reshape(-1,3)).reshape(nt,100,3)
        e[m+'_transfer_error']=err(pred[:,:,0],fit['transfer'])
        e[m+'_residual_error']=float(max(abs(err(pred[:,:,i],y)-fit[k][2]) for i,k in [(1,'warm'),(2,'cold')]))
    assert max(e.values())<1e-7,(r['id'],e)
    return dict(id=r['id'],**e)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--ids',nargs='+',type=int)
    p.add_argument('--partial',action='store_true')
    args=p.parse_args()
    norm=float(loadmat(ROOT/'inputs.mat',simplify_cells=True)['normalizer'])
    paths=sorted(ROOT.glob('pair_[0-9][0-9][0-9].mat'))
    checks=[]
    if args.ids: paths=[ROOT/f'pair_{i:03d}.mat' for i in args.ids]
    if not (args.partial or args.ids): assert len(paths)==264
    for path in paths:
        checks.append(verify(loadmat(path,simplify_cells=True),norm))
    print('Replayed',len(checks),'pairs. Maximum discrepancy',max(max(list(s.values())[1:]) for s in checks))
    if not (args.partial or args.ids):
        with (ROOT/'replay.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=checks[0]); w.writeheader(); w.writerows(checks)
if __name__=='__main__': main()
