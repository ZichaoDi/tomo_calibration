"""Measure the value of chronological refinement on paired sequential scans."""
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from analyze_group_count import views_and_checks, OLD, ROOT, read, fits
from check_mu_grid import warp as warp_image
from analyze_mu_grid import ssim, rms, close

OUT=ROOT/'time_refinement'
VARIANTS=('split','smooth','both')
METHODS=('base','cubic','six','eight','plain',*VARIANTS)
LABELS=('Uncorrected','Explicit cubic','6 groups','8 groups','12 groups','Split only','Time penalty only','Split + time penalty')
SCHEDULE=np.repeat([3,6,12],[3,3,4])

def save(name,rows):
    with (OUT/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader(); w.writerows(rows)

def mat(i,name):
    return OUT/'fits'/f'id{i:03d}_{name}.mat'

def load(path):
    return loadmat(path,simplify_cells=True)

def check(i,method,case,other,A,seq,meta,replay):
    m=load(mat(i,method)); f=m['warp']
    assert m['id']==i and m['variant']==method and m['G']==12
    levels=SCHEDULE if method in ('split','both') else np.full(10,12)
    time=method in ('smooth','both')
    assert bool(m['temporal'])==time
    np.testing.assert_array_equal(m['levels'],levels)
    groups=m['groups'].T.astype(np.int64)-1
    np.testing.assert_array_equal(groups,seq.reshape(12,-1))
    x=case['truth'];y=case['y'];eta=case['eta'];h=f['history']
    close(f['images'][:,:,0],case['base']['images'][:,:,0],1e-6)
    close(m['weight'],other['weight'],1e-12)
    assert np.max(f['adjoint'])<1e-10
    assert np.max(np.diff(h[:,14:17],axis=1))<1e-9
    assert h[:,13].min()>0 and h[:,22].max()<=4+1e-8
    close(h[:,4],case['T']); close(f['lambda'],h[:,0])
    close(h[0,0],1e-5*len(y)/90,1e-14)
    assert np.all(h[:,0]>0)
    for k in range(1,10):
        a,b,t=h[k,2:5]
        l=h[k-1,0]
        p=l*abs((t-a)/(b-a)) if abs(b-a)>1e-12*np.linalg.norm(y) else l
        close(h[k,0],p if p>0 and np.isfinite(p) else l,1e-12)
    close(h[1:,3],h[:-1,7])
    c=f['C'].reshape(5,5,2,12,10,order='F')
    close(c.mean(axis=3),0)
    for k,g in enumerate(levels):
        tmp=f['C'][:,:,k].reshape(50,g,12//g)
        close(tmp,tmp.mean(axis=2,keepdims=True))
    space=sum((np.diff(c,axis=j)**2).sum(axis=(0,1,2,3)) for j in (0,1))
    temporal=(np.diff(c,axis=3)**2).sum(axis=(0,1,2,3))
    rough=space+(9*temporal if time else 0)
    S0=(960+550*int(time))/64
    scale=(550 if time else 528)*eta**2/y.size
    close(h[:,9],rough); close(h[:,8],np.r_[0,rough[:-1]])
    close(f['S0'],S0); close(f['mu0'],scale/S0,1e-12)
    close(f['mu'],scale/(S0+h[:,8]),1e-12)
    close(h[:,1],f['mu'],1e-12)
    close(h[:,16],.5*h[:,7]**2+h[:,0]*h[:,10]+.5*scale*np.log1p(rough/S0))
    B=np.maximum(0,1-np.abs(np.linspace(0,4,64)[:,None]-np.arange(5)))
    d=np.einsum('xi,yj,ijkg->xykg',B,B,c[...,-1],optimize=True)
    close(np.linalg.norm(d,axis=2).max(),h[-1,22])
    for im,score in [(f['img'],m['warm']),(f['matched'],m['common'])]:
        assert im.min()>=-1e-9 and np.all(np.isfinite(im))
        close(score[0],20*np.log10(x.max()/rms(im-x)))
        close(score[1],ssim(im,x))
    err=np.nan
    if replay:
        ims=np.stack([x,f['img'],f['matched']],axis=2)
        pred=np.empty((*y.shape,3))
        for j,rows in enumerate(groups):
            inds=(100*rows[:,None]+np.arange(100)).ravel()
            pred[rows]=(A[inds]@warp_image(ims,d[:,:,:,j])).reshape(-1,100,3)
        err=max(np.linalg.norm(pred[:,:,0]-m['transfer'])/np.linalg.norm(m['transfer']),
                abs(np.linalg.norm(pred[:,:,1]-y)/np.linalg.norm(y)-m['warm'][2]),
                abs(np.linalg.norm(pred[:,:,2]-y)/np.linalg.norm(y)-m['common'][2]))
        assert err<1e-8
    trace=[]
    for k,g in enumerate(levels):
        trace.append(dict(id=i,method=method,iteration=k+1,blocks=g,motion_parameters=50*(g-1),
                          image_lambda=h[k,0],mu=h[k,1],mu_ratio=h[k,1]/f['mu0'],
                          before=h[k,6]/eta,after=h[k,7]/eta,step=h[k,11],
                          spatial_energy=space[k],temporal_energy=temporal[k],peak=h[k,22],
                          max_adjoint_error=max(f['adjoint']),inner_iterations=int(h[k,5]),
                          image_psnr=20*np.log10(x.max()/rms(f['images'][:,:,k]-x))))
    row=metrics(meta,method,m['warm'],m['common'],np.linalg.norm(m['transfer']-case['clean'])/np.linalg.norm(case['clean']))
    return row,trace,dict(id=i,method=method,max_error=err,minimum_jacobian=h[:,13].min(),
                          max_adjoint_error=max(f['adjoint']),max_derivative_error=np.nanmax(f['derivative']),
                          accepted_steps=int(sum(h[:,11]>0)))

def metrics(meta,method,w,c,proj):
    return dict(**meta,method=method,psnr=w[0],ssim=w[1],relative_residual=w[2],
                common_psnr=c[0],common_ssim=c[1],projection_error=proj)

def pack(i,norm,prior,replay):
    r,t,A,seq,meta=views_and_checks(i,norm)
    assert meta['acquisition']=='Sequential'
    rows=[];trace=[];checks=[]
    for key,j in [('base',0),('cubic',1)]:
        f=r[key]
        rows.append(metrics(meta,key,f['warm'],t['scores'][j],np.linalg.norm(f['transfer']-r['clean'])/np.linalg.norm(r['clean'])))
    for name,g in [('six',6),('eight',8),('plain',12)]:
        a=prior[(i,g)]
        assert int(a['views'])==len(r['y']) and a['acquisition']=='Sequential'
        rows.append(metrics(meta,name,[float(a[k]) for k in ('psnr','ssim','residual')],
                            [float(a[k]) for k in ('common_psnr','common_ssim')],float(a['projection_error'])))
    for name in VARIANTS:
        row,series,err=check(i,name,r,t,A,seq,meta,replay)
        rows.append(row);trace.extend(series);checks.append(err)
    refs={r['method']:r.copy() for r in rows}
    for row in rows:
        for ref,z in refs.items():
            for k in ['psnr','ssim','common_psnr','common_ssim']:
                row[k+'_vs_'+ref]=row[k]-z[k]
    return rows,trace,checks

def summarize(rows):
    def v(k):
        return np.array([r[k] for r in rows])
    keys=['psnr','ssim','common_psnr','common_ssim','relative_residual','projection_error']
    ans=dict(n=len(rows),**{k:np.mean(v(k)) for k in keys})
    for ref in METHODS:
        for k in ('psnr','ssim','common_psnr','common_ssim'):
            name=k+'_vs_'+ref; z=v(name)
            ans[name]=np.mean(z)
            if k=='psnr':
                ans['median_'+name]=np.median(z)
                ans['wins_'+ref]=int(sum(z>1.e-8))
                ans['loss_gt_1_'+ref]=int(sum(z< -1))
    return ans

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--partial',action='store_true')
    p.add_argument('--skip-replay',action='store_true')
    args=p.parse_args()
    assert not args.skip_replay or args.partial
    norm=float(load(OLD/'inputs.mat')['normalizer'])
    if args.partial:
        # Recompute the available comparators without requiring the full group study.
        from analyze_group_count import audit
        prior={}
    else:
        prior={(int(r['id']),int(r['G'])):r for r in read(ROOT/'group_count'/'scores.csv')
               if r['acquisition']=='Sequential'}
    ids=[int(r['id']) for r in read(OLD/'design.csv') if r['order']=='1' and r['noise']=='2']
    assert len(ids)==60
    rows=[];trace=[];checks=[]
    for i in ids:
        if args.partial:
            if any(not mat(i,method).is_file() for method in VARIANTS):continue
            if any(not fits(i,g).is_file() for g in (8,12)):continue
            values=views_and_checks(i,norm)
            for g in (6,8,12):
                prior[(i,g)]=audit(i,g,*values,not args.skip_replay)
        group,history,stats=pack(i,norm,prior,not args.skip_replay)
        rows.extend(group); trace.extend(history); checks.extend(stats)
    print('Scans',len(rows)//len(METHODS),'fits',len(checks),'largest replay error',max((x['max_error'] for x in checks),default=None))
    summary=[];levels=[]
    for kind in ('mixed','within','null','motion'):
        sub=[r for r in rows if (r['kind']!='null' if kind=='motion' else r['kind']==kind)]
        if not sub:continue
        for m in METHODS:
            a=[r for r in sub if r['method']==m]
            u=dict(kind=kind,method=m,**summarize(a)); summary.append(u)
            print(kind,m,len(a),' '.join(f"{u[k]:.4f}" for k in ('psnr','ssim','common_psnr','common_ssim','psnr_vs_plain','median_psnr_vs_plain','psnr_vs_base')),u['wins_plain'],u['wins_base'])
            for fac in ('object','views','bound','field'):
                for val in sorted({r[fac] for r in a}):
                    levels.append(dict(kind=kind,method=m,factor=fac,level=val,**summarize([r for r in a if r[fac]==val])))
    if not args.partial:
        assert len(rows)==60*len(METHODS) and len(checks)==180 and len(trace)==1800
        for name,table in [('scores',rows),('summary',summary),('breakdown',levels),('iterations',trace),('audit',checks)]:
            save(name,table)
if __name__=='__main__':
    main()
