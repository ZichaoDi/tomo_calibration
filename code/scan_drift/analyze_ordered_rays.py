"""Independently verify the scan-coordinate hierarchy and compare with image-space fits."""
from analyze_time_refinement import (np, argparse, OLD, OUT, read, load, save, close, rms, ssim,
                                     views_and_checks, metrics, METHODS, summarize)
from check_mu_grid import projector
RAY_METHODS=('fine','nested','time','position')
NAMES=(*METHODS,*RAY_METHODS)
RAYS=OUT/'rays'

def hat(m,n):
    return np.maximum(0,1-np.abs(np.linspace(0,n-1,m)[:,None]-np.arange(n)))

def center(d):
    return d-d.mean(axis=1,keepdims=True)

def audit(i,variant,r,t,seq,meta,norm):
    m=load(RAYS/f'id{i:03d}_{variant}.mat')
    assert i==m['id'] and variant==m['variant']
    np.testing.assert_array_equal(m['order'],seq+1)
    x=r['truth'];y=r['y'];nt,ns=y.shape;eta=r['eta']
    f=m['f'];h=f['history'];c=f['C'].reshape(9,9,10,order='F')
    close(f['images'][:,:,0],r['base']['images'][:,:,0],1e-6)
    close(h[:,4],r['T'])
    close(h[0,0],1e-5*nt/90,1e-12)
    close(m['weight'],t['weight'],1e-12)
    stages=np.repeat([3,5,9],[3,3,4])
    levels=stages if variant in ('nested','time') else np.full(10,9)
    scans=stages if variant in ('nested','position') else np.full(10,9)
    np.testing.assert_array_equal(f['levels'],levels)
    np.testing.assert_array_equal(f.get('scanLevels',f['levels']),scans)
    T=hat(nt,9); S=hat(ns,9)
    assert np.max(abs(c))<4+1e-9
    rough=sum((np.diff(c,axis=j)**2).sum(axis=(0,1)) for j in (0,1))
    close(h[:,9],rough);close(h[:,8],np.r_[0,rough[:-1]])
    close(f['S0'],144/64)
    scale=80*eta**2/y.size
    close(h[:,1],scale/(144/64+h[:,8]),1e-12)
    close(h[1:,3],h[:-1,7])
    assert np.all(h[:,0]>0) and np.all(h[:,13]>0)
    assert np.all(h[:,15]-h[:,14]<=1e-10)
    close(h[:,14],.5*(h[:,6]**2+h[:,1]*h[:,8]),1e-10)
    close(h[:,15],.5*(h[:,7]**2+h[:,1]*h[:,9]),1e-10)
    trace=[]
    for k,g in enumerate(levels):
        if k:
            a,b,targ=h[k,2:5]; l=h[k-1,0]
            v=l*abs((targ-a)/(b-a)) if abs(b-a)>1e-12*np.linalg.norm(y) else l
            close(h[k,0],v if v>0 and np.isfinite(v) else l,1e-12)
        # Restrict and prolong exactly on each nested lattice.
        gt,gs=g,scans[k]
        close(c[:,:,k],hat(9,gt)@c[::8//(gt-1),::8//(gs-1),k]@hat(9,gs).T)
        u=T@c[:,:,k]@S.T
        close(h[k,12],np.abs(u).max())
        close(h[k,13],(1+np.diff(u,axis=1)).min())
        trace.append(dict(id=i,method=variant,iteration=k+1,time_nodes=gt,scan_nodes=gs,parameters=gt*gs,
                          image_lambda=h[k,0],mu=h[k,1],step=h[k,10],inner=int(h[k,5]),
                          trial_count=int(h[k,11]),minimum_spacing=h[k,13],roughness=rough[k],
                          residual_before=h[k,6]/eta,residual_after=h[k,7]/eta,
                          image_psnr=20*np.log10(x.max()/rms(f['images'][:,:,k]-x))))
    close(u,f['u'][seq])
    A=projector(nt,f['u'],norm)
    pred=A@np.stack([x,f['img'],f['matched']],axis=-1).reshape(-1,3)
    err=np.linalg.norm(pred[:,0]-m['transfer'].ravel())/np.linalg.norm(m['transfer'])
    for j,(im,sc) in enumerate(((f['img'],m['warm']),(f['matched'],m['common'])),1):
        assert im.min()>=-1e-9 and np.isfinite(im).all()
        close(sc[0],20*np.log10(x.max()/rms(im-x)))
        close(sc[1],ssim(im,x))
        err=max(err,abs(np.linalg.norm(pred[:,j]-y.ravel())/np.linalg.norm(y)-sc[2]))
    assert err<1e-8
    residual=f['u']-r['drift']
    stats=dict(id=i,method=variant,max_error=err,minimum_spacing=h[:,13].min(),
               accepted_steps=int(sum(h[:,10]>0)),true_rmse=rms(r['drift']),fitted_error=rms(residual),
               true_within=rms(center(r['drift'])),within_error=rms(center(residual)),
               true_view=rms(r['drift'].mean(axis=1)),view_error=rms(residual.mean(axis=1)))
    return metrics(meta,variant,m['warm'],m['common'],np.linalg.norm(m['transfer']-r['clean'])/np.linalg.norm(r['clean'])),trace,stats

def add_contrasts(rows):
    refs={r['method']:r.copy() for r in rows}
    for row in rows:
        for ref,z in refs.items():
            for k in ('psnr','ssim','common_psnr','common_ssim'):
                row[k+'_vs_'+ref]=float(row[k])-float(z[k])

def summary(q):
    out=summarize(q)
    for ref in RAY_METHODS:
        for k in ['psnr','ssim','common_psnr','common_ssim']:
            name=k+'_vs_'+ref
            z=np.array([r[name] for r in q]);out[name]=np.mean(z)
            if k=='psnr':
                out['median_'+name]=np.median(z)
                out['wins_'+ref]=int(sum(z>1e-8))
                out['loss_gt_1_'+ref]=int(sum(z< -1))
    return out

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--partial',action='store_true')
    args=p.parse_args()
    norm=float(load(OLD/'inputs.mat')['normalizer'])
    ids=[int(r['id']) for r in read(OLD/'design.csv') if r['order']=='1' and r['noise']=='2']
    assert len(ids)==60
    rows=[];trace=[];checks=[]
    ref=read(OUT/'scores.csv') if not args.partial else []
    for i in ids:
        if args.partial and any(not (RAYS/f'id{i:03d}_{v}.mat').is_file() for v in RAY_METHODS): continue
        r,t,_,seq,meta=views_and_checks(i,norm)
        a=[]
        for row in ref:
            if int(row['id'])==i:
                v=dict(**meta,method=row['method'])
                for k in ['psnr','ssim','common_psnr','common_ssim','relative_residual','projection_error']:
                    v[k]=float(row[k])
                a.append(v)
        for name in RAY_METHODS:
            row,history,stats=audit(i,name,r,t,seq,meta,norm)
            a.append(row);trace.extend(history); checks.append(stats)
        add_contrasts(a);rows.extend(a)
    print('Scans',len(checks)//len(RAY_METHODS),'largest replay error',max((r['max_error'] for r in checks),default=None))
    if args.partial:return
    assert len(rows)==60*len(NAMES) and len(trace)==2400 and len(checks)==240
    means=[];levels=[]
    for kind in ['mixed','within','null','motion']:
        for m in NAMES:
            a=[r for r in rows if r['method']==m and (r['kind']!='null' if kind=='motion' else r['kind']==kind)]
            z=dict(kind=kind,method=m,**summary(a));means.append(z)
            print(kind,m,len(a),' '.join(f"{z[k]:.4f}" for k in ('psnr','ssim','common_psnr','common_ssim','psnr_vs_plain','psnr_vs_fine','psnr_vs_base')),z['wins_plain'],z['wins_base'])
            for fac in ['views','bound','object','field']:
                for val in sorted({r[fac] for r in a}):
                    levels.append(dict(kind=kind,method=m,factor=fac,level=val,**summary([r for r in a if r[fac]==val])))
    for key,a in [('all_scores',rows),('all_means',means),('all_levels',levels),('ray_iterations',trace),('ray_audit',checks)]:
        save(key,a)

if __name__=='__main__':
    main()
