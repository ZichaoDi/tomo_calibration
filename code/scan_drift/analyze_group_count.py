"""Paired study of the time discretization in adaptive image registration."""
import argparse
import csv
import time
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from analyze_mu_grid import ssim, rms, close
from check_mu_grid import nominal, warp as warp_image

ROOT = Path(__file__).resolve().parent / 'single_image_smooth256'
OLD = ROOT / 'adaptive_grid'
OUT = ROOT / 'group_count'
G_VALUES = (1, 2, 3, 4, 6, 8, 12, 24)
ORDERS = ('Sequential', 'Interleaved')
NAMES = ('Phantom', 'Brain')

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))

def write(name, rows):
    with (OUT / (name + '.csv')).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)

def fits(i,g):
    return OUT/'fits'/f'id{i:03d}_g{g:02d}.mat'

def load(path):
    return loadmat(path, simplify_cells=True)

def views_and_checks(i, norm):
    r = load(OLD / f'pair_{i:03d}.mat')
    a = load(OLD / 'noise_tv' / f'tv_{i:03d}.mat')
    s = r['settings']
    assert r['id'] == i == a['id'] == s['id'] and s['noise']==2
    nt = s['views']
    order = ORDERS[s['order']-1]
    seq = np.arange(nt)
    if order == ORDERS[1]:
        seq = seq.reshape(-1,6).T.ravel()
    np.testing.assert_array_equal(r['groups'].T.ravel(),seq+1)
    A = nominal(nt, norm)
    close(a['weight'],r['eta'] * np.linalg.norm(A.data) / np.sqrt(nt*100*64**2),1e-12)
    y = r['y']
    close(np.linalg.norm(y-r['clean']),r['eta'])
    meta = dict(id=i,kind=s['kind'],acquisition=order,object=NAMES[s['object']-1],field=s['field'],
                bound=s['bound'],views=nt,noise=s['noise'])
    return r,a,A,seq,meta

def get_fit(i,g,r,a,seq):
    key = 'base' if g==1 else 'warp'
    if g in (1,6):
        f = r[key]
        return f,a[key],f['transfer'],f['warm'],np.r_[a['scores'][0 if g==1 else 2],a['residual'][0 if g==1 else 2]],False
    m = load(fits(i,g))
    assert i==m['id'] and g==m['G']
    np.testing.assert_array_equal(m['groups'].reshape(-1,order='F'),seq+1)
    close(m['weight'],a['weight'],1e-13)
    f = m['warp']
    return f,f['matched'],m['transfer'],m['warm'],m['common'],True

def fields_and_checks(f,g,eta,y):
    # Reconstruct each dense field directly from the final 5 x 5 control grid.
    if g==1:
        return None
    h = f['history']
    c = f['C'].reshape(5,5,2,g,10,order='F')
    close(c.mean(axis=3),0)
    S = sum((np.diff(c,axis=k)**2).sum(axis=(0,1,2,3)) for k in (0,1))
    close(S,h[:,9]); close(h[:,8],np.r_[0,S[:-1]])
    close(f['S0'],1.25*g)
    scale = 48*(g-1)*eta**2/y.size
    close(f['mu0'],scale/f['S0'],1e-12)
    close(f['mu'],scale/(f['S0']+h[:,8]),1e-12)
    close(h[:,1],f['mu'],1e-12)
    assert h[:,13].min()>0 and h[:,22].max()<4.000001
    assert np.max(f['adjoint'])<1e-10 and np.max(np.diff(h[:,14:17],axis=1))<1e-9
    B = np.maximum(0,1-np.abs(np.linspace(0,4,64)[:,None]-np.arange(5)[None,:]))
    d = np.einsum('xi,yj,ijkg->xykg',B,B,c[...,-1],optimize=True)
    if 'd' in f: close(d,f['d'])
    close(np.max(np.linalg.norm(d,axis=2)),h[-1,22])
    return d

def audit(i,g,r,a,A,seq,meta,replay):
    f,t,transfer,score,common,new = get_fit(i,g,r,a,seq)
    x = r['truth']; y = r['y']; nt = len(y); groups = seq.reshape(g,-1)
    h = f['history']
    close(h[:,4 if g>1 else 2],r['T'])
    close(f['lambda'][0],1e-5*nt/90,1e-14)
    assert np.isfinite(f['lambda']).all() and min(f['lambda'])>0
    for image,sc in [(f['img'],score),(t,common)]:
        assert image.min()>=-1e-9 and np.isfinite(image).all()
        close(sc[0],20*np.log10(x.max()/rms(image-x)))
        close(sc[1],ssim(image,x))
    d = fields_and_checks(f,g,r['eta'],y)
    # Rows are angle indices and columns are scan positions. Replay both
    # final reconstructions and the true image in the saved angle order.
    error = np.nan
    if replay:
        ims = np.stack((x,f['img'],t),axis=2)
        pred = np.empty((*y.shape,3))
        for j,rows in enumerate(groups):
            idx = (100*rows[:,None]+np.arange(100)).ravel()
            warped = ims.reshape(-1,3) if g==1 else warp_image(ims,d[:,:,:,j])
            pred[rows]=(A[idx]@warped).reshape(-1,100,3)
        error = max(np.linalg.norm(pred[:,:,0]-transfer)/np.linalg.norm(transfer),
                    abs(np.linalg.norm(pred[:,:,1]-y)/np.linalg.norm(y)-score[2]),
                    abs(np.linalg.norm(pred[:,:,2]-y)/np.linalg.norm(y)-common[2]))
        assert error<1e-8,(i,g,error)
    u = r['drift'][groups]
    # Scalar ray offsets in acquisition order, for interpretation only.
    spread = rms(u-u.mean(axis=1,keepdims=True))
    theta = np.pi*groups/nt
    two_min_eig = 1-np.abs(np.exp(2j*theta).mean(axis=1))
    b = r['base']['warm']; w = r['warp']['warm']; c = r['cubic']['warm']
    return dict(**meta,G=g,views_per_group=nt//g,motion_dof=50*(g-1),
        psnr=score[0],ssim=score[1],residual=score[2],gain_psnr=score[0]-b[0],gain_ssim=score[1]-b[1],
        vs6_psnr=score[0]-w[0],vs6_ssim=score[1]-w[1],vs_cubic_psnr=score[0]-c[0],
        vs_cubic_ssim=score[1]-c[1],common_psnr=common[0],common_ssim=common[1],
        common_gain=common[0]-a['scores'][0,0],common_vs6=common[0]-a['scores'][2,0],
        common_vs6_ssim=common[1]-a['scores'][2,1],lambda_end=f['lambda'][-1],common_lambda=a['weight'],
        mu0=f['mu0'] if g>1 else np.nan,mu_end=f['mu'][-1] if g>1 else np.nan,
        mu_ratio=f['mu'][-1]/f['mu0'] if g>1 else np.nan,within_group_rms=spread,
        angular_coverage=two_min_eig.mean(),deformation_rms=h[-1,12] if g>1 else 0,
        accepted_steps=int(sum(h[:,11]>0)) if g>1 else 0,peak_deformation=h[-1,22] if g>1 else 0,
        projection_error=np.linalg.norm(transfer-r['clean'])/np.linalg.norm(r['clean']),
        replay_error=error)

def summarize(q):
    def col(k): return np.array([u[k] for u in q])
    keys = ['psnr','ssim','gain_psnr','gain_ssim','vs6_psnr','vs6_ssim','vs_cubic_psnr','vs_cubic_ssim',
            'residual','common_psnr','common_ssim','common_gain','common_vs6','common_vs6_ssim',
            'within_group_rms','angular_coverage','deformation_rms','projection_error']
    return dict(n=len(q),**{k:np.mean(col(k)) for k in keys},
        median_vs6=np.median(col('vs6_psnr')),median_gain=np.median(col('gain_psnr')),
        median_mu_ratio=np.median(col('mu_ratio')),median_lambda=np.median(col('lambda_end')),
        wins_vs6=int(sum(col('vs6_psnr')>1e-8)),wins_ssim_vs6=int(sum(col('vs6_ssim')>1e-8)),
        wins_baseline=int(sum(col('gain_psnr')>1e-8)),loss_1db=int(sum(col('gain_psnr')<-1)),
        wins_cubic=int(sum(col('vs_cubic_psnr')>1e-8)),limited=int(sum(col('peak_deformation')>3.99)),
        stalled=int(sum(col('accepted_steps')<10)))

def aggregate(data):
    summary=[]; levels=[]
    for kind in ['mixed','within','null']:
        for acq in ['Both',*ORDERS]:
            for g in G_VALUES:
                q=[s for s in data if s['G']==g and s['kind']==kind and
                   (acq=='Both' or s['acquisition']==acq)]
                if not q: continue
                meta = dict(kind=kind,acquisition=acq,G=g)
                summary.append(dict(**meta,**summarize(q)))
                for factor in ['views','object','field','bound']:
                    for v in sorted(set(r[factor] for r in q)):
                        a = [r for r in q if r[factor]==v]
                        levels.append(dict(**meta,factor=factor,level=v,**summarize(a)))
    return summary,levels

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--partial',action='store_true',help='Check available complete scans without publishing tables')
    p.add_argument('--replay-partial',action='store_true',help='Also check the ray and warp calculations for available scans')
    p.add_argument('--follow',action='store_true',help='Audit completed scans as the MATLAB jobs finish')
    args=p.parse_args()
    if args.partial and args.follow: p.error('Choose either --partial or --follow')
    norm=float(load(OLD/'inputs.mat')['normalizer'])
    data=[]
    pending={int(s['id']) for s in read(OLD/'design.csv') if s['noise']=='2'}
    while pending:
        start=len(data)
        for i in sorted(pending):
            if (args.partial or args.follow) and any(not fits(i,g).is_file() for g in G_VALUES if g not in (1,6)): continue
            vals=views_and_checks(i,norm)
            for g in G_VALUES:
                data.append(audit(i,g,*vals,not args.partial or args.replay_partial))
            pending.remove(i)
        if not args.follow: break
        if start==len(data):
            time.sleep(12)
        else:
            print('Audited',len(data)//8,'complete scans',flush=True)
            write('progress',data)
    data.sort(key=lambda r:(r['id'],r['G']))
    print('Complete scans:',len(data)//8,flush=True)
    summary,levels=aggregate(data)
    for r in summary:
        if r['acquisition']=='Both' and r['kind']=='mixed':continue
        if r['acquisition']!='Both' and r['kind']!='mixed':continue
        print(r['kind'],r['acquisition'],r['G'],r['n'],
            ' '.join(f'{r[k]:.3f}' for k in ['psnr','ssim','vs6_psnr','common_vs6','median_vs6']))
    if not args.partial:
        assert len(data)==960 and len(summary)==72
        print('Largest replay difference',max(r['replay_error'] for r in data))
        write('scores',data); write('summary',summary); write('levels',levels)

if __name__=='__main__':
    main()
