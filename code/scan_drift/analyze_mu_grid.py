"""Audit the adaptive-mu simulations, tabulate paired contrasts and draw summaries."""
import argparse
import csv
from collections import defaultdict
import numpy as np
from scipy.io import loadmat
from scipy.ndimage import gaussian_filter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from prepare_mu_grid import ROOT
from check_mu_grid import nominal as nominal_operator

NAMES={'base':'Uncorrected','cubic':'Cubic','warp':'Registration'}
COLORS={'base':'#788896','cubic':'#a24d15','warp':'#007768'}
ORDERS=('Sequential','Interleaved')
def close(x,y,tol=1e-9):
    if not np.allclose(x,y,rtol=1e-8,atol=tol):
        raise ValueError(f'Maximum difference {np.max(np.abs(np.asarray(x)-y))}')
def rms(x):
    return np.sqrt(np.mean(np.square(x)))
def center(u):
    return u-u.mean(axis=1,keepdims=True)
def ssim(x,y):
    def filt(a):
        return gaussian_filter(a,1.5,mode='nearest',radius=5)
    a,b=filt(x),filt(y)
    local=(2*a*b+.01**2)*(2*(filt(x*y)-a*b)+.03**2)
    return np.mean(local/((a*a+b*b+.01**2)*(filt(x*x)-a*a+filt(y*y)-b*b+.03**2)))
def write(name,rows):
    with (ROOT/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def read(name):
    with (ROOT/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))
def audit_case(r,design,source,tv=None):
    s=r['settings']
    assert r['id']==s['id'] and {k:str(v) for k,v in s.items()}==design
    nt=int(s['views']);acq=ORDERS[s['order']-1]
    key=dict(id=r['id'],acquisition=acq,object=['Phantom','Brain'][s['object']-1],
             field=s['field'],kind=s['kind'],views=nt,measurements=100*nt,ratio=100*nt/4096,
             bound=s['bound'],noise=s['noise'],seed=r['seed'])
    x=r['truth']; y=r['y']; u=r['drift']; eta=r['eta']
    assert r['seed']==810000+100*s['object']+s['field'] and y.shape==(nt,100)
    assert r['acq']==['moving','interlaced'][s['order']-1]
    g=np.arange(nt).reshape(6,-1).T if acq==ORDERS[0] else np.arange(nt).reshape(-1,6)
    np.testing.assert_array_equal(g+1,r['groups'])
    raw=source['drift'][::96//nt,:,s['field']-5]*s['bound']/4
    if s['kind']=='within': raw=center(raw)
    close(u[g.ravel(order='F')],raw)
    close(source['objects'][:,:,s['object']-1],x)
    assert np.min(1+np.diff(u,axis=1))>0 and abs(u).max()<=s['bound']
    assert 0<=y.min()<=y.max()<=r['peak']+1e-12
    close(r['peak'],np.max(r['clean']))
    close(eta,np.linalg.norm(y-r['clean']))
    a=np.exp(-np.arange(-3,4)**2/2)
    z=np.array([np.convolve(v,a/a.sum(),mode='same') for v in y])
    T=eta*np.ones(10);T[1:6]=np.hypot(eta,.5*np.linalg.norm(z[:,2:]-z[:,:-2])*np.arange(5,0,-1)/5)
    close(T,r['T'])
    close(r['matchedLambda'],r['base']['lambda'][-1],1e-12)
    nominal=r['base']['transfer']; den=np.linalg.norm(nominal-r['clean'])
    key.update(true_max=abs(u).max(),true_total=rms(u),true_view=rms(u.mean(axis=1)),true_within=rms(center(u)),
               matched_lambda=r['matchedLambda'],eta=eta)
    if s['kind']=='null': assert den<1e-12
    else: assert den>1e-10
    if tv is not None:
        assert tv['id']==s['id']
        A=nominal_operator(nt,float(source['normalizer']))
        expected=eta*np.linalg.norm(A.data)/np.sqrt(y.size*x.size)
        close(tv['weight'],expected,1e-11)
        key['noise_lambda']=tv['weight']
    rows=[]; traj=[]; scan_key=key.copy()
    for m in NAMES:
        f=r[m]; h=f['history']; L=f['lambda']; warp=m=='warp'
        close(f['images'][:,:,0],r['base']['images'][:,:,0],1e-6)
        assert h.shape==(10,23 if warp else 6) and L.shape==(10,) and np.isfinite(L).all() and L.min()>0
        close(L[0],1e-5*nt/90,1e-14)
        close(h[:,4 if warp else 2],T)
        close(h[1:,3 if warp else 1],h[:-1,7 if warp else 5])
        assert np.isfinite(f['images']).all() and np.min(f['images'])>=-1e-9
        row=dict(**scan_key,method=m,seconds=r['seconds'][len(rows)],last_lambda=L[-1],last_iter=f['finalIter'])
        for field,metric,prefix in [('img','warm',''),('matched','cold','matched_')]:
            im=f[field];sc=f[metric]
            assert im.shape==(64,64) and im.min()>=-1e-9 and np.isfinite(im).all()
            close(sc[0],20*np.log10(x.max()/rms(im-x)),1e-8)
            close(sc[1],ssim(im,x),1e-8)
            row.update({prefix+'psnr':sc[0],prefix+'ssim':sc[1],prefix+'relative_residual':sc[2],
                        prefix+'max_intensity':im.max()})
        if tv is not None:
            im=tv[m]; sc=tv['scores'][len(rows)]
            close(sc[0],20*np.log10(x.max()/rms(im-x)))
            close(sc[1],ssim(im,x))
            assert im.shape==x.shape and im.min()>=-1e-9 and np.isfinite(im).all()
            row.update(noise_psnr=sc[0],noise_ssim=sc[1],noise_relative_residual=tv['residual'][len(rows)])
            key[m+'_noise_psnr']=sc[0]; key[m+'_noise_ssim']=sc[1]
        err=np.linalg.norm(f['transfer']-r['clean'])
        if den>1e-12: close(f['explained'],1-(err/den)**2)
        else: assert np.isnan(f['explained'])
        row.update(explained=f['explained'],projection_error=err/np.linalg.norm(r['clean']))
        if m=='cubic':
            close(f['U'][:,:,-1],f['u'])
            assert np.max(abs(f['U']))<=4+1e-8
            diff=f['u']-u
            key.update(cubic_total=rms(diff),cubic_view=rms(diff.mean(axis=1)),cubic_within=rms(center(diff)),
                       cubic_peak=abs(f['u']).max(),cubic_reversals=int(np.sum(1+np.diff(f['u'],axis=1)<=0)),
                       cubic_held=sum(rec['status']=='unbracketed' for rec in f['records']),
                       cubic_trials=sum(len(np.atleast_2d(rec['trials'])) for rec in f['records']),
                       cubic_changes=int(np.count_nonzero(np.diff(np.r_[.0003,f['mu']]))),
                       cubic_last=f['mu'][-1],cubic_ratio=f['mu'][-1]/.0003)
        if warp:
            scale=2*(5*5-1)*5*eta**2/y.size
            close(f['S0'],7.5)
            close(f['mu0'],scale/7.5)
            close(h[:,1],scale/(7.5+h[:,8]),1e-13)
            close(f['mu'],h[:,1])
            close(h[1:,8],h[:-1,9])
            close(f['C'].mean(axis=1),0)
            grid=f['C'].reshape(5,5,2,6,10,order='F')
            close(np.array([np.sum(np.diff(grid,axis=i)**2,axis=(0,1,2,3)) for i in [0,1]]).sum(axis=0),h[:,9])
            assert h[:,13].min()>0 and h[:,22].max()<=4.000001 and np.max(f['adjoint'])<1e-10
            assert np.max(np.diff(h[:,14:17],axis=1))<=1e-9
            close(h[:,15],.5*h[:,6]**2+L*h[:,10]+.5*scale*np.log1p(h[:,8]/7.5))
            close(h[:,16],.5*h[:,7]**2+L*h[:,10]+.5*scale*np.log1p(h[:,9]/7.5))
            key.update(warp_mu0=f['mu0'],warp_last=f['mu'][-1],warp_ratio=f['mu'][-1]/f['mu0'],
                       warp_steps=int((h[:,11]>0).sum()),warp_peak=h[-1,22],warp_rms=h[-1,12],
                       warp_min_jac=h[:,13].min(),warp_adjoint=f['adjoint'].max(),
                       warp_derivative=np.nanmax(f['derivative']))
        for k in range(10):
            if k:
                alpha,beta=h[k,2:4] if warp else h[k,:2]
                p=L[k-1]*abs((T[k]-alpha)/(beta-alpha)) if abs(beta-alpha)>1e-12*np.linalg.norm(y) else L[k-1]
                close(L[k],p if np.isfinite(p) and p>0 else L[k-1],1e-12)
            mu=ratio=weighted=rough=step=peak=np.nan; status='';n=0
            if m=='cubic':
                rec=f['records'][k];trial=np.atleast_2d(rec['trials']);n=len(trial)
                chosen=int(rec['chosen'])-1;status=rec['status'];mu=f['mu'][k];ratio=mu/.0003
                assert 1<=n<=6 and 0<=chosen<n and .00003<=mu<=.03
                close(trial[0,0],f['mu'][k-1] if k else .0003,1e-12)
                close(trial[chosen,0],mu,1e-12); close(trial[chosen,5],rec['weighted'])
                if status=='unbracketed': assert chosen==0
                else: assert chosen==np.argmin(abs(trial[:,5]-eta))
                weighted=rec['weighted']/eta; peak=np.max(abs(f['U'][:,:,k]))
            if warp:
                mu=f['mu'][k]; ratio=mu/f['mu0']; rough=h[k,9]; step=h[k,11]; peak=h[k,22]
            traj.append(dict(id=s['id'],method=m,round=k+1,image_lambda=L[k],mu=mu,mu_ratio=ratio,
                         image_iters=int(h[k,5 if warp else 3]),target=T[k]/eta,
                         residual=h[k,7 if warp else 5]/eta,psnr=20*np.log10(x.max()/rms(f['images'][:,:,k]-x)),
                         cubic_status=status,trial_count=n,weighted=weighted,warp_roughness=rough,step=step,peak=peak))
        rows.append(row)
    for row in rows:
        for metric in ('psnr','ssim','matched_psnr','matched_ssim','explained','projection_error','relative_residual'):
            key[row['method']+'_'+metric]=row[metric]
    for metric in ('psnr','ssim','matched_psnr','matched_ssim','explained'):
        key['delta_'+metric]=key['warp_'+metric]-key['cubic_'+metric]
    if tv is not None:
        for metric in ('noise_psnr','noise_ssim'):
            key['delta_'+metric]=key['warp_'+metric]-key['cubic_'+metric]
    return rows,key,traj


def vals(g,k):
    return np.array([v[k] for v in g],dtype=float)

def summarize(g):
    def avg(a): return float(np.mean(a))
    def mean(k): return avg(vals(g,k))
    d={'pairs':len(g)}
    for m in NAMES:
        for metric in ['psnr','ssim','matched_psnr','matched_ssim','projection_error','explained']:
            d[m+'_'+metric]=mean(m+'_'+metric)
    prefixes=['','matched_']
    if 'noise_lambda' in g[0]:
        prefixes.append('noise_')
        for m in NAMES:
            for metric in ['noise_psnr','noise_ssim']:
                d[m+'_'+metric]=mean(m+'_'+metric)
    for prefix in prefixes:
        for metric in ('psnr','ssim'):
            k=prefix+metric
            diff=vals(g,'delta_'+k)
            d['mean_delta_'+k]=avg(diff)
            d['median_delta_'+k]=np.median(diff)
            d['warp_wins_'+k]=int(sum(diff>0))
            d['cubic_wins_'+k]=int(sum(diff<0))
        for m in ['cubic','warp']:
            diff=vals(g,m+'_'+prefix+'psnr')-vals(g,'base_'+prefix+'psnr')
            d[m+'_'+prefix+'gain']=avg(diff)
            d[m+'_'+prefix+'over_base']=int(sum(diff>0))
            d[m+'_'+prefix+'lose_1db']=int(sum(diff < -1))
        d['warp_both_'+prefix+'wins']=int(sum((vals(g,'delta_'+prefix+'psnr')>0)&(vals(g,'delta_'+prefix+'ssim')>0)))
        d['cubic_both_'+prefix+'wins']=int(sum((vals(g,'delta_'+prefix+'psnr')<0)&(vals(g,'delta_'+prefix+'ssim')<0)))
    for k in ['true_total','true_view','true_within','cubic_total','cubic_view','cubic_within','warp_rms']:
        d[k]=mean(k)
    d['cubic_within_improves']=int(sum(vals(g,'cubic_within')<vals(g,'true_within')))
    d['cubic_reversed_cases']=int(sum(vals(g,'cubic_reversals')>0))
    d['warp_bound_cases']=int(sum(vals(g,'warp_peak')>3.999))
    d['warp_missed_steps']=int(sum(10-vals(g,'warp_steps')))
    d['cubic_unbracketed']=int(sum(vals(g,'cubic_held')))
    d['cubic_never_updated']=int(sum(vals(g,'cubic_changes')==0))
    d['cubic_update_rate']=mean('cubic_changes')/10
    for method in ['cubic','warp']:
        ratios=vals(g,method+'_ratio')
        d[method+'_median_mu_ratio']=np.median(ratios)
        d[method+'_q25_mu_ratio']=np.percentile(ratios,25)
        d[method+'_q75_mu_ratio']=np.percentile(ratios,75)
    return d

def collect(partial=False):
    cases=read('design')
    data=loadmat(ROOT/'inputs.mat',simplify_cells=True)
    pairs=[];results=[];trajectory=[];draws={}
    for s in cases:
        p=ROOT/f"pair_{int(s['id']):03d}.mat"
        if partial and not p.is_file():continue
        raw=loadmat(p,simplify_cells=True)
        tv=None if partial else loadmat(ROOT/'noise_tv'/f"tv_{int(s['id']):03d}.mat",simplify_cells=True)
        try: rows,item,traj=audit_case(raw,s,data,tv)
        except Exception:
            print('Failed on',p,flush=True); raise
        results.extend(rows);pairs.append(item);trajectory.extend(traj)
        # Check that the random perturbations at overlapping unsaturated
        # entries agree after scaling for peak and noise.
        obs=raw['y'];peak=raw['peak'];nt=item['views']
        key=(item['object'],item['field'])
        z=draws.setdefault(key,np.full((96,100),np.nan))[::96//nt]
        inside=(obs>0)&(obs<peak)
        noise=(obs-raw['clean'])/(item['noise']*.01*peak)
        overlap=inside&np.isfinite(z)
        if overlap.any():close(z[overlap],noise[overlap])
        z[inside]=noise[inside]
    if not partial:
        assert len(pairs)==len(cases)==264 and len(results)==792 and len(trajectory)==7920
        write('scores',results); write('pairs',pairs);write('iterations',trajectory)
    return pairs,trajectory

def pool(pairs):
    summary=[];cells=[];levels=[]
    for kind in ['mixed','null','within']:
        allkind=[p for p in pairs if p['kind']==kind]
        for order in ['Both',*ORDERS]:
            g=[p for p in allkind if order=='Both' or p['acquisition']==order]
            if not g: continue
            stats=summarize(g)
            summary.append(dict(kind=kind,acquisition=order,**stats))
            print(kind,order,len(g),*[f'{stats[k]:.4f}' for k in ['base_matched_psnr','cubic_matched_psnr','warp_matched_psnr',
                  'mean_delta_psnr','median_delta_matched_psnr','mean_delta_matched_ssim','cubic_update_rate','warp_median_mu_ratio']],flush=True)
            for k in ['views','bound','noise','object','field']:
                for level in sorted({s[k] for s in g}):
                    small=[v for v in g if v[k]==level]
                    levels.append(dict(kind=kind,acquisition=order,variable=k,level=level,**summarize(small)))
            if order=='Both': continue
            groups=defaultdict(list)
            for v in g: groups[(v['views'],v['bound'],v['noise'])].append(v)
            for (nt,b,n),grp in sorted(groups.items()):
                cells.append(dict(kind=kind,acquisition=order,views=nt,bound=b,noise=n,**summarize(grp)))
    return summary,levels,cells


def numbers(ax,z,cmap,vmin,vmax,spec):
    a=ax.imshow(z,cmap=cmap,vmin=vmin,vmax=vmax,aspect='auto')
    for (i,j),v in np.ndenumerate(z):
        rgb=a.cmap(a.norm(v))[:3]
        light=np.dot(rgb,[.2126,.7152,.0722])>.57
        ax.text(j,i,format(v,spec),ha='center',va='center',fontsize=10.7,
                color='#142937' if light else 'white',weight='medium')
    ax.set_xticks(range(3),['1%','2%','5%'])
    ax.set_yticks(range(3),['1','2','4'])
    ax.tick_params(length=0,pad=4,labelsize=10)
    for spine in ax.spines.values():spine.set_visible(False)
    ax.set_xticks([.5,1.5],minor=True);ax.set_yticks([.5,1.5],minor=True)
    ax.grid(which='minor',color='white',lw=1.1)
    ax.tick_params(which='minor',length=0)
    return a

def maps(cells,mode):
    from matplotlib.colors import LinearSegmentedColormap
    cmap=LinearSegmentedColormap.from_list('difference',['#9b4010','#efad71','#fcfbf5','#78c5be','#00635e'])
    if mode=='weights':
        title='How the adaptive motion weight behaved'
        subtitle='Cubic cells give the fraction of rounds with no bracket. Registration cells give the median final μ as a fraction of its starting value.'
        metrics=[('cubic_unbracketed','Cubic   /   Unbracketed rounds (%)','Oranges',0,100,'.0f'),
                 ('warp_median_mu_ratio','Registration   /   Final μ as % of initial μ','BuGn',0,100,'.0f')]
        foot='Each cell contains four scans. The cubic rule tests up to six weights in a round. The registration update depends on the field roughness.'
    else:
        prefix={'matched':'matched_','adaptive':'','noise':'noise_'}[mode]
        title='Image registration minus cubic calibration'
        subtitle={'matched':'Matched final TV solve','adaptive':'Final adaptive TV solve','noise':'Noise-scaled final TV solve'}[mode]+'    •    Teal favors registration. Orange favors cubic. Each cell averages four paired scans.'
        metrics=[('mean_delta_'+prefix+'psnr','PSNR difference (dB)',cmap,-1.5,1.5,'+.2f'),
                 ('mean_delta_'+prefix+'ssim','SSIM difference',cmap,-.10,.10,'+.3f')]
        foot='Mixed drift only. Colors saturate at ±1.5 dB and ±0.10 SSIM. Labels show the actual mean differences. Each view has 100 scan positions.'
    fig,axes=plt.subplots(4,3,figsize=(11.4,10.1))
    fig.subplots_adjust(left=.153,right=.98,bottom=.085,top=.83,wspace=.15,hspace=.77)
    fig.suptitle(title,x=.042,y=.992,fontsize=18,weight='bold',ha='left',color='#172f44')
    fig.text(.043,.938,subtitle,fontsize=10.1,color='#476076')
    rows={(v['acquisition'],v['views'],v['bound'],v['noise']):v for v in cells if v['kind']=='mixed'}
    for t,(k,name,palette,lo,hi,spec) in enumerate(metrics):
        for a,order in enumerate(ORDERS):
            for j,nt in enumerate((24,48,96)):
                ax=axes[2*t+a,j]
                arr=np.zeros((3,3))
                for i,bound in enumerate([1,2,4]):
                    for l,noise in enumerate([1,2,5]):
                        row=rows[order,nt,bound,noise]
                        arr[i,l]=row[k]*(100/(10*row['pairs']) if k=='cubic_unbracketed' else 100 if mode=='weights' else 1)
                numbers(ax,arr,palette,lo,hi,spec)
                if not a: ax.set_title(f'{nt} views',weight='bold',fontsize=11.5,pad=7,color='#17344b')
                if j==0:
                    ax.text(-.14,.5,order,transform=ax.transAxes,ha='right',va='center',weight='bold',fontsize=11,color='#17344b')
                if a and t: ax.set_xlabel('Noise level',labelpad=4,color='#355265')
    for t,(_,name,*_) in enumerate(metrics):
        fig.text(.042,.895-.424*t,name,ha='left',fontsize=13,color='#172f44',weight='bold')
    fig.text(.042,.014,'Rows within each grid give the drift bound in scan steps. '+foot,fontsize=8.6,color='#476076')
    fig.savefig(ROOT/f'{mode}.png',dpi=155,bbox_inches='tight',pad_inches=.12);plt.close(fig)

def galleries():
    # Use the center of the design for a comparison chosen without quality scores.
    mid=[x for x in read('design') if x['kind']=='mixed' and int(x['views'])==48 and
         int(x['bound'])==2 and int(x['noise'])==2]
    mid.sort(key=lambda x:(x['order'],x['object'],x['field']))
    for order,name in enumerate(ORDERS,1):
        fig,ax=plt.subplots(4,6,figsize=(12.9,9.6))
        fig.subplots_adjust(left=.058,right=.995,bottom=.05,top=.865,wspace=.035,hspace=.19)
        fig.suptitle(f'{name}  /  48 views, drift bound 2, noise 2%',x=.057,y=.988,ha='left',fontsize=17,weight='bold',color='#183449')
        fig.text(.058,.932,'PSNR in dB  /  SSIM     •     Display range 0 to 1     •     Identical data within each row',color='#40566c',fontsize=11)
        for i,row in enumerate(s for s in mid if int(s['order'])==order):
            r=loadmat(ROOT/f"pair_{int(row['id']):03d}.mat",simplify_cells=True)
            cases=[('base','cold','Uncorrected'),('cubic','cold','Cubic'),('warp','cold','Registration'),
                   ('cubic','warm','Cubic'),('warp','warm','Registration')]
            for j,(m,s,title) in enumerate([('truth','','Reference')]+cases):
                a=ax[i,j];a.set_xticks([]);a.set_yticks([])
                if j==0:
                    v=r['truth']
                    a.set_ylabel(('Phantom' if int(row['object'])==1 else 'Brain')+' '+row['field'],weight='bold',fontsize=11,color='#183449')
                else:
                    v=r[m]['matched' if s=='cold' else 'img'];sc=r[m][s]
                    a.set_xlabel(f'{sc[0]:.2f}   /   {sc[1]:.4f}',color=COLORS[m],fontsize=10,labelpad=3)
                if i==0:a.set_title(title,fontsize=11,weight='bold',color=COLORS.get(m,'#183449'))
                a.imshow(v,cmap='gray',vmin=0,vmax=1,interpolation='nearest')
                for sp in a.spines.values():sp.set_visible(False)
        for left,right,t in [(1,3,'Matched final TV'),(4,5,'Adaptive final TV')]:
            l=ax[0,left].get_position().x0;h=ax[0,right].get_position().x1
            fig.text((l+h)/2,.896,t,ha='center',fontsize=11,color='#364e60',weight='bold')
        fig.savefig(ROOT/(name.lower()+'_images.png'),dpi=140,bbox_inches='tight');plt.close(fig)

def progression(pairs,tr):
    byid={p['id']:p for p in pairs if p['kind']=='mixed'}
    means=[]
    fig,axes=plt.subplots(2,3,figsize=(12,7.8),sharex=True,sharey='row')
    fig.subplots_adjust(left=.09,right=.98,bottom=.115,top=.82,wspace=.12,hspace=.32)
    fig.suptitle('How the motion weights change during reconstruction',ha='left',x=.055,
        y=.989,fontsize=17,weight='bold',color='#19374e')
    fig.text(.055,.925,'Median μ relative to its starting value. Bands span the 25th to 75th percentiles. Each line includes 72 paired scans.',fontsize=10.8,color='#40566c')
    for i,m in enumerate(['cubic','warp']):
        for j,(group,levels) in enumerate([('views',[24,48,96]),('bound',[1,2,4]),('noise',[1,2,5])]):
            ax=axes[i,j]
            for level,color,style in zip(levels,['#1a6197','#997025','#87305c'],['o','s','^']):
                ids={p['id'] for p in byid.values() if p[group]==level}
                assert len(ids)==72
                rows=[s for s in tr if s['id'] in ids and s['method']==m]
                matrix=np.array([[s['mu_ratio'] for s in rows if s['round']==k] for k in range(1,11)])
                q=np.percentile(matrix,[25,50,75],axis=1);x=np.arange(11)
                for k in range(10):
                    means.append(dict(method=m,variable=group,level=level,round=k+1,count=len(ids),
                        q25=q[0,k],median=q[1,k],q75=q[2,k]))
                lo,mid,hi=np.column_stack((np.ones(3),q))
                ax.fill_between(x,lo,hi,alpha=.10,color=color,linewidth=0)
                ax.plot(x,mid,marker=style,ms=3.8,color=color,label=str(level)+('%' if group=='noise' else ''),lw=1.7)
            ax.set_yscale('log');ax.axhline(1,color='#213748',lw=.75,ls='--',zorder=0)
            ax.set_xticks(np.arange(0,11,2));ax.grid(axis='y',alpha=.19)
            ax.spines[['top','right']].set_visible(False)
            if i==0:
                ax.set_title(['Views','Drift bound (steps)','Noise'][j],color='#19374e',fontsize=12,weight='bold',pad=24)
                ax.legend(loc='lower center',bbox_to_anchor=(.5,.986),ncol=3,handlelength=1,columnspacing=1.2,frameon=False)
            else:ax.set_xlabel('Outer round')
            if j==0: ax.set_ylabel(NAMES[m]+'     μ / μ₀',weight='bold',labelpad=9,color='#19374e')
    fig.text(.055,.021,'Round 0 gives the starting value. A flat median can hide changes in individual scans. The methods use different starting values and penalty models.',fontsize=9.5,color='#40566c')
    fig.savefig(ROOT/'progression.png',dpi=155,bbox_inches='tight');plt.close(fig)
    write('weight_quantiles',means)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--partial',action='store_true',help='Check available data without publishing tables')
    args=parser.parse_args()
    pairs,trajectory=collect(args.partial)
    summary,levels,cells=pool(pairs)
    if args.partial:return
    assert len(cells)==66 and all(row['pairs']==4 for row in cells)
    write('summary',summary);write('levels',levels);write('cells',cells)
    for name in ['matched','adaptive','weights','noise']:maps(cells,name)
    progression(pairs,trajectory)
    galleries()
if __name__=='__main__':main()
