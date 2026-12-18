"""Reproducible comparisons, using the saved unscaled reconstruction arrays."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.io import loadmat

ROOT=Path(__file__).resolve().parent/'single_image_smooth256'
OUT=ROOT/'time_refinement'
OLD=ROOT/'adaptive_grid'
INK='#172f45'; SLATE='#435d70'; PALETTE=['#1b6ea6','#168477','#b45118']
plt.rcParams.update({'text.color':INK,'axes.labelcolor':SLATE,'xtick.color':SLATE,'ytick.color':SLATE,
                     'axes.titlecolor':INK,'axes.titleweight':'bold','font.size':10,
                     'axes.spines.top':False,'axes.spines.bottom':False,'axes.spines.left':False,
                     'axes.spines.right':False,'ytick.major.size':0,'xtick.major.size':0})
def read(name):
    with (OUT/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

def model(i,m):
    if m in ['fine','nested','time','position']:
        return loadmat(OUT/'rays'/f'id{i:03d}_{m}.mat',simplify_cells=True)['f']
    if m=='plain':
        return loadmat(ROOT/'group_count'/'fits'/f'id{i:03d}_g12.mat',simplify_cells=True)['warp']
    return loadmat(OUT/'fits'/f'id{i:03d}_{m}.mat',simplify_cells=True)['warp']

def gallery(data,field):
    ids=[i for i in [121,125,169,173,161,165]]
    if field==6:ids=[i+2 for i in ids]
    entries=['truth','base','plain','split','smooth','both','fine','time','position','nested']
    names=['Truth','Uncorrected','12 groups','3 → 6 → 12','12 + penalty','Split + penalty','Direct 9 × 9','Refine time','Refine position','Refine both']
    fig,ax=plt.subplots(6,len(entries),figsize=(17.3,12.8))
    fig.subplots_adjust(left=.093,right=.989,top=.891,bottom=.062,wspace=.04,hspace=.295)
    fig.text(.018,.977,f'Sequential scans with 48 views   /   Field {field}',fontsize=18,weight='bold',va='top')
    fig.text(.018,.931,'Adaptive final images   ·   2% noise   ·   PSNR in dB  /  SSIM   ·   All panels use intensities from 0 to 1',fontsize=11,color=SLATE)
    labels=['Mixed drift','Within only','No drift']
    for u,i in enumerate(ids):
        r=loadmat(OLD/f'pair_{i:03d}.mat',simplify_cells=True)
        for v,m in enumerate(entries):
            a=ax[u,v]
            if m=='truth':
                im=r['truth']
                a.set_ylabel(['Phantom','Brain'][u%2]+'\n'+labels[u//2],rotation=0,ha='right',va='center',labelpad=11,weight='bold')
            else:
                im=r['base']['img'] if m=='base' else model(i,m)['img']
                row=data[i,m]
                a.set_xlabel(f"{float(row['psnr']):.2f}  /  {float(row['ssim']):.3f}",labelpad=4,fontsize=9.5)
            if u==0:a.set_title(names[v],fontsize=11,pad=9)
            a.imshow(im,cmap='gray',vmin=0,vmax=1,interpolation='nearest')
            a.set_xticks([]);a.set_yticks([])
    fig.text(.018,.012,'Mixed drift uses bound 2. Within-scan drift uses the bound-4 field centered by view. The penalty couples adjacent fields. The final four columns use scan coordinates.',
             fontsize=10,color=SLATE)
    fig.savefig(OUT/f'field{field}.png',dpi=144);plt.close(fig)

def effects(data,axes_only=False):
    fig,ax=plt.subplots(2,3,figsize=(13,7.65))
    fig.subplots_adjust(left=.072,right=.974,top=.735,bottom=.145,wspace=.255,hspace=.48)
    fig.text(.025,.959,'Does refining in acquisition order improve the image?',fontsize=18,weight='bold',va='top')
    fig.text(.025,.889,'Paired changes from the same model fitted directly at its finest level. A positive change favors refinement.',color=SLATE,fontsize=11)
    pairs=[('split','plain'),('both','smooth'),('nested','fine')]
    labels=['Image fields','Image fields + temporal smoothing','Scan positions']
    ticks=['Fields','Fields + time','Positions']
    if axes_only:
        pairs=[('time','fine'),('position','fine'),('nested','fine')]
        labels=['Time only','Position within scan only','Both axes']
        ticks=['Time','Position','Both axes']
    for j,(x,label) in enumerate(zip([.032,.233,.576],labels)):
        fig.text(x,.824,'●',color=PALETTE[j],fontsize=15)
        fig.text(x+.021,.827,label,fontsize=10.4)
    fig.text(.75,.827,'◆  Median     ○  Mean',color=SLATE,fontsize=10.4)
    for i,m in enumerate(['psnr','ssim']):
        for j,kind in enumerate(['mixed','within','null']):
            a=ax[i,j];keys=sorted(set(k for (k,t),v in data.items() if v['kind']==kind))
            if not i:a.set_title(['Mixed drift','Within-scan only','No drift'][j]+f'    (n = {len(keys)})',fontsize=12,pad=10)
            a.axhline(0,color='#8298a6',lw=1.1)
            a.grid(axis='y',color='#e7ecef',lw=.75)
            if not j:a.set_ylabel(['PSNR change (dB)','SSIM change'][i])
            rng=np.random.default_rng(38)
            for l,(variant,ref) in enumerate(pairs):
                delta=np.array([float(data[k,variant][m])-float(data[k,ref][m]) for k in keys])
                a.scatter(l+rng.uniform(-.17,.17,len(delta)),delta,s=22,alpha=.58,color=PALETTE[l],edgecolor='none',zorder=3)
                a.scatter(l-.08,np.median(delta),marker='D',color=INK,s=42,zorder=5,edgecolor='white',linewidth=.45)
                a.scatter(l+.08,np.mean(delta),marker='o',facecolor='white',s=48,zorder=5,edgecolor=INK,linewidth=1.25)
            a.set_xlim(-.5,2.5)
            a.set_xticks([0,1,2],ticks)
            a.tick_params(axis='x',pad=7)
            a.margins(y=.12)
    fig.text(.027,.033,'Each dot represents one sequential scan. All fits use 10 outer rounds and adaptive final TV. Vertical scales vary by panel.',color=SLATE,fontsize=10.5)
    fig.savefig(OUT/('axes.png' if axes_only else 'paired.png'),dpi=145)
    plt.close(fig)

def evolution(data):
    # Show the same object and field as the earlier 48-view example.
    i=125
    case=loadmat(OLD/f'pair_{i:03d}.mat',simplify_cells=True)
    def hat(m):return np.maximum(0,1-np.abs(np.linspace(0,8,m)[:,None]-np.arange(9)))
    T=hat(48);S=hat(100)
    fig,axes=plt.subplots(4,5,figsize=(14.5,8.65))
    fig.subplots_adjust(left=.121,right=.979,top=.811,bottom=.152,hspace=.26,wspace=.105)
    fig.text(.021,.964,'How the estimated scan positions change during refinement',fontsize=17,weight='bold',va='top')
    fig.text(.021,.895,'Brain field 5   ·   48 sequential views   ·   Bound 2   ·   2% noise   ·   Time runs down each map and scan position runs to the right',color=SLATE,fontsize=10.7)
    for row,m in enumerate(['fine','time','position','nested']):
        f=model(i,m)
        for j,k in enumerate([2,5,9,None,None]):
            ax=axes[row,j]
            if j==4:
                ax.imshow(f['img'],cmap='gray',vmin=0,vmax=1,interpolation='nearest')
                a=data[i,m]
                ax.set_xlabel(f"{float(a['psnr']):.2f} dB  /  {float(a['ssim']):.3f}",fontsize=9)
            else:
                u=case['drift'] if j==3 else T@f['C'][:,k].reshape(9,9,order='F')@S.T
                im=ax.imshow(u,cmap='RdBu_r',vmin=-2,vmax=2,interpolation='nearest',aspect='auto')
                if j<3:
                    g,h=f['levels'][k],f.get('scanLevels',f['levels'])[k]
                    ax.text(.035,.05,f'{g} × {h}',ha='left',va='bottom',transform=ax.transAxes,fontsize=9,
                            bbox=dict(boxstyle='round,pad=.17',facecolor='white',alpha=.90,edgecolor='none'))
            ax.set_xticks([]);ax.set_yticks([])
            if j==0:ax.set_ylabel(['Direct 9 × 9','Refine time','Refine position','Refine both'][row],rotation=0,
                                 ha='right',va='center',labelpad=9,weight='bold')
            if row==0:ax.set_title(['Round 3','Round 6','Round 10','True shifts','Final image'][j],fontsize=11,pad=9)
    bar=fig.colorbar(im,cax=fig.add_axes([.3,.073,.321,.015]),orientation='horizontal',extend='both',ticks=[-2,-1,0,1,2])
    bar.set_label('Signed displacement in scan steps')
    bar.outline.set_visible(False)
    fig.savefig(OUT/'evolution.png',dpi=145)
    plt.close(fig)

if __name__=='__main__':
    rows=read('all_scores')
    data={(int(r['id']),r['method']):r for r in rows}
    assert len(data)==720
    effects(data)
    effects(data,True)
    evolution(data)
    for field in [5,6]:gallery(data,field)
