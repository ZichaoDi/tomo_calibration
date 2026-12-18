"""Plot the group-count effects and full-image examples from paired fits."""
import csv
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from scipy.io import loadmat

OUT=Path(__file__).resolve().parent/'single_image_smooth256'/'group_count'
OLD=OUT.parent/'adaptive_grid'
GS=[1,2,3,4,6,8,12,24]
ORDER=['Sequential','Interleaved']
INK='#182c40'
SLATE='#496278'
C=['#1c648a','#d2611c','#657e31']
plt.rcParams.update({'font.size':10, 'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.spines.left':False,'axes.spines.bottom':False,'axes.labelcolor':SLATE,
                     'axes.titlecolor':INK, 'xtick.color':SLATE,'ytick.color':SLATE,
                     'xtick.major.size':0,'ytick.major.size':0,'text.color':INK,
                     'axes.titleweight':'bold','legend.frameon':False,'font.family':'DejaVu Sans'})

def mean(q,col):
    return np.mean([float(r[col]) for r in q])

def style(ax,show=False):
    ax.set_xticks(range(len(GS)),GS)
    ax.set_xlim(-.24,len(GS)-.76)
    ax.yaxis.set_major_locator(MaxNLocator(5, min_n_ticks=3))
    ax.grid(axis='y',color='#dfe7ea',linewidth=.8)
    ax.axhline(0,color='#8498a5',lw=.9)
    ax.axvline(GS.index(6),ls=':',color='#92a1b0',lw=1.3)
    if show: ax.set_xlabel('Number of groups',labelpad=7)

def overview(data,common=False):
    fig,axes=plt.subplots(2,2,figsize=(11,7.45))
    fig.subplots_adjust(top=.765,left=.089,right=.973,wspace=.22,bottom=.14,hspace=.42)
    if common:
        title='Sensitivity to the final image solve'
        intro='Mean PSNR gain over no correction with each method of choosing the final image weight'
    else:
        title='How the number of registration groups affects reconstruction'
        intro='Mean change from the uncorrected image on the same scan   ·   64 × 64 Phantom and Brain   ·   2% noise'
    fig.text(.05,.955,title,ha='left',va='top',weight='bold',fontsize=17)
    fig.text(.05,.888,intro,ha='left',color=SLATE,fontsize=11)
    fig.legend(handles=[Line2D([],[],color=c,lw=2.1,marker=m,ms=5,label=label) for c,m,label in zip(C,['o','s'],ORDER)],
               loc='center left',bbox_to_anchor=(.04,.838),ncols=2)
    fig.text(.515,.838,'Dotted line marks the original six groups',va='center',color=SLATE)
    for row,(col,ylabel) in enumerate([('gain_psnr','PSNR gain (dB)'),('common_gain','PSNR gain (dB), common λ') if common else ('gain_ssim','SSIM gain')]):
        for j,kind in enumerate(['mixed','within']):
            ax=axes[row,j]
            style(ax, row==1)
            if j==0:ax.set_ylabel(ylabel,labelpad=8)
            for i,order in enumerate(ORDER):
                sub=[r for r in data if r['kind']==kind and r['acquisition']==order]
                yy=[mean([r for r in sub if int(r['G'])==g],col) for g in GS]
                ax.plot(range(len(GS)),yy,color=C[i],lw=2.2,marker=['o','s'][i],ms=5,zorder=4,markeredgecolor='white',markeredgewidth=.65)
                ax.margins(y=.14)
            heading=['Per-view and within-scan drift','Within-scan drift only'][j]
            tag=('Adaptive λ' if row==0 else 'Common λ') if common else ('PSNR' if row==0 else 'SSIM')
            ax.set_title(f'{heading}   /   {tag}',loc='left',fontsize=11,pad=9)
    fig.text(.05,.029,'One group forces zero deformation. Each point averages 36 mixed-drift or 12 within-scan-only cases per order.',
             color=SLATE,fontsize=9.5)
    fig.savefig(OUT/('final_weight.png' if common else 'effect.png'),dpi=165)
    plt.close(fig)

def cell_grid(data):
    fig,axes=plt.subplots(2,2,figsize=(12.6,7.7))
    fig.subplots_adjust(left=.13, right=.975, top=.797,bottom=.135,hspace=.55,wspace=.245)
    fig.text(.05,.962,'PSNR change relative to six registration groups',weight='bold',va='top',fontsize=18)
    fig.text(.05,.897,'Mean paired difference in dB at 2% noise   ·   Blue indicates higher PSNR, orange indicates lower PSNR',fontsize=11,color=SLATE)
    for row,kind in enumerate(['mixed','within']):
        for col,order in enumerate(ORDER):
            ax=axes[row,col]
            z=np.empty((3,len(GS)))
            for i,v in enumerate([24,48,96]):
                for j,g in enumerate(GS):
                    cell=[r for r in data if r['kind']==kind and r['acquisition']==order and int(r['G'])==g and int(r['views'])==v]
                    z[i,j]=mean(cell,'vs6_psnr') if cell else np.nan
            ax.imshow(z,cmap='RdBu',vmin=-1.6,vmax=1.6,aspect='auto')
            for (i,j),a in np.ndenumerate(z):
                if not np.isfinite(a): continue
                label='ref' if GS[j]==6 else f'{a:+.2f}'.replace('-','−')
                ax.text(j,i,label,ha='center',va='center',color=('white' if abs(a)>1.1 else INK),fontsize=10)
            title='Mixed drift' if row==0 else 'Within-scan only'
            ax.set_title(f'{order}   /   {title}',loc='left',fontsize=12,pad=11)
            ax.set_xticks(range(len(GS)),GS)
            ax.set_xlabel('Groups',labelpad=6)
            ax.set_yticks(range(3),['24 views','48 views','96 views'])
    fig.text(.05,.025,'One group gives no correction. Each cell averages 12 mixed or 4 within-scan-only cases. Colors saturate at ±1.6 dB.',
             fontsize=10,color=SLATE)
    fig.savefig(OUT/'view_counts.png',dpi=165)
    plt.close(fig)

def image_panel(data, field, within):
    kind='within' if within else 'mixed'
    q=[r for r in data if int(r['views'])==48 and r['kind']==kind and
       int(r['field'])==field and (within or int(r['bound'])==2)]
    if len(q)!=32:
        print('Missing gallery data',kind,field,len(q));return
    fig,axes=plt.subplots(4,9,figsize=(15,8.12))
    fig.subplots_adjust(left=.105,right=.985,top=.82,bottom=.1,hspace=.36,wspace=.036)
    desc='Within-scan drift only' if within else 'Per-view and within-scan drift'
    fig.text(.016,.965,f'{desc}    /    Field {field}',fontsize=18,weight='bold',va='top')
    bound='Bound 4, centered per view' if within else 'Bound 2'
    fig.text(.016,.897,f'{bound}     ·     48 views     ·     2% noise     ·     PSNR in dB  /  SSIM     ·     Common display range 0 to 1',fontsize=11,color=SLATE)
    for row in range(4):
        order=ORDER[row%2]; obj=['Phantom','Brain'][row//2]
        rec={int(r['G']):r for r in q if r['acquisition']==order and r['object']==obj}
        i=int(rec[1]['id'])
        original=loadmat(OLD/f'pair_{i:03d}.mat',simplify_cells=True)
        for j,g in enumerate([0]+GS):
            ax=axes[row,j]
            if g==0:
                im=original['truth']
                ax.set_ylabel(obj+'\n'+order,rotation=0,ha='right',va='center',labelpad=11,fontsize=10,weight='bold')
            else:
                if g in (1,6): im=original['base' if g==1 else 'warp']['img']
                else: im=loadmat(OUT/'fits'/f'id{i:03d}_g{g:02d}.mat',simplify_cells=True)['warp']['img']
                s=rec[g]
                ax.set_xlabel(f"{float(s['psnr']):.2f}  /  {float(s['ssim']):.3f}",fontsize=9.7,labelpad=4)
            ax.imshow(im,cmap='gray',vmin=0,vmax=1,interpolation='nearest')
            ax.set_xticks([]);ax.set_yticks([])
            if not row:
                title={0:'Truth',1:'Uncorrected'}.get(g,f'{g} groups')
                ax.set_title(title,pad=7,fontsize=11)
    fig.text(.017,.026,'All fits use the same measurements within a row. Each image is reconstructed again after freezing the deformation fields.',color=SLATE,fontsize=10)
    fig.savefig(OUT/f'{kind}_field{field}.png',dpi=155)
    plt.close(fig)

def stress_case(data):
    """An illustrative sensitivity check. Keep the fields identical down columns."""
    rec={int(r['G']):r for r in data if int(r['id'])==64}
    if not rec: return
    r=loadmat(OLD/'pair_064.mat',simplify_cells=True)
    t=loadmat(OLD/'noise_tv'/'tv_064.mat',simplify_cells=True)
    fig,axes=plt.subplots(2,len(GS),figsize=(14,5.7))
    fig.subplots_adjust(left=.112,right=.985,top=.72,bottom=.172,hspace=.44,wspace=.045)
    fig.text(.02,.953,'How the final image solve changes the result',fontsize=18,weight='bold',va='top')
    fig.text(.02,.856,'Case 64    /    Brain field 6    ·    24 interleaved views    ·    Bound 4    ·    2% noise    ·    PSNR in dB  /  SSIM',
             fontsize=11,color=SLATE)
    for j,g in enumerate(GS):
        if g in (1,6):
            m='base' if g==1 else 'warp'
            pair=[r[m]['img'],t[m]]
        else:
            f=loadmat(OUT/'fits'/f'id064_g{g:02d}.mat',simplify_cells=True)['warp']
            pair=[f['img'],f['matched']]
        for i,(ax,im,prefix) in enumerate(zip(axes[:,j],pair,['','common_'])):
            ax.imshow(im,cmap='gray',vmin=0,vmax=1,interpolation='nearest')
            ax.set_xticks([]);ax.set_yticks([])
            if i==0: ax.set_title('Uncorrected' if g==1 else f'{g} groups',fontsize=11,pad=8)
            if j==0: ax.set_ylabel(['Adaptive λ','Common λ'][i],rotation=0,ha='right',va='center',labelpad=11,weight='bold')
            ax.set_xlabel(f"{float(rec[g][prefix+'psnr']):.2f}  /  {float(rec[g][prefix+'ssim']):.3f}",fontsize=10,labelpad=5)
    fig.text(.02,.032,'The two rows use identical fitted fields in each column. The final TV weight, initialization and stopping rule differ. Display range 0 to 1.',
             color=SLATE,fontsize=10)
    fig.savefig(OUT/'case64.png',dpi=148)
    plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--preview',action='store_true',help='Check plot layout with the available rows')
    args=p.parse_args()
    with (OUT/('progress.csv' if args.preview else 'scores.csv')).open() as f:
        data=list(csv.DictReader(f))
    if not args.preview: assert len(data)==960
    overview(data)
    overview(data,True)
    cell_grid(data)
    stress_case(data)
    for field in (5,6):
        for within in (False,True):
            image_panel(data,field,within)
