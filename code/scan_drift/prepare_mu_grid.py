"""Create new smooth fields and a balanced design before fitting."""
import csv
from pathlib import Path
import numpy as np
from scipy.io import savemat, loadmat
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter

HERE=Path(__file__).resolve().parent
OUT=HERE/'single_image_smooth256'
N_VIEW,N_SCAN=90,374


def make_field(seed: int, bound: int, target: float) -> tuple[np.ndarray, np.ndarray, int]:
    rng = np.random.default_rng(92101+seed)
    j = np.arange(N_SCAN)+.5
    basis = np.stack([np.cos(np.pi*k*j/N_SCAN) for k in range(1, 6)], axis=1)
    basis -= basis.mean(axis=0)
    target_p = .42*bound
    target_u = np.sqrt(target**2-target_p**2)
    weights = np.array([1., .55, .32, .18, .1])
    for trial in range(1, 1001):
        p = gaussian_filter(rng.normal(size=N_VIEW), 11, mode="reflect")
        p -= p.mean()
        p *= target_p/np.sqrt(np.mean(p**2))
        coefficients = gaussian_filter(rng.normal(size=(N_VIEW, 5)),
                                       (11, 0), mode="reflect")*weights
        u = coefficients@basis.T
        u *= target_u/np.sqrt(np.mean(u**2))
        field = p[:, None]+u
        if (np.max(np.abs(u)) <= .58*bound and
                np.max(np.abs(field)) <= .98*bound and
                np.min(1+np.diff(field, axis=1)) >= .3):
            assert abs(np.sqrt(np.mean(field**2))-target) < 1e-8
            return field, u, trial
    raise RuntimeError(f"Could not generate feasible field seed {seed}, bound {bound}")


ROOT=OUT/'adaptive_grid'
VIEWS=(24,48,96)
def prepare():
    ROOT.mkdir(parents=True,exist_ok=True)
    # Preserve MATLAB's memory order during block averaging. Roundoff
    # can change which trial the adaptive displacement update accepts.
    fixtures=HERE/'fixtures'/'manuscript'
    cases=[loadmat(fixtures/f'case_{i}.mat',simplify_cells=True) for i in (334,344)]
    full=np.stack([np.asfortranarray(case['truth']) for case in cases],axis=2)
    norm=float(cases[0]['normalizer'])
    assert norm==cases[1]['normalizer']
    # Original RMS target in scan steps, before field interpolation.
    target=1.93692374010297
    np.testing.assert_allclose(np.sqrt(np.mean(cases[0]['driftGT']**2)),target)
    objects=full.reshape(64,4,64,4,2).mean(axis=(1,3))
    high=[]; new=[]
    for seed in (5,6):
        field,_,trial=make_field(seed,4,target)
        high.append(field)
        a=PchipInterpolator(np.arange(90),field,axis=0)(np.arange(96)*90/96)
        z=PchipInterpolator(np.arange(374),a,axis=1)(np.linspace(0,373,100))
        print(seed,trial,abs(z).max(),(1+np.diff(z,axis=1)).min())
        assert abs(z).max()<4 and (1+np.diff(z,axis=1)).min()>0.3
        new.append(z)
    # Verify the simulation independently, then use the archived doubles
    # so that differences in reduction order cannot alter the fit.
    with np.load(HERE/'fixtures'/'grid.npz',allow_pickle=False) as ref:
        np.testing.assert_allclose(objects,ref['objects'],rtol=1e-12,atol=1e-14)
        np.testing.assert_allclose(np.stack(new,axis=2),ref['drift'],rtol=1e-12,atol=1e-14)
        data=dict(objects=ref['objects'],drift=ref['drift'],original=full,
                  sourceDrift=np.stack(high,axis=2),normalizer=norm)
    path=ROOT/'inputs.mat'
    if path.exists():
        check=loadmat(path)
        for k in data: np.testing.assert_allclose(data[k],check[k],rtol=1e-12,atol=1e-14)
    else: savemat(path,data)
    rows=[]
    for v in VIEWS:
        for b,noise,kind in [(b,q,'mixed') for b in [1,2,4] for q in [1,2,5]]+[(0,2,'null'),(4,2,'within')]:
            for obj in [1,2]:
                for field in [5,6]:
                    for order in [1,2]:
                        rows.append((len(rows)+1,v,b,noise,obj,field,order,kind))
    with (ROOT/'design.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['id','views','bound','noise','object','field','order','kind']); w.writerows(rows)
    print(len(rows),'pairs')
if __name__=='__main__':prepare()
