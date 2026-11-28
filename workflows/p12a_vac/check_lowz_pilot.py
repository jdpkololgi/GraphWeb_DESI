"""Read-only row checks and visual readout for completed internal Loa pilot."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def check(root, out):
    gold = json.loads((root/"GOLDEN_PASS.json").read_text())
    records = json.loads((root/"INTERNAL_PILOT_COMPLETE.json").read_text())
    assert len(gold)==2 and {r["cap"] for r in gold}=={0,1}
    assert len(records)==20 and {(r["cap"],r["shell"],r["region"]) for r in records}=={
        (c,s,k) for c in range(2) for s in range(5) for k in ("edge","interior")}
    fig, ax = plt.subplots(2,2,figsize=(11,7),constrained_layout=True)
    ids=[]; supported=[]; strata=[]; bins=[.01,.15,.25,.35,.45,.55]
    for r in records:
        c,s,k=r["cap"],r["shell"],r["region"]
        with np.load(root/f"{c}_{s}_{k}.npz") as f:
            parent,ok=f["targetid"],f["support"]
            assert len(parent)==r["rows"] and ok.sum()==r["supported"]
            assert np.array_equal(parent[ok],f["supported_targetid"])
            ids.extend(parent);supported.extend(parent[ok])
            x,p,q=f["context"][ok],f["class_probability"],f["quantiles"]
            assert np.isfinite(x).all() and np.isfinite(q).all() and np.isfinite(p).all()
            assert (x[:,5]==c).all() and ((x[:,3]>=bins[s])&(x[:,3]<bins[s+1])).all()
            assert q.shape==(5,len(x),3) and (np.diff(q,axis=0)>=0).all() and (np.diff(q,axis=2)>=0).all()
            assert p.shape==(len(x),4) and (p>=0).all() and np.allclose(p.sum(1),1)
            width=q[3,:,0]-q[1,:,0]
            a=ax[c,0].scatter(f["ra"][ok],f["dec"][ok],c=q[2,:,0],s=4,cmap="viridis",vmin=-.4,vmax=.4)
            b=ax[c,1].scatter(x[:,3],width,c=p[:,2],s=4,cmap="plasma",vmin=0,vmax=1)
            strata.append(dict(**r,median_distance_mpc=float(np.median(np.expm1(x[:,-1]))),
                               median_lambda1_width68=float(np.median(width))))
    for c,name in enumerate(("SGC","NGC")):
        ax[c,0].set(xlabel="RA [deg]",ylabel="Dec [deg]",title=f"{name} • sampled galaxies")
        ax[c,1].set(xlabel="Observed redshift",ylabel="λ₁ 68% interval width",title=f"{name} • posterior width")
    fig.colorbar(a,ax=ax[:,0],label="Posterior median λ₁")
    fig.colorbar(b,ax=ax[:,1],label="P(filament), threshold 0.2")
    fig.suptitle("Internal Loa deployment pilot • selected patches, not a survey map")
    out.mkdir(exist_ok=True,parents=True)
    fig.savefig(out/"pilot.png",dpi=150);plt.close(fig)
    summary=dict(rows=len(ids),unique=len(set(ids)),supported=len(supported),unique_supported=len(set(supported)),
                 unsupported=len(ids)-len(supported),golden=gold,strata=strata,
                 scope="Deployment QA only; no truth or calibration claim. Edge/interior labels select cores, not every row.")
    (out/"pilot.json").write_text(json.dumps(summary,indent=2)+"\n")
    print({k:v for k,v in summary.items() if isinstance(v,int)})

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();check(a.root,a.out)
