"""Materialize the corrected P12-A Loa fields once per cap; no mock truth."""
import argparse
import hashlib
import json
import multiprocessing as mp
import os
import socket
from pathlib import Path

import numpy as np
from loa_lowz_pilot import (pinned, OBS, FULL, ROOT, read, fitsio, cartesian_points,
    grid, random, source_point_mask, RADIAL, project_basis, derive_channels,
    Planck18, sample_centres, ntilde_at_rows, sha256)

SELECTION = "8fe4b4851a2616cc6678a19206ac11d64368fca98c70680929c0dc2b54ff5109"
OBS_HASH = "ed69cbc5412bce4323a1e4bd6fa91876be1d7c325b79780f7acde43559c13ec7"
ANG_HASH = "78b9a0691765abc9b8e5b4eee1b327173342f7fa42b24ed6522d73fdee1cf67e"
G = {}

def tile(sl):
    g=G; spec=g["spec"]; cell=spec.cell_mpc
    start=np.array([i.start for i in sl]); shape=np.array([i.stop-i.start for i in sl])
    raw=grid.field_block(spec,sl,g["counts"],g["mask"],256,*g["zr"],None,g["schema"])
    s=g["sel"]["selection"]; c=g["cap"]
    w,b=project_basis(np.asarray(spec.origin)+cell*start,shape,cell,g["angular"],c,g["radii"],s["valid"][c])
    vals=dict(radial_bin=b,counts=raw["counts"],exposure_binary=raw["exposure_binary"])
    vals.update({f"basis_{i}":v.astype("f4") for i,v in enumerate(w)})
    ratio=derive_channels(vals,s,c,g["sel"]["contrast_epsilon"])["log_count_ratio"]
    x=(np.stack((vals["counts"],raw["exposure_apodized"],raw["exposure_binary"],*w,b))
       if g["v2"] else np.stack((vals["counts"],raw["exposure_apodized"],ratio)))
    if not np.isfinite(x).all():raise ValueError("nonfinite input tile")
    g["out"][(slice(None),)+sl]=x
    return 1

def build(root,workers,v2=False):
    if not socket.gethostname().startswith("nid") or not os.getenv("SLURM_JOB_ID"):
        raise RuntimeError("compute node required")
    root.mkdir(parents=True,exist_ok=False)
    f=read(OBS/"OBSERVATIONS_PREPARED.json")
    rows=fitsio.read(pinned(OBS/"OBSERVED.fits",OBS_HASH))
    with np.load(pinned(OBS/"ANGULAR.npz",ANG_HASH)) as a: angular=dict(a)
    sel=read(pinned(FULL/"transforms/field/selection_manifest.json",SELECTION))
    geometry=read(ROOT/"ph012/p12a_lowz_geometry_response/GEOMETRY.json")
    pts=cartesian_points(rows["RA"],rows["DEC"],rows["Z"])
    active=(rows["Z"]>=.01)&(rows["Z"]<.55)
    assert active.sum()==sum(map(sum,f["counts"])) and len(np.unique(rows["TARGETID"][active]))==active.sum()
    caps=[]
    if v2:
        from workflows.sbi.p12a_phase_training_cores import core_arrays
        capid=pts[:,3].astype("i1"); context=np.ones(len(pts),bool)
        assert np.all((rows["Z"]>0)&(rows["Z"]<.6)&~((rows["Z"]>=.585)&(rows["Z"]<.595)))
        grids={n:grid.grid_from_xyz(pts[capid==c,:3],5.,40.).as_dict() for c,n in enumerate(("SGC","NGC"))}
        shell=np.searchsorted([.01,.25,.35,.45,.55],rows["Z"],side="right")-1
        cores,ass=core_arrays(pts,capid,shell,context,active,active,rows["TARGETID"],grids)
        owner=np.full(len(pts),-1,"i4");owner[ass["parent_node_id"]]=ass["core_id"]
        # Fixed independent Loa domain key (ASCII LOA); never selected by output.
        fold=np.random.default_rng([20261129,0x4c4f41]).integers(20,size=2**22)
    for c,name in enumerate(("SGC","NGC")):
        ic=pts[:,3]==c
        spec=grid.grid_from_xyz(pts[ic,:3],5.,40.)
        use,_=source_point_mask(rows,angular,name,RADIAL)
        counts,qa=grid.cic_deposit(pts[use,:3],spec)
        assert qa["lost_weight"]==0
        field=root/f"{name}_field.npy"
        out=np.lib.format.open_memmap(field,mode="w+",dtype="f4",shape=(7 if v2 else 3,*spec.shape))
        mask=angular["support"].astype(bool)&(angular["domain"]//2==c)
        G.update(v2=v2,spec=spec,counts=counts,mask=mask,zr=grid.cosmology_lookup(),schema=read(ROOT/"p3_base.json"),
                 sel=sel,cap=c,angular=angular,radii=Planck18.comoving_distance(sel["selection"]["bin_edges"]).value,out=out)
        chunks=list(grid.iter_chunks(spec.shape,(24,24,24)))
        with mp.get_context("fork").Pool(workers) as pool:
            n=sum(pool.imap_unordered(tile,chunks,chunksize=4))
        assert n==len(chunks)
        out.flush();G.clear();del out,counts
        ii=np.flatnonzero(ic&active); xyz=pts[ii,:3]
        d,s=sample_centres(xyz,dict(grid=spec.as_dict()),mask,random.angular_boundary_distance(mask),geometry)
        z=rows["Z"][ii]; cap=np.full(len(ii),c,"i1"); dens=ntilde_at_rows(sel,cap,z)
        core=np.floor((xyz-spec.origin)/5).astype("i8")//20
        _,inverse=np.unique(core,axis=0,return_inverse=True)
        extra={}
        if v2:
            used,inverse=np.unique(owner[ii],return_inverse=True)
            assert used.min()>=0 and used.max()<len(fold)
            extra=dict(core_id=used,fold=fold[used],lo=cores["voxel_start"][used],hi=cores["voxel_stop"][used])
        ix=np.argsort(inverse,kind="stable")
        file=root/f"{name}_rows.npz"
        np.savez(file,ids=rows["TARGETID"][ii][ix],ra=rows["RA"][ii][ix],dec=rows["DEC"][ii][ix],
            z=z[ix],frac=((xyz-spec.origin)/5-.5)[ix],distance=d[ix],support=s[ix],density=dens[ix],
            starts=np.flatnonzero(np.r_[True,np.diff(inverse[ix])!=0]),**(extra if v2 else dict(core=np.unique(core,axis=0))))
        caps.append(dict(cap=c,name=name,rows=len(ii),supported=int(s.sum()),cores=int(inverse.max()+1),
            grid=spec.as_dict(),field_sha256=sha256(field),rows_sha256=sha256(file)))
    marker=dict(caps=caps,selection_sha256=SELECTION,observer_sha256=OBS_HASH,angular_sha256=ANG_HASH,
        source_sha256=sha256(Path(__file__)),rows=int(active.sum()),scope="corrected Loa VAC inputs only")
    tmp=root/"INPUTS.tmp";tmp.write_text(json.dumps(marker,indent=2));tmp.replace(root/"INPUTS_READY.json")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("--workers",type=int,default=96)
    p.add_argument("--v2",action="store_true");args=p.parse_args();build(args.root,args.workers,args.v2)
