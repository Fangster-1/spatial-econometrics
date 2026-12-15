"""Run local integration tests. No original data or saved results are modified."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import numpy as np
import pandas as pd
import spreg
import rasterio
from demo import create
from experiment import run, dump
from inputs import load,weights
from models import Experiment

def fail(fn):
    try:
        fn()
    except (ValueError,FileExistsError):
        return
    raise AssertionError("应拒绝无效输入")

def check(root):
    cases=create(root)
    read=lambda s:json.loads((root/(s+".json")).read_text(encoding="utf-8"))
    for s in cases:
        assert run(root/(s+".json"),root/s)=="complete"
        fail(lambda:run(root/(s+".json"),root/s))
    result=lambda s,f:pd.read_csv(root/s/"W01"/(f+".csv"))
    for s in ["zonal","pixels"]:
        np.testing.assert_allclose(result(s,"coefficients").estimate,result("vector","coefficients").estimate,atol=1e-7)
    cfg=read("vector")
    d,g,a=load(cfg,lambda s:root/s)
    w=weights(cfg,cfg["weights"][0],d,g,a,lambda s:root/s)
    ex=Experiment(d,w,cfg)
    for m,klass in [("SDM",spreg.ML_Lag),("SEM",spreg.ML_Error),("SAR",spreg.ML_Lag),("SDEM",spreg.ML_Error)]:
        ref=klass(ex.y[:,None],ex.x,w=w,slx_lags=int(m in ["SDM","SDEM"]))
        fit=ex.fit(m)
        np.testing.assert_allclose([i["estimate"] for i in fit[1]],ref.betas.ravel(),atol=2e-5)
        np.testing.assert_allclose(fit[0]["loglik"],ref.logll,atol=1e-5)
    cfg=read("panel")
    d,g,a=load(cfg,lambda s:root/s)
    w=weights(cfg,cfg["weights"][0],d,g,a,lambda s:root/s)
    ex=Experiment(d,w,cfg)
    b=ex.fit("SDM")
    pars=[r["estimate"] for r in b[1]]
    assert abs(pars[-1]-.38)<.13
    E=np.eye(w.n)
    S=np.linalg.solve(E-pars[-1]*ex.W,pars[0]*E+pars[2]*ex.W)
    ad,at=np.trace(S)/w.n,S.sum()/w.n
    np.testing.assert_allclose([r["estimate"] for r in b[2][:3]],[ad,at-ad,at])
    np.testing.assert_allclose(ex.V@ex.W@ex.V.T@ex.V,ex.V@ex.W,atol=1e-12)
    # Compare with explicit unit and time dummies, including lag of the raw X.
    y=d.y.to_numpy()
    X=d[["x","z"]].to_numpy()
    wy=(ex.W@y.reshape(6,-1).T).T.ravel()
    wx=(ex.W@X.reshape(6,-1,2)).reshape(-1,2)
    Z=np.column_stack([X,wx,np.tile(E,(6,1)),np.repeat(np.eye(6)[:,1:],w.n,axis=0)])
    ref=np.linalg.lstsq(Z,y-pars[-1]*wy,rcond=None)[0]
    np.testing.assert_allclose(ref[:4],pars[:4],atol=1e-8)
    np.testing.assert_allclose(y-pars[-1]*wy-Z@ref,b[3].ravel(),atol=1e-8)
    wxfile=root/"panel"/"W01"/"weights.csv"
    w2=weights(cfg,dict(kind="edges",file=str(wxfile)),d,g,a,Path)
    np.testing.assert_allclose(w2.sparse.toarray(),ex.W)
    z=pd.read_csv(root/"panel.csv",dtype={"code":str})
    for bad in [z.iloc[:-1],pd.concat([z,z.iloc[:1]]),z.assign(code="XX"+z.code),z.assign(y=np.nan)]:
        bad.to_csv(root/"bad.csv",index=False)
        fail(lambda:load(cfg|dict(table="bad.csv"),lambda s:root/s))
    with rasterio.open(root/"x.tif","r+") as s:
        s.transform=s.transform*rasterio.Affine.translation(.1,0)
    fail(lambda:load(read("pixels"),lambda s:root/s))
    print("PASS: five data paths, PySAL coefficients and likelihoods, explicit fixed effects, impact matrix, directed edge import, input guards")

if __name__=="__main__":
    with TemporaryDirectory() as tmp:
        check(Path(tmp)/"cases")
