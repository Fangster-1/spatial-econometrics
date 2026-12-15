"""Inspect local files or run a JSON-defined experiment. Python 3.11+."""
import argparse, json, hashlib, platform, sys, html, warnings
from pathlib import Path
from importlib.metadata import version
import numpy as np
import pandas as pd
import spreg
from scipy.stats import f as fdist
from esda import Moran_Local
from inputs import inspect,load,weights,require
from models import Experiment,MODELS,restrictions

def dump(p,obj):
    p.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False,default=str),encoding="utf-8")

def save(p,d):
    df=d if isinstance(d,pd.DataFrame) else pd.DataFrame(d)
    df.to_csv(p,index=False,encoding="utf-8-sig")

def moran(y,w,rng,perms):
    z=y-y.mean()
    if z@z <= 1e-26*max(y@y,1e-20):
        return None,None
    expected=-1/(len(z)-1)
    def I(v):
        return float(v@(w.sparse@v)/(v@v))
    value=I(z)
    if not perms:
        return value,None
    count=sum(abs(I(rng.permutation(z))-expected)>=abs(value-expected)-1e-13 for _ in range(perms))
    return value,(1+count)/(perms+1)

def baseline(d,a,cfg,out):
    n,t=a["n"],len(a["periods"])
    z=d[[cfg["y"],*cfg["x"]]].to_numpy(float).reshape(t,n,-1)
    rss={}
    for kind in (["pooled","unit","time","twoway"] if t>1 else ["pooled"]):
        v=z-z.mean(axis=(0,1))
        loss=1
        if kind in ["unit","twoway"]:
            v=v-v.mean(axis=0)
            loss+=n-1
        if kind in ["time","twoway"]:
            v=v-v.mean(axis=1,keepdims=True)
            loss+=t-1
        flat=v.reshape(t*n,-1)
        x,y=flat[:,1:],flat[:,0]
        b,_,rank,_=np.linalg.lstsq(x,y,rcond=None)
        r=y-x@b
        rss[kind]=(r@r,t*n-loss-rank)
        if kind==cfg.get("effects","twoway" if t>1 else "pooled") or t==1:
            vif=[]
            for j,label in enumerate(cfg["x"]):
                others=np.delete(x,j,axis=1)
                rem=x[:,j]-others@np.linalg.lstsq(others,x[:,j],rcond=None)[0]
                vif.append(dict(term=label,VIF=(x[:,j]@x[:,j])/(rem@rem) if rem@rem>0 else np.inf))
            save(out/"vif.csv",vif)
    if t>1:
        rows=[]
        for sm,big in [("pooled","unit"),("pooled","time"),("unit","twoway"),("time","twoway")]:
            s,d1=rss[sm]
            r,d2=rss[big]
            if d1>d2>0 and r>0:
                stat=max(0,(s-r)/(d1-d2))/(r/d2)
                rows.append(dict(restricted=sm,full=big,df1=d1-d2,df2=d2,F=stat,p=fdist.sf(stat,d1-d2,d2)))
        save(out/"baseline_f.csv",rows)

def compare(cfg,d,a,w,out,notes):
    seed=cfg.get("seed",2026)
    rng=np.random.default_rng(seed)
    alpha=cfg.get("alpha",.05)
    perms=cfg.get("permutations",999)
    require(0<alpha<1 and isinstance(perms,int) and perms>=99,"检查 alpha 或置换次数（至少 99）")
    n=w.n
    order=a["id_order"]
    edges=w.sparse.tocoo()
    save(out/"weights.csv",[dict(target=order[i],source=order[j],weight=v)
                            for i,j,v in zip(edges.row,edges.col,edges.data)])
    if w.n_components>1:
        notes.append(f"W 有 {w.n_components} 个不连通分量，请复核研究范围")
    desc=[]
    local=[]
    for t,period in enumerate(a["periods"]):
        for name in [cfg["y"],*cfg["x"]]:
            y=d[name].to_numpy(float)[t*n:(t+1)*n]
            value,p=moran(y,w,rng,perms)
            desc.append(dict(period=period,variable=name,I=value,p_two_sided=p))
            if name==cfg["y"] and cfg.get("lisa",False) and value is not None:
                lm=Moran_Local(y,w,permutations=perms,seed=seed+t,n_jobs=1,
                               keep_simulations=False,alternative="two-sided")
                for code,q,s,prob in zip(order,lm.q,lm.Is,lm.p_sim):
                    local.append(dict(period=period,id=code,I=s,quadrant=["","HH","LH","LL","HL"][q],
                                      p_sim=prob))
    save(out/"moran.csv",desc)
    if local:
        save(out/"lisa.csv",local)
        notes.append("LISA 仅列象限和未校正的条件置换伪 p 值，多重比较需另核查。")
    exp=Experiment(d,w,cfg)
    if not exp.panel:
        try:
            ols=spreg.OLS(exp.y[:,None],exp.x,w=w,spat_diag=True,nonspat_diag=False)
            lm=[]
            for k in ["lm_lag","lm_error","rlm_lag","rlm_error","lm_wx","rlm_wx","lm_spdurbin"]:
                if hasattr(ols,k):
                    stat,p=getattr(ols,k)
                    lm.append(dict(test=k,statistic=stat,p=p))
            save(out/"lm.csv",lm)
        except Exception as exc:
            notes.append("截面 LM 未完成 "+str(exc))
    else:
        notes.append("面板采用正交固定效应变换，未套用截面 LM。OLS 行为同一变换下的非空间基准。")
    fits={}
    residuals=[]
    resi=[]
    for m in MODELS:
        try:
            fit=exp.fit(m)
        except (ValueError,np.linalg.LinAlgError,FloatingPointError) as exc:
            notes.append(f"{m} 估计失败 {exc}")
            continue
        fits[m]=fit
        if fit[0]["condition"]>100:
            notes.append(f"{m} 缩放后条件数较大，核查共线性")
        for period,r in zip(a["periods"],fit[3]):
            resi.append(dict(model=m,period=period,I=moran(r,w,rng,0)[0]))
            residuals.extend(dict(model=m,period=period,id=i,innovation=u) for i,u in zip(order,r))
    require("OLS" in fits,"非空间基准不可估计，请检查自由度、共线性及变量变化")
    save(out/"residuals.csv",residuals)
    save(out/"residual_moran.csv",resi)
    save(out/"coefficients.csv",[row for f in fits.values() for row in f[1]])
    save(out/"effects.csv",[row for f in fits.values() for row in f[2]])
    tests=restrictions(fits,len(cfg["x"]),alpha)
    save(out/"tests.csv",tests)
    summary=[f[0] for f in fits.values()]
    save(out/"models.csv",summary)
    checks=[r for r in tests if r["full"]=="SDM" and r["restricted"]!="OLS"]
    messages=[]
    for target in ("SAR","SEM","SLX"):
        outcomes=[r["reject"] for r in checks if r["restricted"]==target]
        result=("证据不完整" if len(outcomes)<2 else "拒绝简化" if all(outcomes)
                else "未拒绝简化，可列为候选" if not any(outcomes) else "LR 与 Wald 冲突，需复核")
        messages.append(f"SDM → {target}　{result}")
    if len(checks)==6 and all(r["reject"] for r in checks):
        messages.append("三组约束均被拒绝。在这四种设定内保留 SDM，再复核机制、SDEM 与剩余空间结构。")
    status="complete" if len(fits)==len(MODELS) else "partial"
    dump(out/"decision.json",dict(effects=exp.fe,status=status,alpha=alpha,
         tests=messages,components=w.n_components,mean_neighbors=w.mean_neighbors,notes=notes))
    return summary,tests,messages,status

def run(file,output):
    file,output=Path(file).resolve(),Path(output).resolve()
    require(not output.exists(),"结果目录已存在，请指定新的路径")
    cfg=json.loads(file.read_text(encoding="utf-8-sig"))
    require(set(cfg)<=set("id time y x vector vector_id layer table sheet encoding rasters effects weights seed alpha permutations lisa question mechanism".split()),"配置存在未知字段，请核对接口文档")
    require(isinstance(cfg["weights"],list) and cfg["weights"],"weights 应为非空列表")
    sources=set()
    def path(s):
        p=Path(s)
        require(p.drive or ("://" not in s and not s.startswith("/vsi")),"仅支持本地文件")
        f=(file.parent/p).resolve(strict=True)
        if f.suffix.lower()==".shp":
            sources.update(q for q in f.parent.glob(f.stem+".*") if q.is_file())
        sources.add(f)
        return f
    d,g,a=load(cfg,path)
    output.mkdir(parents=True,exist_ok=False)
    dump(output/"config.json",cfg)
    dump(output/"status.json",{"status":"incomplete"})
    a["config_source"]=str(file)
    sources.add(file)
    a["python"]=platform.python_version()
    a["packages"]={s:version(s) for s in "numpy pandas scipy geopandas rasterio spreg esda openpyxl libpysal shapely pyproj".split()}
    save(output/"analysis_data.csv",d[([cfg["time"]] if cfg.get("time") else [])+[cfg["id"],cfg["y"],*cfg["x"]]])
    save(output/"describe.csv",d[[cfg["y"],*cfg["x"]]].describe().T.reset_index())
    baseline(d,a,cfg,output)
    results=[]
    blocks=[]
    state="complete"
    def table(rows):
        return '<div>'+pd.DataFrame(rows).to_html(index=False,border=0,float_format=lambda v:f"{v:.5g}")+'</div>'
    for i,spec in enumerate(cfg["weights"],1):
        folder=output/f"W{i:02d}"
        folder.mkdir()
        notes=[]
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter("always")
            w=weights(cfg,spec,d,g,a,path)
            summary,tests,messages,status=compare(cfg,d,a,w,folder,notes)
            notes+=list(dict.fromkeys(str(v.message) for v in ws))
        dump(folder/"warnings.json",notes)
        if status!="complete":
            state="partial"
        results.extend(dict(W=folder.name,kind=spec["kind"],**r) for r in summary)
        blocks.append(f"<h2>{folder.name} · {html.escape(spec['kind'])}</h2><p>{'<br>'.join(map(html.escape,messages))}</p>"
            +table(summary)+table(tests)+"<h3>影响分解与 95% 区间</h3>"+ table(pd.read_csv(folder/"effects.csv"))
            +"<p>"+"<br>".join(map(html.escape,notes))+"</p>")
    save(output/"comparison.csv",results)
    def sha(q):
        with q.open("rb") as f:
            return hashlib.file_digest(f,"sha256").hexdigest()
    a["sha256"]={str(q):sha(q) for q in sorted(sources)}
    a["scripts"]={q.name:sha(q) for q in Path(__file__).parent.glob("*.py")}
    dump(output/"audit.json",a)
    doc="""<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>空间计量实验结果</title>
    <style>body{max-width:1150px;margin:auto;padding:4%;font:16px/1.8 system-ui;color:#163647}h2{border-top:3px solid #197467;padding-top:20px}div{overflow:auto}table{width:100%;border-collapse:collapse;font-size:14px}td,th{padding:6px 12px;border-bottom:1px solid #ddd;text-align:right}th{background:#e1f2ef}p{background:#f1f6f6;padding:16px}</style>
    <h1>空间计量实验结果</h1>"""
    doc+=f"<p>状态 {state} · N = {a['n']} · T = {len(a['periods'])} · Y = {html.escape(cfg['y'])} · α = {cfg.get('alpha',.05)} · {html.escape(cfg.get('effects','twoway' if cfg.get('time') else 'cross'))}</p>"
    doc+="<p>静态高斯模型，标准误依赖创新独立同方差假设。效应采用完整空间乘数与 Delta 法。请结合理论、残差和替代权重判断，不能据此直接推断因果。partial 表示有模型未成功，详见各组 warnings.json。</p>"
    (output/"report.html").write_text(doc+"".join(blocks)+"</html>",encoding="utf-8")
    dump(output/"status.json",{"status":state})
    print(state,output)
    return state

if __name__=="__main__":
    p=argparse.ArgumentParser()
    subs=p.add_subparsers(dest="action",required=True)
    subs.add_parser("inspect").add_argument("files",nargs="+",type=Path)
    r=subs.add_parser("run")
    r.add_argument("config")
    r.add_argument("output")
    args=p.parse_args()
    if args.action=="inspect":
        for f in args.files:
            print(json.dumps({str(f):inspect(f)},ensure_ascii=False,default=str))
    else:
        sys.exit(0 if run(args.config,args.output)=="complete" else 2)
