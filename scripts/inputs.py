"""Local data intake. Order is always time-major, then the explicit string ID."""
from pathlib import Path
import numpy as np
import pandas as pd
import geopandas as gp
import rasterio as rio
from rasterio.mask import mask
from libpysal.weights import Queen, Rook, KNN, W

LIMIT = 1500
VECTOR = {".shp", ".gpkg", ".geojson", ".json", ".fgb"}
RASTER = {".tif", ".tiff"}

def require(ok, message):
    if not ok:
        raise ValueError(message)

def table(path, key=None, cfg=None):
    cfg = cfg or {}
    kwargs = {"dtype": {key: str}} if key else {}
    ext = path.suffix.lower()
    if ext == ".xlsx":
        return pd.read_excel(path, sheet_name=cfg.get("sheet", 0), **kwargs)
    require(ext in {".csv", ".tsv"}, "表格支持 CSV、TSV、XLSX")
    return pd.read_csv(path, sep="\t" if ext == ".tsv" else ",",
                       encoding=cfg.get("encoding", "utf-8-sig"), **kwargs)

def inspect(path, cfg=None):
    ext = path.suffix.lower()
    if ext in RASTER:
        with rio.open(path) as s:
            return dict(type="raster", crs=str(s.crs), shape=s.shape, bands=s.count,
                        nodata=str(s.nodata), transform=list(s.transform), bounds=list(s.bounds),
                        scales=s.scales, offsets=s.offsets, dtype=s.dtypes)
    info = {}
    if ext in VECTOR:
        d = gp.read_file(path, layer=(cfg or {}).get("layer"))
        info = dict(type="vector", crs=str(d.crs), invalid=int((~d.is_valid).sum()),
                    geometry=d.geom_type.value_counts().to_dict())
    else:
        d = table(path, cfg=cfg)
        info["type"] = "table"
        info["note"] = "预览类型自动推断。正式运行按文本读取配置的 ID，核对 audit.json 中的顺序和前导零。"
        if ext in {".csv", ".tsv"}:
            sample = pd.read_csv(path,sep="\t" if ext==".tsv" else ",",dtype=str,nrows=2000,
                                 encoding=(cfg or {}).get("encoding","utf-8-sig"))
            info["possible_padded_ids"] = [s for s in sample if sample[s].str.fullmatch("0[0-9]+",na=False).any()]
    return dict(info, rows=len(d), fields={k:dict(dtype=str(d[k].dtype),
                 missing=int(d[k].isna().sum()), unique=int(d[k].nunique())) for k in d})

def ids(d, key):
    require(key in d and d[key].notna().all(), f"缺少 ID 字段或 ID 为空 {key}")
    d[key] = d[key].astype(str).str.strip()
    require(d[key].ne("").all(), "ID 含空字符串")

def arrays(cfg, path, geo, audit):
    """One stack per period. Zonal is per-layer; cells use joint complete pixels."""
    frames, grid = [], None
    key, time = cfg["id"], cfg.get("time")
    stacks = cfg["rasters"]
    require(stacks and (time or len(stacks)==1), "多个栅格时期需指定 time")
    for stack in stacks:
        vals = {}
        for var, spec in stack["layers"].items():
            require(var not in [key,time], "栅格变量名与主键冲突")
            spec = {"file":spec} if isinstance(spec,str) else spec
            f, band, stat = path(spec["file"]), spec.get("band",1), spec.get("stat","mean")
            with rio.open(f) as s:
                require(s.crs and 1<=band<=s.count, f"{f} 缺少 CRS 或波段越界")
                scale, offset = s.scales[band-1], s.offsets[band-1]
                audit.setdefault("rasters",[]).append(dict(file=str(f),crs=str(s.crs),
                    transform=list(s.transform),shape=s.shape,band=band,stat=stat,
                    nodata=str(s.nodata),scale=scale,offset=offset))
                if geo is not None:
                    require(geo.geom_type.isin(["Polygon","MultiPolygon"]).all(),"分区统计需要面边界")
                    funcs = {"mean":np.mean,"sum":np.sum,"median":np.median,"min":np.min,"max":np.max}
                    require(stat in funcs, f"未知分区统计 {stat}")
                    nums, counts = [], []
                    for code,geom in zip(geo.index,geo.to_crs(s.crs).geometry):
                        try:
                            a,_ = mask(s,[geom],indexes=band,crop=True,filled=False,all_touched=False)
                        except ValueError as e:
                            raise ValueError(f"{var} 分区 {code} 未覆盖或掩膜失败") from e
                        z = a.compressed().astype(float)*scale+offset
                        z = z[np.isfinite(z)]
                        require(z.size, f"{var} 分区 {code} 无有效像元")
                        nums.append(float(funcs[stat](z)))
                        counts.append(len(z))
                    vals[var] = nums
                    audit["rasters"][-1]["valid_counts_in_id_order"] = counts
                else:
                    require(s.width*s.height<=LIMIT,"像元模式超过 1500 格，请改用面分区汇总或合理降低分析分辨率")
                    signature = (s.crs,s.shape,s.transform)
                    if grid is None:
                        grid = signature
                    require(grid==signature, "像元模式要求 CRS、行列、仿射变换完全一致")
                    a = s.read(band,masked=True).astype(float).filled(np.nan)
                    vals[var] = a.ravel()*scale+offset
        df = pd.DataFrame(vals)
        if geo is not None:
            df[key] = geo.index.tolist()
        else:
            h,w = grid[1]
            df[key] = [f"{r}_{c}" for r in range(h) for c in range(w)]
            valid = np.isfinite(df[list(vals)]).all(axis=1)
            audit.setdefault("masked_pixels",[]).append(int((~valid).sum()))
            df = df.loc[valid].copy()
        if time:
            df[time] = stack["period"]
        frames.append(df)
    return pd.concat(frames,ignore_index=True)

def load(cfg, path):
    key,time,y,x = cfg["id"],cfg.get("time"),cfg["y"],cfg["x"]
    require(isinstance(x,list) and len(x)>0,"x 必须为非空字段列表")
    cols = [y,*x]
    keys = ([time] if time else [])+[key]
    require(len(set(keys+cols))==len(keys+cols),"变量名和主键不能重复")
    audit, geo, data = {}, None, None
    if cfg.get("vector"):
        gid = cfg.get("vector_id",key)
        g = gp.read_file(path(cfg["vector"]),layer=cfg.get("layer"))
        ids(g,gid)
        require(g.crs and g.is_valid.all() and not g.is_empty.any(),"请先核实 CRS，修复无效或空几何")
        require(g[gid].is_unique,"空间底图 ID 必须唯一，面板使用一份固定底图")
        geo = g.set_index(gid).sort_index()
        geo.index.name = key
        audit["vector_crs"] = str(geo.crs)
    if cfg.get("table"):
        data = table(path(cfg["table"]),key,cfg)
        ids(data,key)
    if cfg.get("rasters"):
        z = arrays(cfg,path,geo,audit)
        if data is None:
            data = z
        else:
            require(not (set(data)&set(z)-set(keys)), "表格与栅格存在同名非主键字段")
            data = data.merge(z,on=keys,how="outer",validate="1:1",indicator=True)
            require(data.pop("_merge").eq("both").all(),"表格与栅格主键不一致")
    if data is None:
        require(geo is not None,"需提供 table、vector 或 rasters")
        data = pd.DataFrame(geo.reset_index())
    elif geo is not None:
        missing = [c for c in cols if c not in data and c in geo]
        if missing:
            data = data.join(geo[missing],on=key,validate="m:1")
    require(all(c in data for c in keys+cols),f"核对字段 {keys+cols}，实际 {list(data)}")
    require(not data[keys].isna().any().any() and not data.duplicated(keys).any(),"主键空值或重复")
    order = sorted(data[key].unique())
    n = len(order)
    require(3<=n<=LIMIT, "空间单元需 3 至 1500 个。大样本请使用稀疏后端或合理分区")
    if geo is not None:
        diff = set(order)^set(geo.index)
        require(not diff,f"底图与数据 ID 不一致，示例 {sorted(diff)[:8]}")
        geo = geo.loc[order]
    periods = sorted(data[time].unique()) if time else ["截面"]
    require(len(data)==n*len(periods) and (not time or len(periods)>1),"要求平衡面板。检查各期 ID、掩膜和期数")
    data = data.sort_values(keys).reset_index(drop=True)
    data[cols] = data[cols].apply(pd.to_numeric,errors="raise")
    require(np.isfinite(data[cols].to_numpy(float)).all(),"变量含缺失或无穷值，请先核查")
    audit.update(n=n,periods=list(map(str,periods)),id_order=order)
    return data,geo,audit

def weights(cfg,spec,data,geo,audit,path):
    key = cfg["id"]
    order,n = audit["id_order"],audit["n"]
    mode = spec["kind"]
    if mode in ["queen","rook"]:
        require(geo is not None and geo.geom_type.isin(["Polygon","MultiPolygon"]).all(),"邻接权重需要面数据")
        w = (Queen if mode=="queen" else Rook).from_dataframe(geo,ids=order)
    elif mode=="grid":
        require(cfg.get("rasters") and geo is None,"grid 仅用于像元模式")
        valid = set(order)
        def neighbors(code):
            i,j=map(int,code.split("_"))
            return [k for k in (f"{i-1}_{j}",f"{i+1}_{j}",f"{i}_{j-1}",f"{i}_{j+1}") if k in valid]
        w = W({s:neighbors(s) for s in order},id_order=order)
    elif mode=="knn":
        k=spec["k"]
        require(isinstance(k,int) and 1<=k<n,"K 应在 1 至 N-1 之间")
        if geo is None:
            xy=spec["xy"]
            require(len(xy)==2 and data.groupby(key)[xy].nunique(dropna=False).eq(1).all().all(),"空间坐标不能随时间变化")
            pts=gp.GeoSeries(gp.points_from_xy(*[data[c].iloc[:n] for c in xy]),crs=spec["crs"])
        else:
            pts=geo.geometry
        if spec.get("project"):
            pts=pts.to_crs(spec["project"])
        require(pts.crs.is_projected,"KNN 请用合适的投影坐标系，或在 project 指定目标投影")
        xy=np.column_stack([pts.centroid.x,pts.centroid.y])
        require(np.isfinite(xy).all() and len(np.unique(xy,axis=0))==n,"坐标无效或质心重合")
        w=KNN.from_array(xy,k=k,ids=order)
    elif mode=="edges":
        d=pd.read_csv(path(spec["file"]),dtype={"target":str,"source":str})
        require(not d.duplicated(["target","source"]).any(),"边表有重复边")
        adj={s:[] for s in order}
        values={s:[] for s in order}
        for i,j,v in d[["target","source","weight"]].itertuples(index=False,name=None):
            require(i in adj and j in adj and i!=j and np.isfinite(float(v)) and float(v)>0,"边 ID 无效、自环或权重非正")
            adj[i].append(j)
            values[i].append(float(v))
        w=W(adj,values,id_order=order)
    else:
        raise ValueError(f"权重类型不支持 {mode}")
    require(list(w.id_order)==order,"权重行顺序异常")
    require(not w.islands,f"存在孤岛，请检查拓扑或选用合理的替代 W。示例 {w.islands[:8]}")
    w.transform="r"
    require(np.allclose(w.sparse.sum(axis=1),1) and not w.sparse.diagonal().any(),"行标准化或对角线异常")
    return w
