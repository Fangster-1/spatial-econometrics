"""Build reproducible data and working JSON configurations without accessing user data."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import geopandas as gp
import rasterio as rio
from rasterio.transform import from_origin
from shapely.geometry import box
from libpysal.weights import lat2W
from experiment import dump,run

def create(root):
    root=Path(root)
    root.mkdir(parents=True,exist_ok=False)
    rng=np.random.default_rng(354)
    m=9
    n=m*m
    codes=[f"{j:04}" for j in range(n)]
    w=lat2W(m,m)
    w.transform="r"
    W=w.sparse.toarray()
    mu=rng.normal(size=n)
    rows=[]
    for t in range(6):
        x,z=rng.normal(size=(2,n))
        y=np.linalg.solve(np.eye(n)-.38*W,.65*x+.25*z+.43*W@x+mu+t*.25+rng.normal(0,.45,n))
        rows.append(pd.DataFrame(dict(code=codes,year=t+2018,y=y,x=x,z=z,
                    east=np.tile(np.arange(m),m)*1000+500,north=np.repeat(np.arange(m,0,-1),m)*1000-500)))
    d=pd.concat(rows,ignore_index=True)
    d.sample(frac=1,random_state=9).to_csv(root/"panel.csv",index=False)
    first=rows[0]
    geo=gp.GeoDataFrame(first[["code","y","x","z"]],geometry=[
        box(x-500,y-500,x+500,y+500) for x,y in zip(first.east,first.north)],crs="EPSG:3857")
    geo.iloc[::-1].to_file(root/"zones.gpkg",layer="zones",index=False)
    for name in ["x","y","z"]:
        with rio.open(root/(name+".tif"),"w",driver="GTiff",width=m,height=m,count=1,
                      dtype="float64",crs=geo.crs,transform=from_origin(0,m*1000,1000,1000),nodata=-9999) as s:
            s.write(first[name].to_numpy().reshape(m,m),1)
    common=dict(id="code",y="y",x=["x","z"],weights=[dict(kind="rook")],permutations=199,seed=122)
    vector=dict(vector="zones.gpkg",layer="zones")
    stack=[dict(layers={name:name+".tif" for name in ["y","x","z"]})]
    knn=dict(kind="knn",k=4,xy=["east","north"],crs="EPSG:3857")
    configs={
        "panel":dict(**vector,table="panel.csv",time="year",effects="twoway",weights=[dict(kind="rook"),dict(kind="queen")]),
        "coords":dict(table="panel.csv",time="year",effects="unit",weights=[knn]),
        "vector":dict(**vector,lisa=True),
        "zonal":dict(**vector,rasters=stack),
        "pixels":dict(rasters=stack,weights=[dict(kind="grid")])}
    for name,fields in configs.items():
        dump(root/(name+".json"),common|fields)
    return configs

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("directory",type=Path)
    p.add_argument("--run",action="store_true")
    a=p.parse_args()
    cases=create(a.directory)
    if a.run:
        for name in cases:
            assert run(a.directory/(name+".json"),a.directory/("result-"+name))=="complete"
