"""Gaussian ML with orthonormal fixed-effect contrasts. No NT by NT matrix."""
import numpy as np
from scipy.linalg import helmert
from scipy.optimize import minimize_scalar
from scipy.stats import norm,chi2
from inputs import require

MODELS = ("OLS","SLX","SAR","SEM","SDM","SDEM")

class Experiment:
    def __init__(self, data, w, cfg):
        n = w.n
        t = len(data)//n
        self.n,self.t = n,t
        self.labels = cfg["x"]
        self.W = w.sparse.toarray()
        self.eig = np.linalg.eigvals(self.W)
        # For W1=1, non-constant contrasts have all eigenvalues except one unit root.
        self.panel = t>1
        fe = cfg.get("effects","twoway" if self.panel else "cross")
        require(fe in (["unit","twoway"] if self.panel else ["cross"]),"面板指定 unit 或 twoway，截面指定 cross")
        self.fe=fe
        self.U = helmert(t) if self.panel else np.eye(1)
        self.V = helmert(n) if fe=="twoway" else None
        self.e = np.delete(self.eig,np.argmin(abs(self.eig-1))) if self.V is not None else self.eig
        self.blocks = len(self.U)
        raw=data[[cfg["y"],*self.labels]].to_numpy(float).reshape(t,n,-1)
        def contrast(a):
            a = (self.U @ a.reshape(t,-1)).reshape(self.blocks,n,-1)
            if self.V is not None:
                a = self.V @ a
            return a.reshape(-1,a.shape[-1])
        original, lag, lag2 = [contrast(a) for a in [raw,self.W@raw,self.W@(self.W@raw)]]
        self.y, self.x = original[:,0], original[:,1:]
        self.wy, self.wx = lag[:,0],lag[:,1:]
        self.wwx = lag2[:,1:]
        self.m = len(self.y)
        require(np.std(self.y)>1e-12*max(np.std(raw[:,:,0]),1e-15),"Y 在所选效应下无有效变化")
        if self.panel:
            require(np.all(np.std(self.x,axis=0)>1e-12*np.maximum(np.std(raw[:,:,1:],axis=(0,1)),1e-15)),
                    "X 被固定效应吸收，请检查时间不变或仅随年份变化的变量")

    def fit(self,model):
        lag=model in ("SAR","SDM")
        err=model in ("SEM","SDEM")
        durbin=model in ("SLX","SDM","SDEM")
        names=list(self.labels)
        X,WX=self.x,self.wx
        if durbin:
            X,WX=np.c_[X,self.wx],np.c_[WX,self.wwx]
            names+=["W:"+c for c in self.labels]
        if not self.panel:
            X,WX=np.c_[np.ones(self.m),X],np.c_[np.ones(self.m),WX]
            names.insert(0,"(intercept)")
        df=len(names)+int(lag or err)
        require(self.m>df+1 and np.linalg.matrix_rank(X)==X.shape[1],"自由度不足或设计矩阵不满秩")
        cond=np.linalg.cond(X/np.linalg.norm(X,axis=0))
        def profile(a,detail=False):
            z=X-a*WX if err else X
            y=self.y-a*self.wy
            b=np.linalg.lstsq(z,y,rcond=None)[0]
            u=y-z@b
            s2=u@u/self.m
            require(s2>np.finfo(float).eps*np.var(self.y),"残差近零，检查完美拟合或数据泄漏")
            jac=self.blocks*np.log(abs(1-a*self.e)).sum()
            ll=jac-self.m/2*(np.log(2*np.pi*s2)+1)
            return (ll,b,u,z,s2) if detail else -ll
        a=0.
        if lag or err:
            # Search multiple local intervals to avoid choosing a secondary error-model optimum.
            grid=np.linspace(-.999,.999,25)
            obj=list(map(profile,grid))
            intervals=[(grid[max(j-1,0)],grid[min(j+1,len(grid)-1)]) for j in range(len(grid))
                       if obj[j]<=min(obj[max(j-1,0):j+2])]
            opt=min((minimize_scalar(profile,bounds=interval,method="bounded",
                       options={"xatol":1e-9}) for interval in intervals),key=lambda r:r.fun)
            a=opt.x
            require(opt.success and abs(a)<.99899,"优化失败或空间参数触及搜索边界")
        ll,b,u,z,s2=profile(a,True)
        # Observed information with variance profiled out.
        info=z.T@z/s2
        if lag or err:
            v=self.wy-WX@b if err else self.wy
            cross=(z.T@v+(WX.T@u if err else 0))/s2
            curv=self.blocks*np.real(((self.e/(1-a*self.e))**2).sum())
            curv+=v@v/s2-2*(u@v)**2/(self.m*s2*s2)
            info=np.block([[info,cross[:,None]],[cross[None,:],np.array([[curv]])]])
            b=np.r_[b,a]
            names+=["rho" if lag else "lambda"]
        require(len(set(names))==len(names),"变量名与保留参数名冲突")
        np.linalg.cholesky(info)
        cov=np.linalg.inv(info)
        se=np.sqrt(np.diag(cov))
        params=[dict(model=model,term=k,estimate=v,se=s,p=2*norm.sf(abs(v/s)))
                for k,v,s in zip(names,b,se)]
        u=u.reshape(self.blocks,-1)
        if self.V is not None:
            u=u@self.V
        residuals=self.U.T@u
        summary=dict(model=model,loglik=ll,n_effective=self.m,k=df+1,
                     AIC=2*(df+1)-2*ll,BIC=np.log(self.m)*(df+1)-2*ll,condition=cond)
        impacts=[]
        rho=a if lag else 0.
        e=self.eig
        for idx,label in enumerate(self.labels):
            i=idx+int(not self.panel)
            j=i+len(self.labels)
            beta,theta=b[i],b[j] if durbin else 0.
            den=1-rho*e
            direct=np.real(np.mean((beta+theta*e)/den))
            total=(beta+theta)/(1-rho)
            gd,gt=np.zeros_like(b),np.zeros_like(b)
            gd[i],gt[i]=np.real(np.mean(1/den)),1/(1-rho)
            if durbin:
                gd[j],gt[j]=np.real(np.mean(e/den)),1/(1-rho)
            if lag:
                gd[-1]=np.real(np.mean((beta+theta*e)*e/den**2))
                gt[-1]=total/(1-rho)
            for kind,value,g in [("direct",direct,gd),("indirect",total-direct,gt-gd),("total",total,gt)]:
                if kind=="indirect" and not (durbin or lag):
                    continue
                s=np.sqrt(max(float(g@cov@g),0.))
                impacts.append(dict(model=model,variable=label,effect=kind,estimate=value,
                                    se=s,lo95=value-1.96*s,hi95=value+1.96*s,
                                    p=2*norm.sf(abs(value/s)) if s else None))
        return summary,params,impacts,residuals,cov

def restrictions(fits,k,alpha):
    tests=[]
    for full,small,df,null in [
        ("SDM","SAR",k,"theta=0"),("SDM","SEM",k,"theta+rho*beta=0"),
        ("SDM","SLX",1,"rho=0"),("SDM","OLS",k+1,"rho=theta=0"),
        ("SDEM","SLX",1,"lambda=0"),("SDEM","SEM",k,"theta=0"),
        ("SAR","OLS",1,"rho=0"),("SEM","OLS",1,"lambda=0"),("SLX","OLS",k,"theta=0")]:
        if full in fits and small in fits:
            stat=2*(fits[full][0]["loglik"]-fits[small][0]["loglik"])
            require(stat>=-1e-5,f"嵌套模型对数似然顺序异常 {full}/{small}")
            p=chi2.sf(max(stat,0),df)
            tests.append(dict(test="LR",full=full,restricted=small,null=null,df=df,
                              statistic=max(stat,0),p=p,reject=bool(p<alpha)))
    if "SDM" in fits:
        _,params,_,_,cov=fits["SDM"]
        b=np.array([v["estimate"] for v in params])
        eye=np.eye(len(b))
        B,T,R=eye[-2*k-1:-k-1],eye[-k-1:-1],eye[-1:]
        for name,null,v,J in [("SAR","theta=0",T@b,T),("SLX","rho=0",R@b,R),
            ("SEM","theta+rho*beta=0",T@b+b[-1]*(B@b),T+b[-1]*B+(B@b)[:,None]*R)]:
            stat=v@np.linalg.solve(J@cov@J.T,v)
            p=chi2.sf(stat,len(v))
            tests.append(dict(test="Wald",full="SDM",restricted=name,null=null,df=len(v),
                        statistic=stat,p=p,reject=bool(p<alpha)))
    return tests
