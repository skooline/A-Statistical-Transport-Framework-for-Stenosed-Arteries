import numpy as np
from scipy.sparse import lil_matrix
from scipy.integrate import solve_ivp, cumulative_trapezoid, trapezoid
from scipy.sparse.linalg import spsolve
from scipy.optimize import least_squares
from scipy.special import expit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import csv
out=Path(__file__).resolve().parent
D=.10; rate=4.; t=np.linspace(0,8,801); eps=.3

def area(x,s): return np.exp(-.4*x)*(1-s*np.exp(-.5*((x-.55)/.13)**2))
def logder(x,s):
    g=np.exp(-.5*((x-.55)/.13)**2)
    return -.4+s*g*(x-.55)/(.13**2*(1-s*g))
def flow(s):
    x=np.linspace(0,1,20001)
    return trapezoid(1/area(x,0)**2,x)/trapezoid(1/area(x,s)**2,x)
def B(z): return 1-z/2+z*z/12 if abs(z)<1e-6 else z/np.expm1(z)
def run(s,N):
    h=1/N; x=(np.arange(N)+.5)*h; Q=flow(s)
    def b(x): return Q/area(x,s)+D*logder(x,s)
    M=lil_matrix((N+2,N+2))
    for j in range(N-1):
        pe=b((j+1)*h)*h/D; r=D/h**2*B(-pe); l=D/h**2*B(pe)
        M[j,j]-=r; M[j+1,j]+=r; M[j+1,j+1]-=l; M[j,j+1]+=l
    r=2*D/h**2*B(-b(1)*h/(2*D)); M[N-1,N-1]-=r; M[N,N-1]+=r
    M[N,N]=-rate; M[N+1,N]=rate; M=M.tocsc()
    y=np.zeros(N+2); y[0]=1
    sol=solve_ivp(lambda t,y:M@y,(0,t[-1]),y,t_eval=t,method='BDF',jac=M,rtol=2e-9,atol=1e-11)
    assert sol.success
    q=sol.y[-1]; mass=np.max(abs(sol.y.sum(axis=0)-1)); assert mass<1e-8 and sol.y.min()>-1e-8 and np.diff(q).min()>-1e-8
    mean=spsolve(-M[:N,:N].T,np.ones(N))[0]
    xx=np.linspace(0,1,40001); psi=cumulative_trapezoid(b(xx)/D,xx,initial=0); exact=trapezoid(np.exp(-psi)*cumulative_trapezoid(np.exp(psi),xx,initial=0)/D,xx)
    fit=least_squares(lambda z:expit(np.exp(z[0])*(t-z[1]))-q,[1,mean+.25],bounds=([-8,-20],[8,20]),ftol=1e-12,gtol=1e-12,xtol=1e-12)
    logistic=expit(np.exp(fit.x[0])*(t-fit.x[1])); orig=expit(15*(t-.3)); rms=lambda a:np.sqrt(trapezoid(a*a,t)/8)
    median=np.interp(.5,q,t) if q[-1]>=.5 else np.nan
    return dict(s=s,N=N,Q=Q,mean=mean,exact=exact,median=median,rmse=rms(q-logistic),original=rms(q-orig),mass=mass,fitrate=np.exp(fit.x[0]),fitmid=fit.x[1],q=q,logistic=logistic)
rows=[]
for s in [0,.3,.6,.8]:
    for N in [100,200,400]: rows.append(run(s,N))
base=rows[2]['q']; keys=['s','N','Q','mean','exact','median','rmse','original','mass','fitrate','fitmid','geometry']
for r in rows:r['geometry']=np.sqrt(trapezoid((r['q']-base)**2,t)/8)
with open(out/'results.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=keys,extrasaction='ignore');w.writeheader();w.writerows(rows)
for r in rows: print(' '.join(f'{r[k]:.7g}' for k in keys))
fig,ax=plt.subplots(figsize=(7,4.3)); ax.plot(t,expit(15*(t-.3)),':',color='black',label='Published logistic (numerical parameters)')
for r in rows[2::3]: ax.plot(t,r['q'],label=f"Area stenosis {r['s']:.0%}")
ax.set(xlabel='Dimensionless time',ylabel='Cumulative response',ylim=(0,1.03));ax.legend();fig.tight_layout();fig.savefig(out/'response.png',dpi=220);plt.close(fig)
fig,ax=plt.subplots(figsize=(7,4.3));
for r in rows[2::3]: ax.plot(t,r['q']-r['logistic'],label=f"Area stenosis {r['s']:.0%}")
ax.axhline(0,color='black',lw=.7);ax.set(xlabel='Dimensionless time',ylabel='Response minus fitted logistic');ax.legend();fig.tight_layout();fig.savefig(out/'residual.png',dpi=220);plt.close(fig)
