"""Run from any location. NumPy and Matplotlib. Raw residual squares are saved."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import ScalarFormatter
here=Path(__file__).resolve().parent
rng=np.random.default_rng(28643)
n=40;s=8;R=4096; A=np.eye(n)
def trial(C,O,shared):
    Phi=np.linalg.qr(C@O if shared else O)[0]
    Psi,T=np.linalg.qr(C.T@Phi)
    U,S,V=np.linalg.svd(T.swapaxes(-1,-2),full_matrices=False)
    tol=s*np.spacing(S[:,0]); assert np.all(S[:,-1]>tol)
    L=(C@Psi)@(V.swapaxes(-1,-2)/S[:,None,:])@U.swapaxes(-1,-2)
    E=A-L@Phi.swapaxes(-1,-2)
    return (E**2).sum((1,2)), S[:,-1],tol
rows=[];summary=[];vals=[]
for t in (8,9,10,16):
    C=A[:,:t]*np.sqrt(n/t)
    X,mins,tol=trial(C,rng.normal(size=(R,n,s)),False)
    Y,_,_=trial(C,rng.normal(size=(R,t,s)),True)
    err=np.max(np.abs(Y-(n-s)))
    assert err<1.e-10
    rows.append(np.column_stack([np.full(R,t),np.arange(R)+1,X,Y,mins,tol]))
    target=np.inf if t<=s+1 else n-s+s*(n-t)/(t-s-1)
    summary.append([t,np.median(X),*np.quantile(X,[.90,.99],method='inverted_cdf'),X.max(),target,X.mean() if t>s+1 else np.nan,err])
    vals.append(np.sort(X))
np.savetxt(here/'moments.csv',np.vstack(rows),delimiter=',',header='t,draw,ssgN2,sgN2,sigmaMin,tol',comments='')
np.savetxt(here/'quantiles.csv',np.array(summary),delimiter=',',header='t,median,q90,q99,maximum,theoryMean2,sampleMean2,sgNDeviation',comments='')
print(np.array(summary))
plt.rcParams.update({'font.size':9.5,'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'axes.labelcolor':'#203950','axes.edgecolor':'#4c6673'})
fig,ax=plt.subplots(1,2,figsize=(7.6,3.18),layout='constrained')
x=np.genfromtxt(here/'draws.csv',delimiter=',',names=True)
b=np.genfromtxt(here/'pilot.csv',delimiter=',',names=True)
c=['#136F76','#C7542C','#4864A2','#764575']
a=ax[0]
a.set_title('(a)  Amplification in sgN',loc='left',fontsize=10.7)
a.set_xticks([0,1,2,3],labels=['12','24','48','63'])
for off,key,col,sym,label in [(-.11,'point',c[0],'o',r'$c(W)$'),(.11,'RF',c[2],'s',r'$R_F$')]:
    y=np.array([np.quantile((x['point'] if key=='point' else np.sqrt(x['Esq']/x['Fsq']))[x['t']==t],[.05,.5,.95]) for t in b['t']])
    a.errorbar(np.arange(4)+off,y[:,1],yerr=[y[:,1]-y[:,0],y[:,2]-y[:,1]],fmt=sym,ms=4,capsize=3,color=col,label=label)
a.scatter(range(4),b['c'],color=c[1],marker='D',s=22,label=r'$c_*$')
a.axhline(1,color='#959595',linestyle='--',lw=.75)
a.set(xlabel='Selected columns  $t$',ylabel='Factor',ylim=(.85,4.23))
a.legend(loc='upper right',fontsize=8);a.grid(axis='y',alpha=.18)
a=ax[1];a.set_title('(b)  Squared error of ssgN on $I_{40}$',loc='left',fontsize=10.7)
for i,(t,y) in enumerate(zip([8,9,10,16],vals)):
    a.step(y,np.arange(R,0,-1)/R,where='pre',label=f'$t={t}$',color=c[i],lw=1.4,linestyle=['-','--','-.',':'][i])
a.set(xscale='log',yscale='log',xlabel=r'Squared error  $x$',ylabel=r'Fraction with $\|E\|_F^2\geq x$')
a.grid(which='major',alpha=.18);a.legend(loc='upper right',fontsize=8)
fig.savefig(here/'diagnostics.pdf')
fig.savefig(here/'diagnostics.png',dpi=160)
