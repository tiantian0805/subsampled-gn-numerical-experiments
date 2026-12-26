"""Independent, reproducible numerical checks. Python 3, NumPy and SciPy only."""
from pathlib import Path
import csv
import numpy as np
from numpy.linalg import norm,svd,eigvalsh,pinv,qr,solve
from scipy.optimize import minimize_scalar
from scipy.io import savemat
out=Path(__file__).resolve().parent
f=lambda X:norm(X,'fro')
sq=lambda X:f(X)**2
op=lambda X:norm(X,2)
orth=lambda X:qr(X,mode='reduced')[0]
rng=np.random.default_rng(73129)
def run(A,J,O,method):
    C=np.sqrt(A.shape[1]/len(J))*A[:,J]
    X=(C if method in ('sgN','psgN') else A)@O
    P=orth(X);Z=A.T@P
    B=C if method in ('sgN','ssgN') else A
    Y=B.T@P; V,R=qr(Y)
    Yhat=B@V@pinv(R.T)@Z.T
    # independent effective projector from retained right singular vectors
    _,s,Vt=svd(Y,False); h=np.linalg.matrix_rank(Z) if np.any(Z) else 0
    q=sum(s>max(Y.shape)*np.spacing(s[0]))
    W=orth(Z@Vt.T[:,:q]);P0=svd(Z,False)[0][:,:h]
    E=A-Yhat;F=A-(A@P0)@P0.T;Re=A-(A@W)@W.T
    L=Re-F;D=E-Re
    return E,F,L,D,W,q
def check():
    x=np.array([1,0,0,np.sqrt(5)]);y=np.array([0,2,1,0])
    A=np.outer(x,x)+np.outer(y,y)+np.diag([0,0,10,0])
    print('SPSD residual squares and spectral errors',[(round(sq(A-np.outer(v,v)),7),op(A-np.outer(v,v))) for v in (x,y)])
    j=np.arange(1.,101)
    print('harmonic optimum',norm(1/j[10:])/norm(1/j))
    A=np.eye(4);J=np.arange(3);O=A[:,[0,1,3]]
    E,F,L,D,W,q=run(A,J,O,'ssgN')
    assert q==2 and np.isclose(sq(L),1) and np.isclose(norm(E[:,2]),1)
    for d in [0,1,2,3]:
        A=np.zeros((6,10));A[:,4:]=np.eye(6);A[:d,:d]=np.eye(d)
        E,*_=run(A,np.arange(4),rng.normal(size=(4,3)),'sgN')
        assert np.isclose(sq(E),6-d)
    for e in [.0001,.001,.01,.1,.3,.6,.9]:
        s=8;r=s+1;h=np.full(r,1-e);h[1]=1+e
        A=np.hstack((np.diag(np.sqrt(h/2)),np.diag(np.sqrt(1-h/2))))
        Z=np.eye(r)[:,1:];Z[:,0]=np.r_[np.sqrt(h[1]/2),np.sqrt(h[0]/2),np.zeros(r-2)]
        for mode,O in [('sgN',Z/np.sqrt(h)[:,None]),('ssgN',A.T@Z)]:
            E,F,L,D,W,q=run(A,np.arange(r),O,mode)
            assert f(E@E.T-F@F.T/(1-e**2))<1e-11
            if mode=='sgN':print('endpoint',e,f(E)/f(F),sq(D)/(f(F)*(f(E)+f(F))*e**2))
    for lam in (1,10,100):
        A=np.zeros((13,25));A[:12,:12]=np.eye(12);A[:12,12:24]=lam*np.eye(12);A[-1,-1]=1
        E,F,L,D,W,q=run(A,np.arange(12),rng.normal(size=(12,8)),'sgN')
        assert f(D)<1e-10 and np.isclose(sq(E),1+4*(1+lam**2))
def bounds(A,J,V,k,s):
    r=V.shape[1]; t=len(J);n=A.shape[1];B=A[:,J];T=pinv(B)@np.delete(A,J,axis=1)
    H=n/t*V[J].T@V[J]
    U,g,_=svd(A.T@B*np.sqrt(n/t),False)
    d=min(r,t);U=U[:,:d]
    _,tau,R=svd(A@U,False);U=U@R.T
    D=V.T@U; HD=H@D
    a=D.T@HD; b=HD.T@HD
    fun=lambda z:-eigvalsh(2*z*a-z*z*b)[0]
    val=minimize_scalar(fun,bounds=(0,2/eigvalsh(a)[0]),method='bounded',options={'xatol':1e-12})
    c=max(1.,1/np.sqrt(-val.fun))
    if d==r:
        lo,hi=eigvalsh(H)[[0,-1]]
        assert abs(c-(lo+hi)/(2*np.sqrt(lo*hi)))<1e-6
    C=A-A@U@U.T;G=U.T@A.T@B*np.sqrt(n/t)
    H1=G[:k]@G[:k].T
    Delta=solve(H1,G[:k]@G[k:].T).T
    K=Delta.T@Delta+sq(G[k:]-Delta@G[:k])/(s-k-1)*solve(H1,np.eye(k))
    w=np.diag(solve(np.eye(k)+K,K))
    m=lambda a:w@(tau[:k]**2-a*a)
    bf=sq(C)+sum(tau[k:d-s+k]**2)+m(tau[-1])
    b2=min(op(A)**2,bf,op(C)**2+tau[k]**2+m(tau[k]))
    sig=svd(A,compute_uv=False)
    tail=lambda j:sum(sig[j:]**2)
    w=np.minimum(svd(T,compute_uv=False)[:min(s,r-s)]**2,c*c-1)
    bw=bf+sum(dif*min(j*b2,bf-tail(s+j)) for j,dif in enumerate(-np.diff(np.r_[w,0]),1))
    bs=c*c*bf-(c*c-1)*tail(2*s)
    assert bf-1e-9<=bw<=bs+1e-9 and c*c<=1+op(T)**2+1e-8
    return c,np.sqrt(1+op(T)**2),bf,bw,bs,b2,c*c*b2
def pilot():
    r,n,k,s=32,64,5,8
    V=orth(rng.normal(size=(n,r)))
    A=np.diag(np.arange(1,r+1)**(-.75))@V.T
    perm=rng.permutation(n)
    rows=[];raw=[];maxdef=0;per=[];fixture={'A':A,'V':V,'perm':perm+1}
    for t in (12,24,48,63):
        J=perm[:t];c,b,bf,bw,bs,b2,be=bounds(A,J,V,k,s)
        norms=[];bank=[]
        for j in range(512):
            O=rng.normal(size=(t,s));O0=rng.normal(size=(n,s))
            bank.append(O)
            if j==0 and t==24:fixture.update(O=O,O0=O0)
            for met,om in [('gN',O0),('ssgN',O0),('psgN',O),('sgN',O)]:
                E,F,L,D,W,q=run(A,J,om,met)
                if j==0 and t==24:fixture[met]=A-E
                defect=f(E@E.T-F@F.T-L@L.T-D@D.T)/sq(A)
                maxdef=max(maxdef,defect)
                if met in ('gN','psgN'):ref=E
                else:assert f(F-ref)<1e-10
            GW=V@(n/t*(V[J].T@W[J]));cw=op(solve(W.T@GW,GW.T))
            assert max(op(E)/op(F),f(E)/f(F))<=cw+1e-8 and cw<=c+1e-8
            norms.append([sq(F),sq(E),op(F)**2,op(E)**2,cw])
            raw.append([t,j+1,*norms[-1]])
        fixture['omega'+str(t)]=np.stack(bank,axis=-1)
        means=np.mean(norms,axis=0);se=np.std(norms,axis=0,ddof=1)/np.sqrt(len(norms))
        rows.append([t,c,b,bf,bw,bs,b2,be,*means,*se])
    print('max Gram defect',maxdef)
    for name,header,data in [('pilot','t c b BF weighted simple B2 spectral Fsq Esq F2sq E2sq point seF seE seF2 seE2 sepoint',rows),('draws','t draw Fsq Esq F2sq E2sq point',raw)]:
        with (out/(name+'.csv')).open('w') as file:
            w=csv.writer(file);w.writerow(header.split());w.writerows(data)
    savemat(out/'fixture.mat',fixture,oned_as='row')
if __name__=='__main__':
    check();pilot()
