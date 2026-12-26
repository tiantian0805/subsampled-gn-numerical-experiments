"""Check the stored data via direct small solves, including QR regression."""
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from numpy.linalg import svd,qr,solve,norm
base=Path(__file__).resolve().parent
p=loadmat(base/'fixture.mat')
A,V=p['A'],p['V']
sig=np.arange(1.,33)**(-.75)
j=p['perm'].astype(int).ravel()-1
summary=np.genfromtxt(base/'pilot.csv',names=True,delimiter=',')
for row in summary:
    t=int(row['t']);J=j[:t]; C=A[:,J]*np.sqrt(64/t)
    D=(sig[:,None]**2*V[J].T)*np.sqrt(64/t)
    U=svd(D,False)[0][:,:min(32,t)]
    _,tau,R=svd(sig[:,None]*U,False); U=U@R.T
    X=np.diag(sig)-(sig[:,None]*U)@U.T
    G=U.T@D; Q,R=qr(G[:5].T); delta=solve(R,(G[5:]@Q).T).T
    Ri=solve(R,np.eye(5))
    K=delta.T@delta+norm(G[5:]-delta@G[:5])**2/2*(Ri@Ri.T)
    w=np.diag(solve(np.eye(5)+K,K))
    bf=norm(X)**2+sum(tau[5:len(tau)-3]**2)+w@(tau[:5]**2-tau[-1]**2)
    assert abs(bf-row['BF'])<1e-10
    errors=[]
    for O in np.moveaxis(p['omega'+str(t)],2,0):
        Phi=qr(C@O)[0];Z=A.T@Phi
        psi,r=qr(C.T@Phi)
        Y=C@psi@solve(r.T,Z.T); W=qr(Z)[0]
        U,ds,Vh=svd(np.sqrt(64/t)*W[J],False)
        D=(np.sqrt(64/t)*V[J].T@U/ds)@Vh
        x=V.T@W;beta=norm(D-x@(x.T@D),2)
        F=A-(A@W)@W.T; E=A-Y
        errors.append([norm(F)**2,norm(E)**2,norm(E,2)**2,np.hypot(1,beta)])
        # Paired rank-k theorem
        def cut(M):
            u,s,v=svd(M,False);return (u[:,:5]*s[:5])@v[:5]
        assert norm(A-cut(A-F))<=norm(A-cut(Y))+1e-10
    vals=np.array([row[x] for x in ['Fsq','Esq','E2sq','point']])
    print('t',t,'max abs discrepancy',max(abs(np.mean(errors,axis=0)-vals)))
    assert np.allclose(np.mean(errors,axis=0),vals,rtol=1e-10)
