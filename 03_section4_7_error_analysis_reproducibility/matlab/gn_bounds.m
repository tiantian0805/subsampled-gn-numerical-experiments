function b=gn_bounds(A,J,k,ell,V,sg)
% Column mode, fixed J. Exact formulas evaluated numerically. Diagnostics
% are deliberately outside timings. V and sg may be supplied from a compact SVD.
if nargin<6
    [~,S,V]=svd(A,'econ'); sg=diag(S); keep=sg>max(size(A))*eps(sg(1));
    sg=sg(keep); V=V(:,keep);
end
sg=sg(:); n=size(A,2); r=numel(sg); s=k+ell; t=numel(J);
assert(r>=s && ell>=2 && numel(unique(J))==t && t>=s);
B=A(:,J); N=A(:,setdiff(1:n,J,'stable')); a=n/t; S=svd(B);
tol=max(size(B))*eps(S(1)); d=sum(S>tol);
T=pinv(B,tol)*N; Np=N-B*T; H=a*(V(J,:)'*V(J,:)); H=(H+H')/2;
ev=eig(H); dist=max(abs(ev-1));
b=struct('d',d,'tolB',tol,'dist',dist,'cstar',NaN,'ambient',NaN,...
    'BF',NaN,'B2',NaN,'weighted',NaN,'simple',NaN,'spectral',NaN,...
    'blockF',NaN,'block2',NaN,'bestF',NaN,'best2',NaN,'fitResidual',NaN);
if d<=s
    b.bestF=norm(Np,'fro')^2; b.best2=norm(Np,2)^2;
    b.blockF=b.bestF; b.block2=b.best2;
    return
end
if isempty(T), st=zeros(0,1); b.ambient=1; else, st=svd(T); b.ambient=hypot(1,st(1)); end
% Compact row coordinates: V'*A'*A*S = diag(sg.^2)*V'*S.
Dp=sqrt(a)*(sg.^2.*V(J,:)');
[U,~,~]=svd(Dp,'econ'); U=U(:,1:d);
if d==r
    lo=min(ev); hi=max(ev);
    assert(lo>0,'Unresolved endpoint: inspect numerical rank.');
    c=(hi+lo)/(2*sqrt(hi*lo));
else
    HU=H*U; G1=U'*HU; G1=(G1+G1')/2; G2=HU'*HU;
    low=min(eig(G1)); assert(low>0,'Loss of positivity on the accessible space.');
    % Equivalent scalar minimization, with the full HU (not compressed H squared).
    fun=@(x) -min(eig(2*x*G1-x*x*G2));
    [~,val,flag]=fminbnd(fun,0,2/low,optimset('TolX',1e-12,'MaxFunEvals',180));
    assert(flag>0 && val<0,'Restricted factor unresolved.');
    c=max(1,1/sqrt(-val));
end
b.cstar=c;
[~,D,R]=svd(sg.*U,'econ'); tau=diag(D); U=U*R;
C=diag(sg)-(sg.*U)*U'; G=U'*Dp; G1=G(1:k,:); G2=G(k+1:end,:);
% Stable regression using an economy QR of G1'. Do not invert the covariance.
[Q,R]=qr(G1',0); Delta=(G2*Q)/R'; Gres=G2-Delta*G1;
b.fitResidual=norm(Gres*G1','fro')/max(realmin,norm(G,'fro')^2);
Ri=R\eye(k); K=Delta'*Delta+norm(Gres,'fro')^2/(ell-1)*(Ri*Ri');
L=(eye(k)+K)\K; m=@(x) diag(L)'*(tau(1:k).^2-x^2);
bf=norm(C,'fro')^2+sum(tau(k+1:d-s+k).^2)+m(tau(d));
b2=min([sg(1)^2,bf,norm(C,2)^2+tau(k+1)^2+m(tau(k+1))]);
b.BF=bf; b.B2=b2; b.spectral=c^2*b2;
tail=@(j) sum(sg(j+1:end).^2);
u=min([s,r-s,numel(st)]); w=zeros(u+1,1);
if u>0, w(1:u)=min(st(1:u).^2,max(0,c^2-1)); end
b.weighted=bf;
for j=1:u
    b.weighted=b.weighted+(w(j)-w(j+1))*min(j*b2,bf-tail(s+j));
end
b.simple=c^2*bf-(c^2-1)*tail(2*s);
lam=S(1:d); nu=sum(lam(k+1:end).^4)/(ell-1);
mb=@(x) sum(nu*(lam(1:k).^2-x^2)./(lam(1:k).^4+nu));
bbf=sum(lam(k+1:d-s+k).^2)+mb(lam(d));
bb2=min([lam(1)^2 bbf lam(k+1)^2+mb(lam(k+1))]);
b.blockF=norm(Np,'fro')^2+b.ambient^2*bbf;
b.block2=norm(Np,2)^2+b.ambient^2*bb2;
b.bestF=min(b.weighted,b.blockF); b.best2=min(b.spectral,b.block2);
end
