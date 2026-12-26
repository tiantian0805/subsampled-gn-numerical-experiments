function d=gn_metrics(A,L,R,z,k,Vr)
% Compute effective subspace using the SAME retained right singular subspace
% of Y as the triangular solve. Work in column coordinates throughout.
if strcmp(z.mode,'row'), A=A'; tmp=L; L=R; R=tmp; end
if nargin<6 || isempty(Vr)
    [~,S,V]=svd(A,'econ'); sg=diag(S);
    Vr=V(:,sg>max(size(A))*eps(sg(1)));
end
[Uz,Sz,~]=svd(z.Z,'econ'); a=diag(Sz);
h=sum(a>max(size(z.Z))*eps(a(1))); U=Uz(:,1:h);
[~,~,V]=svd(z.R,'econ'); W=qrthin(z.Z*V(:,1:z.q));
Yhat=L*R'; E=A-Yhat; F=A-(A*U)*U';
Re=A-(A*W)*W'; Loss=Re-F; D=E-Re;
nf=@(X) norm(X,'fro'); ns=@(X) norm(X,2);
[Uk,Sk,Vk]=small_svd(L,R,k); Yk=(Uk*Sk)*Vk'; Ek=A-Yk;
a2=max(realmin,nf(A)^2); norm2=max(realmin,ns(A));
d=struct('h',h,'q',z.q,'tol',z.tol,'sigmaMin',z.sigmaMin,...
    'F2',nf(F)^2,'L2',nf(Loss)^2,'D2',nf(D)^2,'E2',nf(E)^2,...
    'rawF',nf(E)/sqrt(a2),'rawSpec',ns(E)/norm2,'rankF',nf(Ek)/sqrt(a2),...
    'rankSpec',ns(Ek)/norm2,'gram',nf(E*E'-F*F'-Loss*Loss'-D*D')/a2,...
    'pyth',abs(nf(E)^2-nf(F)^2-nf(Loss)^2-nf(D)^2)/a2,...
    'truncDefect',abs(nf(Ek)^2-nf(Re)^2-nf(D+(Yhat-Yk))^2)/a2,...
    'rankShare',NaN,'obliqueShare',NaN,'RF',NaN,'R2',NaN,'excess',NaN,...
    'sminSW',NaN,'beta',0,'point',NaN);
if nf(E)>100*eps*sqrt(a2)
    d.rankShare=d.L2/d.E2; d.obliqueShare=d.D2/d.E2;
end
if nf(F)>100*eps*sqrt(a2) && ns(F)>100*eps*norm2
    d.RF=nf(E)/nf(F); d.R2=ns(E)/ns(F);
    d.excess=(d.L2+d.D2)/(nf(F)*(nf(E)+nf(F)));
end
if z.q>0 && any(strcmp(z.method,{'sgN','ssgN'}))
    ix=z.J; scale=sqrt(size(A,2)/numel(ix));
    [Us,Ds,Vs]=svd(scale*W(ix,:),'econ'); a=diag(Ds);
    d.sminSW=a(end);
    if a(end)>0
        % Vr'*S*(S'*W)^{dagger,T} = Vr'*G*W*Theta^{-1}
        C=(scale*Vr(ix,:)')*Us*diag(1./a)*Vs'; Z=Vr'*W;
        d.beta=ns(C-Z*(Z'*C));
        if h==z.q && h<size(Vr,2), d.point=hypot(1,d.beta); end
    else
        d.beta=Inf;
    end
elseif z.q>0
    d.sminSW=1; d.point=1;
end
end
function W=qrthin(X)
if isempty(X), W=zeros(size(X)); else, [W,~]=qr(X,0); end
end
