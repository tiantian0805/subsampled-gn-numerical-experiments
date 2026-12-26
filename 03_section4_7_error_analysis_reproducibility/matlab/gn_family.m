function [L,V,z] = gn_family(A,k,ell,method,t,mode,J,Omega,rtol)
% GN_FAMILY  v7 Algorithms 3-2 to 3-5, output L*V' BEFORE rank-k truncation.
% [L,V,z]=gn_family(A,k,ell,'sgN',t,'auto'); use [] for optional arguments.
% z is in working (column) coordinates. In row mode the working matrix is A'.
if nargin<6 || isempty(mode), mode='auto'; end
if nargin<7, J=[]; end
if nargin<8, Omega=[]; end
if nargin<9, rtol=[]; end
method=validatestring(method,{'gN','psgN','ssgN','sgN'});
mode=validatestring(mode,{'col','row','auto'});
assert(isreal(A) && isa(A,'double') && ismatrix(A),'Use real doubles.');
s=k+ell;
assert(isscalar(k) && isscalar(ell) && k>=1 && ell>=2 && all(fix([k ell])==[k ell]) && s<=min(size(A)));
if strcmp(mode,'auto')
    mode='col'; if size(A,1)>size(A,2), mode='row'; end
end
isrowmode=strcmp(mode,'row');
if isrowmode, A=A'; end
n=size(A,2);
sp=any(strcmp(method,{'psgN','sgN'})); ss=any(strcmp(method,{'ssgN','sgN'}));
if sp || ss
    assert(isscalar(t) && t>=s && t<=n && fix(t)==t);
    if isempty(J), J=randperm(n,t); end
    J=double(J(:)');
    assert(numel(unique(J))==t && numel(J)==t && all(J==fix(J) & J>=1 & J<=n));
else
    J=[]; t=n;
end
h=n; if sp, h=t; end
if isempty(Omega), Omega=randn(h,s); end
assert(isequal(size(Omega),[h,s]) && isreal(Omega));
if sp, C=sqrt(n/t)*A(:,J); X=C*Omega; else, X=A*Omega; end
if ss && ~sp, C=sqrt(n/t)*A(:,J); end
[Phi,Rx]=qr(X,0);
if ss
    Y=C'*Phi;
else
    Z=A'*Phi; Y=Z;
end
[Psi,R]=qr(Y,0);
if ss, W=C*Psi; Z=A'*Phi; else, W=A*Psi; end
% In column mode the core is Phi'*C*Psi=R' (C=A in a full fit).
% In row mode transpose the same calculation on A'.
% Retain the pseudoinverse of the triangular factor, even in the full solve.
sv=svd(R);
if isempty(rtol)
    tol=s*eps(sv(1));
else
    assert(isscalar(rtol) && isfinite(rtol) && rtol>=0); tol=rtol*sv(1);
end
if isrowmode, L=Z; V=W*pinv(R,tol)'; else, L=W*pinv(R',tol); V=Z; end
if nargout>2
    z=struct('Phi',Phi,'Rx',Rx,'Z',Z,'Y',Y,'Psi',Psi,'R',R,'J',J,...
        'q',sum(sv>tol),'tol',tol,'sigmaMin',sv(end),'mode',mode,'method',method,...
        'products',3-double(sp)-double(ss));
end
end
