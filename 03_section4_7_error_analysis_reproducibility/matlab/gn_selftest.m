function gn_selftest()
rng(448,'twister'); A=randn(12,20); J=[1 2 4 6 9 10 11 12 14]; s=5;
for method={'gN','psgN','ssgN','sgN'}
    name=method{1}; h=size(A,2);
    if any(strcmp(name,{'psgN','sgN'})), h=numel(J); end
    O=randn(h,s);[L,R,z]=gn_family(A,3,2,name,9,'auto',J,O);
    [Lt,Rt]=gn_family(A',3,2,name,9,'auto',J,O);
    assert(norm(L*R'-(Lt*Rt')','fro')<1e-9);
    d=gn_metrics(A,L,R,z,3); assert(max([d.pyth,d.gram,d.truncDefect])<1e-10);
    C=A; if any(strcmp(name,{'ssgN','sgN'})), C=A(:,J); end
    assert(norm(L*R'-C*pinv(z.Phi'*C)*(z.Phi'*A),'fro')<1e-9);
end
A=eye(4); [L,R,z]=gn_family(A,1,2,'ssgN',3,'col',1:3,A(:,[1 2 4]));
d=gn_metrics(A,L,R,z,1); assert(z.q==2 && abs(d.L2-1)<1e-10);
for j=0:3
    A=[zeros(6,4),eye(6)]; A(1:j,1:j)=eye(j);
    [L,R]=gn_family(A,1,2,'sgN',4,'col',1:4);
    assert(abs(norm(A-L*R','fro')^2-(6-j))<1e-9);
end
A=randn(7,12); O=randn(12,7);
for name={'gN','sgN','psgN','ssgN'}
    [L,R]=gn_family(A,5,2,name{1},12,'col',1:12,O);
    assert(norm(A-L*R','fro')<1e-8);
end
path=fullfile(fileparts(mfilename('fullpath')),'..','checks','fixture.mat');
if isfile(path)
    p=load(path);
    for a={'gN','psgN','sgN','ssgN'}
        name=a{1}; O=p.O0;
        if any(strcmp(name,{'sgN','psgN'})), O=p.O; end
        [L,R]=gn_family(p.A,5,3,name,24,'col',p.perm(1:24),O);
        assert(norm(L*R'-p.(name),'fro')<1e-9);
    end
    b=gn_bounds(p.A,p.perm(1:24),5,3,p.V,(1:32)'.^(-.75));
    assert(abs(b.weighted-6.2400337007)<1e-6);
end
disp('gN family tests passed.')
end
