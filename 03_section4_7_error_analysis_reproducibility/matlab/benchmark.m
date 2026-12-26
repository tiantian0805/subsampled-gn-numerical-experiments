function benchmark(out,big)
% Paired comparisons. Two panels, common width and approximately equal
% leading costs in full dense products. Sampled products reported separately.
p=load(fullfile(out,'sweep_design.mat')); A=p.sig.*p.V';
[m,n]=size(A); k=5; ell=3; nr=3; ts=[12 40 80];
if big, k=30; ell=10; nr=20; ts=[80 160 320 500 700 900 1000]; end
names={'gN','psgN','ssgN','sgN','rSVD0','rSVD1','threeView','RRSVD','Rsub','GN','SGNtol','singleQR','GNrc'};
products=[3 2 2 1 2 4 3 2 1 2 2 2 4]; local=[0 1 2 3 0 0 0 0 1 0 0 0 0];
s=k+ell; pextra=ell; rows=struct([]); a=0; Va=p.V(:,1:k); Ua=eye(m,k);
for t=ts
    for panel=1:2
        if panel==2 && t~=ts(2), continue; end
        for j=0:nr
            cap=min(m,t); widths=s*ones(size(products));
            if panel==2
                widths=max(k+2,floor((3*s-pextra*ismember(1:numel(products),10:12))./products));
                widths=min(widths,cap);
            end
            u=max(widths); v=max(widths(10:12))+pextra;
            bank=struct('J',randperm(n,t),'I',randperm(m,min(t,m)),...
                'O',randn(n,u),'Op',randn(t,u),'Or',randn(m,max(u,v)));
            for i=randperm(numel(names))
                h=widths(i); token=tic;
                [L,R]=method_run(A,k,h,pextra,t,i,bank);
                factor=toc(token); token=tic;
                [U,S,V]=small_svd(L,R,k); trunc=toc(token);
                if j==0, continue; end
                E=A-L*R'; Ek=A-U*S*V';
                x=struct('method',names{i},'panel',panel,'t',t,'draw',j,'width',h,...
                    'fullUnits',h*products(i)+pextra*ismember(i,10:12),...
                    'sampleUnits',h*local(i),'tRows',min(t,m),...
                    'factorSec',factor,'truncSec',trunc,'totalSec',factor+trunc,...
                    'rawF',norm(E,'fro')/norm(A,'fro'),'rawSpec',norm(E,2)/p.sig(1),...
                    'rankF',norm(Ek,'fro')/norm(A,'fro'),'rankSpec',norm(Ek,2)/p.sig(1),...
                    'optF',norm(p.sig(k+1:end))/norm(p.sig),'optSpec',p.sig(k+1)/p.sig(1),...
                    'sinLeft',norm(U-Ua*(Ua'*U),2),'sinRight',norm(V-Va*(Va'*V),2));
                a=a+1; if a==1, rows=x; else, rows(a)=x; end %#ok<AGROW>
                if i==1 && panel==1
                    [P,Q]=method_run(A,k,h,pextra,t,7,bank);
                    assert(norm(L*R'-P*Q','fro')/norm(A,'fro')<1e-8);
                end
            end
        end
    end
end
writetable(struct2table(rows),fullfile(out,'comparison.csv'));
end

function [L,R]=method_run(A,k,h,p,t,i,b)
O=b.O(:,1:h); Y=b.Or(:,1:h);
switch i
    case {1,2,3,4}
        names={'gN','psgN','ssgN','sgN'};
        if i==2 || i==4, O=b.Op(:,1:h); end
        [L,R]=gn_family(A,k,h-k,names{i},t,'col',b.J,O);
    case {5,6}
        [Q,~]=qr(A*O,0);
        if i==6, [P,~]=qr(A'*Q,0); [Q,~]=qr(A*P,0); end
        [U,S,R]=svd(Q'*A,'econ'); L=Q*(U*S);
    case 7
        [Q,~]=qr(A*O,0); [R,~]=qr(A'*Q,0); L=A*R;
    case {8,9}
        if i==8, C=A; else, C=A(b.I,:); Y=b.Or(1:numel(b.I),1:h); end
        [P,~]=qr(C'*Y,0); [Q,T]=qr(A*P,0);
        [U,S,V]=svd(T,'econ'); L=Q*(U*S); R=P*V;
    case {10,11,12}
        Y=b.Or(:,1:h+p); X=A*O; Z=Y'*A;
        if i==10
            [Q,T]=qr(Y'*X,0);
            assert(rcond(T)>0,'GN requires a full-column-rank core.');
            L=X/T; R=Z'*Q;
        elseif i==11
            C=Y'*X; tol=sqrt(eps)*norm(C,2);
            L=X*pinv(C,tol); R=Z';
        else
            [L,~]=qr(X,0); [Q,T]=qr(Y'*L,0); R=(T\(Q'*Z))';
        end
    case 13
        [Q1,~]=qr(A*O,0); [Q2,~]=qr(A'*Y,0);
        X=A*Q2; R=A'*Q1; [Q,T]=qr(X,0); L=X*pinv((Q1'*Q)*T);
end
end
