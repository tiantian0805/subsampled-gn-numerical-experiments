function run_all(profile,out)
% run_all('quick') or run_all('paper'). No external data required.
if nargin<1, profile='quick'; end
profile=validatestring(profile,{'quick','paper'}); big=strcmp(profile,'paper');
if nargin<2, out=fullfile(pwd,['results_' profile]); end
if ~isfolder(out), mkdir(out); end
gn_selftest(); rng(20261222,'twister');
metadata=struct('profile',profile,'version',version,'platform',computer,'rng',rng);
save(fullfile(out,'config.mat'),'metadata');
replay(out); endpoints(out,big); boundary(out,big); sweep(out,big); benchmark(out,big); rank_cases(out); plot_diagnostics(out);
fprintf('Files written in %s\n',out);
end

function replay(out)
base=fullfile(fileparts(mfilename('fullpath')),'..','checks');
p=load(fullfile(base,'fixture.mat')); tab=readtable(fullfile(base,'pilot.csv'));
ratios=[]; rows=[]; sig=(1:32)'.^(-.75);
for t=[12 24 48 63]
    J=p.perm(1:t); b=gn_bounds(p.A,J,5,3,p.V,sig); bank=p.(['omega' num2str(t)]);
    x=zeros(size(bank,3),6);
    for j=1:size(bank,3)
        O=bank(:,:,j);
        [L,R,z]=gn_family(p.A,5,3,'sgN',t,'col',J,O);
        d=gn_metrics(p.A,L,R,z,5,p.V);
        [P,Q]=gn_family(p.A,5,3,'psgN',t,'col',J,O);
        x(j,:)=[norm(p.A-P*Q','fro')^2 d.E2 norm(p.A-L*R',2)^2 d.point d.gram d.truncDefect];
    end
    ratios=[ratios;t*ones(size(x,1),1) (1:size(x,1))' sqrt(x(:,2)./x(:,1)) x(:,4)]; %#ok<AGROW>
    i=tab.t==t;
    assert(max(abs([mean(x(:,2))-tab.Esq(i),b.cstar-tab.c(i),b.weighted-tab.weighted(i)]))<2e-6);
    rows=[rows;t mean(x(:,1:4),1) std(x(:,2))/sqrt(size(x,1)) max(x(:,5:6),[],1) b.cstar b.ambient b.BF b.weighted b.simple b.spectral b.blockF]; %#ok<AGROW>
end
writeout(out,'pilot_ratios',ratios,'t draw RF point');
writeout(out,'replay',rows,'t meanF2 meanE2 meanSpec2 meanPoint seE2 maxGram maxTrunc cstar ambient BF weighted simple spectral blockF');
end

function endpoints(out,big)
s=8; r=s+1; J=1:r; reps=4+60*big; rows=[];
levels=[1e-4 3e-4 1e-3 3e-3 .01 .03 .1 .3 .6 .9];
for e=levels
    h=(1-e)*ones(r,1); h(2)=1+e;
    A=[diag(sqrt(h/2)),diag(sqrt(1-h/2))];
    Z=eye(r); Z=Z(:,2:end); Z(:,1)=[sqrt(h(2)/2);sqrt(h(1)/2);zeros(r-2,1)];
    b=gn_bounds(A,J,5,3,A',ones(r,1));
    for rep=0:reps
        for method=1:2
            if method==1
                name='sgN'; O=Z./sqrt(h);
            else
                name='ssgN'; O=A'*Z;
            end
            if rep>0, O=randn(size(O)); end
            [L,R,z]=gn_family(A,5,3,name,r,'col',J,O);d=gn_metrics(A,L,R,z,5,A');
            rho=1/sqrt(1-e^2);
            if rep==0, assert(max(abs([d.RF d.R2 d.point]-rho))<1e-9); end
            rows=[rows;e method rep d.RF d.R2 d.excess d.excess/e^2 d.point b.cstar rho hypot(1,e/(1-e)) d.gram]; %#ok<AGROW>
        end
    end
end
writeout(out,'endpoint',rows,'epsilon method draw RF R2 excess scaled point cstar rho crude gram');
x=rows(rows(:,2)==1 & rows(:,3)==0,:); y=rows(rows(:,2)==1 & rows(:,3)>0,:);
fig=figure('Visible','off','Color','w','Position',[50 50 940 365]);
subplot(1,2,1); semilogy(x(:,1),x(:,11),'k--',x(:,1),x(:,10),'b-',x(:,1),x(:,4),'ro',x(:,1),x(:,5),'k+',y(:,1),y(:,4),'.','MarkerSize',6);
xlabel('Distortion');ylabel('Error ratio');legend('Crude','Sharp','F, equality','2, equality','F, random','Location','northwest');grid on
subplot(1,2,2); loglog(x(:,1),x(:,6),'bo-',x(:,1),.5*x(:,1).^2,'k--',y(:,1),y(:,6),'.');
xlabel('Distortion');ylabel('Frobenius ratio minus one');legend('Equality','Quadratic','Random','Location','northwest');grid on
print(fig,fullfile(out,'endpoint.png'),'-dpng','-r180');close(fig)
end

function boundary(out,big)
n=40;s=8;k=5;nr=128+3968*big; rows=zeros(4*nr,7);a=0; sums=[];
for t=s+[0 1 2 8]
    J=1:t; block=zeros(nr,2);
    for j=1:nr
        [P,Q,zz]=gn_family(eye(n),k,s-k,'ssgN',t,'col',J);
        [L,R]=gn_family(eye(n),k,s-k,'sgN',t,'col',J);
        block(j,:)=[norm(eye(n)-P*Q','fro')^2,norm(eye(n)-L*R','fro')^2];
        a=a+1; rows(a,:)=[t,j,block(j,:),zz.q,zz.sigmaMin,zz.tol];
    end
    y=sort(block(:,1)); target=Inf; sample=NaN;
    if t>s+1, target=n-s+s*(n-t)/(t-s-1); sample=mean(y); end
    sums=[sums;t median(y),y(ceil(.9*nr)),y(ceil(.99*nr)),max(y),target,sample,max(abs(block(:,2)-(n-s))),sum(rows(a-nr+1:a,5)<s)]; %#ok<AGROW>
end
writeout(out,'moments',rows,'t draw ssgN2 sgN2 q sigmaMin tol');
writeout(out,'quantiles',sums,'t median q90 q99 maximum theoryMean2 sampleMean2 sgNDeviation numDropped');
rows=[];
for lambda=[1 10 100]
    A=[eye(12) lambda*eye(12) zeros(12,1);zeros(1,24) 1];
    [L,R,z]=gn_family(A,5,3,'sgN',12,'col',1:12);
    b=gn_bounds(A,1:12,5,3); d=gn_metrics(A,L,R,z,5);
    assert(abs(d.E2-(1+4*(1+lambda^2)))<1e-7);
    rows=[rows;lambda b.cstar b.ambient d.D2 d.E2]; %#ok<AGROW>
end
writeout(out,'separation',rows,'lambda cstar ambient D2 E2');
end

function sweep(out,big)
if big
    r=500;n=1000;k=30;ell=10; levels=[80 160 320 500 700 900 1000]; nr=20;
else
    r=40;n=80;k=5;ell=3; levels=[12 24 40 65 80]; nr=3;
end
[V,~]=qr(randn(n,r),0); sig=(1:r)'.^(-.75); A=sig.*V';s=k+ell;
methods={'gN','psgN','ssgN','sgN'}; a=0; rows=struct([]); logs=struct([]);
orders=zeros(n,nr);
for j=1:nr
    perm=randperm(n); orders(:,j)=perm(:); O0=randn(n,s); Oall=randn(n,s);
    for t=levels
        J=perm(1:t); O=Oall(1:t,:); b=gn_bounds(A,J,k,ell,V,sig);
        b.t=t; b.draw=j; if isempty(logs), logs=b; else, logs(end+1)=b; end %#ok<AGROW>
        for m=1:4
            Om=O; if m==1 || m==3, Om=O0; end
            [L,R,z]=gn_family(A,k,ell,methods{m},t,'col',J,Om);
            d=gn_metrics(A,L,R,z,k,V);
            if m<=2
                ref{m}=L*R'; %#ok<AGROW>
                d.pairDefect=NaN;
            else
                d.pairDefect=abs(norm(A-ref{m-2},'fro')^2-d.F2)/norm(A,'fro')^2;
            end
            d.t=t; d.draw=j; d.method=methods{m}; d.sampleRank=b.d; d.dist=b.dist;
            d.cstar=NaN; d.ambient=NaN;
            if m==4, d.cstar=b.cstar; d.ambient=b.ambient; end
            a=a+1; if a==1, rows=d; else, rows(a)=d; end %#ok<AGROW>
        end
    end
end
save(fullfile(out,'sweep_design.mat'),'V','sig','orders');
writetable(struct2table(rows),fullfile(out,'sweep.csv'));
writetable(struct2table(logs),fullfile(out,'bounds.csv'));
fig=figure('Visible','off','Color','w','Position',[50 50 950 380]);
sg=rows(strcmp({rows.method},'sgN')); y=zeros(numel(levels),6); e=zeros(numel(levels),4);
for j=1:numel(levels)
    g=sg([sg.t]==levels(j));
    y(j,:)=median([[g.RF]' [g.R2]' [g.point]' [g.cstar]' [g.ambient]' [g.dist]'],1);
    for m=1:4
        z=rows([rows.t]==levels(j) & strcmp({rows.method},methods{m}));
        e(j,m)=median([z.rankF]);
    end
end
subplot(1,2,1);semilogy(levels,y(:,1:5),'o-');grid on;xlabel('t');ylabel('Median factor');legend('R_F','R_2','Pointwise','Restricted','Ambient');
subplot(1,2,2);plot(levels,e,'o-');grid on;xlabel('t');ylabel('Median relative rank-k error');legend(methods);
print(fig,fullfile(out,'sweep.png'),'-dpng','-r180');close(fig)
end
function writeout(folder,name,M,headers)
writetable(array2table(M,'VariableNames',strsplit(headers)),fullfile(folder,[name '.csv']));
end
