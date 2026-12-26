function tab=application_trial(A,k,ell,t,seed,mode,task)
% One paired trial of the four v7 methods and rSVD. Use multiple seeds.
% task='cur', 'image', or 'matrix'. For images, provide doubles in [0,1].
if nargin<6 || isempty(mode), mode='auto'; end
if nargin<7, task='matrix'; end
task=validatestring(task,{'cur','image','matrix'});
if strcmp(task,'image'), assert(max(A(:))<=1 && min(A(:))>=0); end
if strcmp(mode,'auto')
    mode='col'; if size(A,1)>size(A,2), mode='row'; end
end
rng(seed,'twister'); s=k+ell; n=size(A,2); if strcmp(mode,'row'), n=size(A,1); end
J=randperm(n,t); O0=randn(n,s); O=randn(t,s); names={'gN','psgN','ssgN','sgN','rSVD'};
Or=O0; if strcmp(mode,'row'), Or=randn(size(A,2),s); end
rows=struct([]); nf=norm(A,'fro');
for i=randperm(5)
    name=names{i}; Om=O0; if i==2 || i==4, Om=O; end
    tic0=tic;
    if i==5
        [Q,~]=qr(A*Or,0); [U,S,R]=svd(Q'*A,'econ'); L=Q*(U*S);
    else
        [L,R]=gn_family(A,k,ell,name,t,mode,J,Om);
    end
    tf=toc(tic0); tic1=tic;
    if strcmp(task,'cur')
        [C,U,B]=gn_cur(A,L,R,k); td=toc(tic1); Y=(C*U)*B;
    else
        [U,S,V]=small_svd(L,R,k); td=toc(tic1); Y=U*S*V';
    end
    err=norm(A-Y,'fro'); db=NaN; score=NaN;
    if strcmp(task,'image')
        db=10*log10(numel(A)/(err^2));
        if exist('ssim','file')==2, score=ssim(Y,A,'DynamicRange',1,'Radius',1.5); end
    end
    x=struct('method',name,'seed',seed,'k',k,'ell',ell,'t',t,'factorSec',tf,...
        'postprocessSec',td,'relativeF',err/nf,'PSNR',db,'SSIM',score);
    if isempty(rows), rows=x; else, rows(end+1)=x; end %#ok<AGROW>
end
tab=struct2table(rows);
end
