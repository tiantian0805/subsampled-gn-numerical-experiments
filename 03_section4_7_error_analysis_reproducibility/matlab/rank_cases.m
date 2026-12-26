function rank_cases(out)
% Complete and deficient primary samples and a secondary rank-loss example.
rows=struct([]); a=0;
for j=0:4
    A=[zeros(6,4) eye(6)]; A(1:j,1:j)=eye(j); J=1:4;
    O=randn(4,3); O0=randn(10,3);
    for method={'gN','psgN','ssgN','sgN'}
        name=method{1}; Om=O0;
        if any(strcmp(name,{'sgN','psgN'})), Om=O; end
        [L,R,z]=gn_family(A,1,2,name,4,'col',J,Om);
        m=gn_metrics(A,L,R,z,1); m.method=name; m.sampleRank=j;
        a=a+1; if a==1, rows=m; else, rows(a)=m; end %#ok<AGROW>
        if strcmp(name,'sgN') && j<=3, assert(abs(m.E2-(6-j))<1e-9); end
    end
end
A=eye(4); [L,R,z]=gn_family(A,1,2,'ssgN',3,'col',1:3,A(:,[1 2 4]));
m=gn_metrics(A,L,R,z,1); m.method='ssgN-fixed'; m.sampleRank=3; rows(a+1)=m;
writetable(struct2table(rows),fullfile(out,'ranks.csv'));
end
