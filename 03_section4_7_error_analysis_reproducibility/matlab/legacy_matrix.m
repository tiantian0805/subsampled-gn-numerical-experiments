function A=legacy_matrix(m,n,i,seed)
% New explicit convention for v7 A1--A3. Each support is uniform of fixed
% cardinality, nonzeros are independent Gaussians before column normalization.
rng(seed,'twister'); j=1:n; p=[2 1 .5]; c=[1e4 1e3 1e2];
w=j.^(-p(i)); w(1:min(n,20))=c(i)*w(1:min(n,20));
X=draw(m,n); Y=draw(n,n); A=full((X*spdiags(w',0,n,n))*Y');
end
function X=draw(m,n)
a=max(1,round(.025*m)); ids=zeros(a,n); G=randn(a,n); G=G./vecnorm(G);
for j=1:n, ids(:,j)=randperm(m,a)'; end
X=sparse(ids(:),repelem((1:n)',a),G(:),m,n);
end
