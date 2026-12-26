function [U,S,V]=small_svd(L,R,k)
% Rank-k SVD of L*R' without assembling the large product.
[Q,X]=qr(L,0); [P,Y]=qr(R,0);
[U,S,V]=svd(X*Y','econ'); j=1:min(k,size(S,1));
U=Q*U(:,j); S=S(j,j); V=P*V(:,j);
end
