function [C,U,R,p,q]=gn_cur(A,L,V,k)
% Algorithm 5-1. DEIM pivots are global indices. For nonunique singular
% vectors or insufficient numerical rank, flag the data before comparing.
[W,S,Z]=small_svd(L,V,k);
assert(S(k,k)>max(size(A))*eps(S(1,1)),'Rank below k.');
p=deim(W); q=deim(Z); C=A(:,q); R=A(p,:);
U=(pinv(C)*A)*pinv(R);
end
function ix=deim(Q)
ix=zeros(size(Q,2),1);
for j=1:size(Q,2)
    v=Q(:,j);
    if j>1
        u=ix(1:j-1); X=Q(:,1:j-1); v=v-X*(X(u,:)\v(u)); v(u)=0;
    end
    [a,ix(j)]=max(abs(v)); assert(a>0);
end
end
