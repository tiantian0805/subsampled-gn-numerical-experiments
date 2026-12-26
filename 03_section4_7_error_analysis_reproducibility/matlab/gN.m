function [L,V,info]=gN(A,k,ell,mode,Omega,rtol)
% GN   Full gN. Optional mode='col','row','auto'. Supply [] for defaults.
if nargin<4, mode='auto'; end
if nargin<5, Omega=[]; end
if nargin<6, rtol=[]; end
[L,V,info]=gn_family(A,k,ell,'gN',[],mode,[],Omega,rtol);
end
