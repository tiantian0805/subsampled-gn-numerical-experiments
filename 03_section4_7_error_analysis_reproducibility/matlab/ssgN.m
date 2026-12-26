function [L,V,info]=ssgN(A,k,ell,t,varargin)
% ssgN   Optional arguments: mode, J, Omega, relative core tolerance.
% L*V' is the untruncated product. Empty optional arguments select defaults.
[L,V,info]=gn_family(A,k,ell,'ssgN',t,varargin{:});
end
