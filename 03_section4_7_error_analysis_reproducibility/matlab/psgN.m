function [L,V,info]=psgN(A,k,ell,t,varargin)
% psgN   Optional arguments: mode, J, Omega, relative core tolerance.
% L*V' is the untruncated product. Empty optional arguments select defaults.
[L,V,info]=gn_family(A,k,ell,'psgN',t,varargin{:});
end
