function [L,V,info]=sgN(A,k,ell,t,varargin)
% sgN   Optional arguments: mode, J, Omega, relative core tolerance.
% L*V' is the untruncated product. Empty optional arguments select defaults.
[L,V,info]=gn_family(A,k,ell,'sgN',t,varargin{:});
end
