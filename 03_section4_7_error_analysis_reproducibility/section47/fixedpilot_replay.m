function fixedpilot_replay(out)
% FIXEDPILOT_REPLAY  Rebuild Table tab:fixedpilot (Section 4.7) from source.
%
% Requires the sibling ../matlab folder on the MATLAB path. Run from any folder:
%   addpath('../matlab'); fixedpilot_replay('.');
%
% Parameter set stated in Section 4.7: A = diag(i^(-3/4)) V', V is the
% orthonormalized 120x40 Gaussian frame, one fixed permutation of 120
% columns, t = 12,24,48,90,119, s = 10 (k = 6, ell = 4), 512 independent
% primary Gaussian draws per column set, MATLAB R2022a / twister / 20261222.
%
% The order in which the frame, the permutation and the draws are generated
% is not specified in the manuscript; the order used here is one admissible
% replay (see section47/README.md). Bounds depend only on A and J, hence are
% exactly reproducible; Monte Carlo means depend on the draw sequence.
if nargin < 1, out = pwd; end
if out(1) ~= '/', out = fullfile(pwd,out); end
if ~isfolder(out), mkdir(out); end
% On macOS the delivery folder name contains colons ("26:11:24"), which
% MATLAB's pathsep would split inside addpath. Changing the current folder
% instead puts ../matlab on the path without parsing a colon-separated string.
here = fileparts(mfilename('fullpath'));
start = pwd;
cd(fullfile(here,'..','matlab'));
c = onCleanup(@() cd(start));

rng(20261222,'twister');
n = 120; r = 40; k = 6; ell = 4; s = k + ell;
[V,~] = qr(randn(n,r),0);   % 120x40 orthonormal frame
sg = (1:r)'.^(-.75);
A = diag(sg)*V';
perm = randperm(n);
ts = [12 24 48 90 119];
draws = 512;

rows = zeros(numel(ts),14);
for it = 1:numel(ts)
    t = ts(it); J = perm(1:t);
    b = gn_bounds(A,J,k,ell,V,sg);
    F2 = zeros(draws,1); E2 = zeros(draws,1); Sp2 = zeros(draws,1);
    gram = zeros(draws,1); trunc = zeros(draws,1); point = zeros(draws,1);
    for j = 1:draws
        O = randn(t,s);
        [L,R,z] = gn_family(A,k,ell,'sgN',t,'col',J,O);
        d = gn_metrics(A,L,R,z,k,V);
        F2(j) = d.F2; E2(j) = d.E2;
        Sp2(j) = norm(A-L*R',2)^2;
        gram(j) = d.gram; trunc(j) = d.truncDefect; point(j) = d.point;
    end
    rows(it,:) = [t b.d b.cstar b.ambient b.dist mean(F2) mean(E2) ...
        std(E2)/sqrt(draws) mean(Sp2) b.weighted b.simple b.spectral ...
        max(gram) max(trunc)];
    fprintf('t=%3d d=%2d c*=%7.3f b=%7.3f dist=%6.3f F=%7.4f E=%7.4f SE=%8.5f W=%8.4f S=%8.4f\n', ...
        rows(it,[1:8 10:11]));
end
hdr = {'t','d','cstar','ambient','dist','meanF2','meanE2','seE2','meanSpec2', ...
       'weighted','scalar','spectralBound','maxGram','maxTrunc'};
T = array2table(rows,'VariableNames',hdr);
writetable(T,fullfile(out,'fixedpilot_replay.csv'));
fprintf('Wrote %s\n',fullfile(out,'fixedpilot_replay.csv'));
end
