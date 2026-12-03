% Generates balco2017_model1a.csv: muon model 1A of Balco (2017), alpha = 1,
% computed with the MATLAB code that accompanies the paper.
% Run from this folder, next to an unzipped copy of the code archive:
%   wget http://hess.ess.washington.edu/repository/muons2016/muons_code_20170106.zip
%   unzip muons_code_20170106.zip
%   octave-cli balco2017_model1a.m
% The archive is not redistributed with TCNtools (GPL-2 only code).
% interp1q.m in this folder replaces the MATLAB function missing in Octave.
addpath('muons_code_20170106/common');

% Nuclide constants as in tcn_params()$muon_model1a (sigma0 in cm2)
cst = struct();
cst.Be10 = struct('Natoms', 2.006e22, 'k_neg', 0.00191 * 0.704 * 0.1828, 'sigma0', 0.280e-30);
cst.Al26 = struct('Natoms', 1.003e22, 'k_neg', 0.0133 * 0.296 * 0.6559, 'sigma0', 3.89e-30);
cst.C14 = struct('Natoms', 2.006e22, 'k_neg', 0.134 * 0.704 * 0.1828, 'sigma0', 0);
cst.Ne21 = struct('Natoms', 1.003e22, 'k_neg', 0, 'sigma0', 0.79e-27 / 190);
nuclides = fieldnames(cst);

pressures = [1013.25 900 750 600 500];
depths = [0 1 5 10 50 100 200 500 1000 2000 5000 1e4 2e4 5e4 1e5 1.5e5 1.9e5];

fid = fopen('balco2017_model1a.csv', 'w');
fprintf(fid, 'nuclide,pressure,depth,phi,R,Ebar,P_fast,P_neg\n');
for k = 1:numel(nuclides)
  n = nuclides{k};
  for p = pressures
    o = P_mu_total_alpha1(depths, p, cst.(n), 'yes');
    for i = 1:numel(depths)
      fprintf(fid, '%s,%.2f,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n', n, p, ...
              depths(i), o.phi(i), o.R(i), o.Ebar(i), o.P_fast(i), o.P_neg(i));
    end
  end
end
fclose(fid);

% alpha = 0.75 (P_mu_total.m), Be10 with the model 1A alpha = 0.75 fit of
% Balco (2017) Table 1: f* = 0.00157, sigma0 = 0.739 microbarn
c75 = struct('Natoms', 2.006e22, 'k_neg', 0.00157 * 0.704 * 0.1828, 'sigma0', 0.739e-30);
fid = fopen('balco2017_model1a_alpha075.csv', 'w');
fprintf(fid, 'nuclide,pressure,depth,P_fast,P_neg\n');
for p = pressures
  o = P_mu_total(depths, p, c75, 'yes');
  for i = 1:numel(depths)
    fprintf(fid, 'Be10,%.2f,%.10g,%.10g,%.10g\n', p, depths(i), o.P_fast(i), o.P_neg(i));
  end
end
fclose(fid);
