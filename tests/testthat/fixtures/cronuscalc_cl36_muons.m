% Generates cronuscalc_cl36_muons.csv (reference values for test-prod_muons.R):
% 36Cl production by muons on Ca in pure calcite at sea level, as computed by
% CRONUScalc (comppars36.m: Sato muon fluxes of muonfluxsato.m, alpha = 1,
% beta = 1) with the St muon parameters of st/production/physpars.m.
% Run from a folder next to a clone of CRONUScalc at commit cdbc8f2:
%   git clone https://bitbucket.org/cronusearth/cronus-calc
%   octave-cli cronuscalc_cl36_muons.m
% then prepend the comment header of the CSV file.
addpath('../cronus-calc/common/production'); addpath('../cronus-calc/st/production');
pp = physpars();
z = [0 10 100 500 1000 2000 5000 10000 20000 50000];
f = muonfluxsato(z, 1013.25, 0, pp.SPhiInf, pp, 'yes');
fc = 1.90 / (1.90 + 0.36 + 3 * 1.00);   % compound factor of Ca in CaCO3 (pp.table col. 12)
N = 6.02214076e23 / 100.086;             % Ca atoms per gram of CaCO3
Pneg = f.R .* pp.k_negpartial36Ca .* fc .* pp.fstar36Ca;
Ebar = 7.6 + 321.7 .* (1 - exp(-8.059e-6 .* z)) + 50.7 .* (1 - exp(-5.05e-7 .* z));
Pfast = f.phi .* Ebar .* pp.sigma036Ca .* N;
fid = fopen('cronuscalc_cl36_muons_raw.csv', 'w');
fprintf(fid, 'depth,muon_stop,muon_fast\n');
for i = 1:numel(z), fprintf(fid, '%g,%.10g,%.10g\n', z(i), Pneg(i), Pfast(i)); end
fclose(fid);
