% Generates cronuscalc_st.csv, cronuscalc_lm.csv and cronuscalc_lm_tdsf.csv
% (reference values for test-scaling.R).
% Run from a folder next to a clone of CRONUScalc at commit cdbc8f2:
%   git clone https://bitbucket.org/cronusearth/cronus-calc
%   octave-cli cronuscalc_scaling.m
% then prepend the comment header of each CSV file.
addpath('../cronus-calc/common/production');

% St: stone2000.m, spallation (Fsp = 1) and muons (Fsp = 0)
lat = [0 5 -12.3 25 33.3 -45 55 60 64.1 -77.5 90];
P   = [1013.25 950 870.2 800 700 600 500 1013.25 900 680 1000];
[LL, PP] = meshgrid(lat, P); LL = LL(:)'; PP = PP(:)';
sp = stone2000(LL, PP, 1); mu = stone2000(LL, PP, 0);
fid = fopen('cronuscalc_st_raw.csv', 'w');
fprintf(fid, 'latitude,pressure,spallation,muons\n');
for i = 1:numel(LL), fprintf(fid, '%.4f,%.4f,%.12g,%.12g\n', LL(i), PP(i), sp(i), mu(i)); end
fclose(fid);

% Lm: stone2000Rcsp.m on a rigidity grid (not vectorised in pressure)
rc = [0 0.3 0.93125 1.7 2.5 5 8.38 10 12 14 14.9 15.5 16 18.25 20 21];
fid = fopen('cronuscalc_lm_raw.csv', 'w');
fprintf(fid, 'pressure,rigidity,spallation\n');
for p = [1013.25 900 750 600 480]
  s = stone2000Rcsp(p, rc);
  for i = 1:numel(rc), fprintf(fid, '%.4f,%.5f,%.12g\n', p, rc(i), s(i)); end
end
fclose(fid);

% Full chain: get_tdsf.m SF_Lm (geomagnetic history + rigidity + scaling)
c = load('../cronus-calc/common/production/pmag_consts.mat'); consts = c.pmag_consts;
slat = [45.2 -16.5 0 64.1];
slon = [5.7 -68.1 0 -21.9];
spre = [850 560 1013.25 990];
fid = fopen('cronuscalc_lm_tdsf_raw.csv', 'w');
fprintf(fid, 'latitude,longitude,pressure,time,spallation\n');
for k = 1:numel(slat)
  smp = struct(); smp.lat = slat(k); smp.long = slon(k); smp.pressure = spre(k); smp.elevation = 0; smp.scaling = 'lm';
  o = get_tdsf(smp, consts);
  idx = unique([1:10:80, 81:200:numel(o.tv), numel(o.tv)]);
  for i = idx, fprintf(fid, '%.4f,%.4f,%.4f,%.1f,%.12g\n', slat(k), slon(k), spre(k), o.tv(i), o.SF_Lm(i)); end
end
fclose(fid);
