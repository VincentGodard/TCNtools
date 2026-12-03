function yi = interp1q(x, y, xi)
% Stand-in for MATLAB's interp1q, missing from Octave (>= 7): linear
% interpolation, NaN outside the range of x. Used only to run the
% reference code of Balco (2017) in balco2017_model1a.m.
yi = interp1(x, y, xi, 'linear');
end
