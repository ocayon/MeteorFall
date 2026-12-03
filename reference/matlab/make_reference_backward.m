% MAKE_REFERENCE_BACKWARD  Run the thesis backward-integration orbit
% (PROGRAMA/Orbit_calculation/onetrajectory.m, thesis Table 6 column 1) in a
% temporary copy with the harness overrides, and store the result.
% Run from this folder:  matlab -batch "make_reference_backward"

ref_here = fileparts(mfilename('fullpath'));
ref_tfg = getenv('TFG_PROGRAMA');
if isempty(ref_tfg), ref_tfg = 'D:\TFG\PROGRAMA'; end
ref_out = fullfile(ref_here, '..', '..', 'data', 'hamburg_2018', 'matlab_reference');
if ~exist(ref_out, 'dir'), mkdir(ref_out); end
ref_out = char(java.io.File(ref_out).getCanonicalPath());
setappdata(0, 'ref_out', ref_out);

ref_work = fullfile(tempdir, 'meteorfall_ref_backward');
if exist(ref_work, 'dir'), rmdir(ref_work, 's'); end
mkdir(ref_work);
copyfile(fullfile(ref_tfg, 'Orbit_calculation', '*.m'), ref_work);
copyfile(fullfile(ref_tfg, 'Orbit_calculation', '*.mat'), ref_work);
copyfile(fullfile(ref_here, 'overrides', 'earthposition.m'), ref_work, 'f');
cd(ref_work); rehash;

setappdata(0, 'ref_t0', tic);
onetrajectory;            % thesis script: clear; integrate back to 1000 km; orbital elements
t_run = toc(getappdata(0, 'ref_t0'));

orbit_backward = struct('sma', sma, 'ecc', ecc, 'inc', inc, 'nu', nu, 'argp', argp, 'raan', raan);
state_1000km = y(end, :);
t_1000km = t(end);
matlab_version = version;
save(fullfile(getappdata(0, 'ref_out'), 'backward.mat'), 'orbit_backward', 'state_1000km', ...
    't_1000km', 't_run', 'DATA', 'matlab_version', '-v7');
disp(orbit_backward)
fprintf('backward run: %.1f s\n', t_run);
