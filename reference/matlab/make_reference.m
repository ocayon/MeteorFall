function make_reference(stage, out_dir, tfg_dir)
% MAKE_REFERENCE  Run the original 2020 thesis MATLAB code and store reference
% outputs (and wall-clock timings) for the Python port.
%
%   make_reference('quick')          wind profile, atmosphere samples, orbit
%                                    (initial-recording method), and single
%                                    trajectories without fragmentation
%   make_reference('fragmentation')  one full fragmentation run of the
%                                    Table 5 baseline with a fixed rand()
%                                    sequence (stored alongside)
%
% The backward-integration orbit is produced by the script
% make_reference_backward.m (the thesis script clears its workspace).
%
% The thesis code is copied from TFG_DIR (default D:\TFG\PROGRAMA) to a
% temporary folder and run there, with the overrides in ./overrides
% (SPICE path, no plotting, controllable rand, choice of fragmentation
% routine). The original folders are not modified.

here = fileparts(mfilename('fullpath'));
if nargin < 2 || isempty(out_dir)
    out_dir = fullfile(here, '..', '..', 'data', 'hamburg_2018', 'matlab_reference');
end
if nargin < 3 || isempty(tfg_dir)
    tfg_dir = 'D:\TFG\PROGRAMA';
end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
out_dir = char(java.io.File(out_dir).getCanonicalPath());
setappdata(0, 'ref_out_dir', out_dir);

global REF_LOG REF_KEEP_TRAJ REF_RAND REF_RAND_POS %#ok<GVMIS>
REF_RAND = []; REF_RAND_POS = 0; REF_LOG = struct([]); REF_KEEP_TRAJ = false;

matlab_version = version;

switch stage
    case 'quick'
        setup_workdir(fullfile(tfg_dir, 'HamburgMeteorite'), here, 'meteorfall_ref_quick');
        DATA = baseline_data();

        % Wind
        tic; WND = wind_data(DATA); t_wind_load = toc;
        tic; [v_x, v_y, v_z, z] = wind_interp(WND, DATA.LAT2, DATA.LON2); t_wind_interp = toc;
        wind_profile = struct('z', z, 'v_x', v_x, 'v_y', v_y, 'v_z', v_z);
        wind_subset = WND;

        % Atmosphere: NRLMSISE-00 at the end point (used for all altitudes
        % by the Python legacy table) and at the start point for comparison
        alt = 0:250:150000;
        rho_end = zeros(size(alt)); T_end = rho_end; rho_start = rho_end;
        tic
        for k = 1:numel(alt)
            [Tk, rk] = atmosnrlmsise00(alt(k), DATA.LAT2, DATA.LON2, DATA.year, DATA.dayofyear, DATA.utsec);
            rho_end(k) = rk(6); T_end(k) = Tk(2);
        end
        t_msis_per_call = toc / numel(alt);
        for k = 1:numel(alt)
            [~, rk] = atmosnrlmsise00(alt(k), DATA.LAT1, DATA.LON1, DATA.year, DATA.dayofyear, DATA.utsec);
            rho_start(k) = rk(6);
        end
        z_coesa = 0:500:30000; p_coesa = zeros(size(z_coesa));
        for k = 1:numel(z_coesa)
            [~, ~, p_coesa(k), ~] = atmoscoesa(z_coesa(k));
        end
        atmosphere = struct('alt', alt, 'rho_end', rho_end, 'T_end', T_end, ...
            'rho_start', rho_start, 'z_coesa', z_coesa, 'p_coesa', p_coesa);

        % Geodesy check
        P1 = lla2ecef([DATA.LAT1, DATA.LON1, DATA.H1]);
        P2 = lla2ecef([DATA.LAT2, DATA.LON2, DATA.H2]);

        % Orbit (initial-recording method, thesis Table 6 column 2)
        tic; [sma, ecc, inc, nu, argp, raan] = orbit_elem(DATA); t_orbit = toc;
        [r_earth, v_earth] = earthposition(datestr(strcat(string(DATA.year),'-',string(DATA.month),'-', ...
            string(DATA.day),{' '},string(DATA.hour),':',string(DATA.minute),':',string(DATA.second))));
        orbit = struct('sma', sma, 'ecc', ecc, 'inc', inc, 'nu', nu, 'argp', argp, 'raan', raan, ...
            'r_earth_ssb_km', r_earth, 'v_earth_ssb_kms', v_earth);

        % Single trajectories without fragmentation
        D1 = DATA; D1.P_s1 = 1e15;
        REF_LOG = struct([]); REF_KEEP_TRAJ = true;
        tic; END_wind = onetrajectory(D1, WND); t_single_wind = toc;
        log_single_wind = REF_LOG;
        D2 = D1; D2.wind = 0;
        REF_LOG = struct([]);
        tic; END_nowind = onetrajectory(D2, WND); t_single_nowind = toc;
        log_single_nowind = REF_LOG;

        timings = struct('wind_load', t_wind_load, 'wind_interp', t_wind_interp, ...
            'msis_per_call', t_msis_per_call, 'orbit', t_orbit, ...
            'single_wind', t_single_wind, 'single_nowind', t_single_nowind);
        cd(out_dir);
        save(fullfile(out_dir, 'quick.mat'), 'DATA', 'wind_profile', 'wind_subset', 'atmosphere', ...
            'P1', 'P2', 'orbit', 'END_wind', 'END_nowind', 'log_single_wind', 'log_single_nowind', ...
            'timings', 'matlab_version', '-v7');
        disp(timings)
        disp(orbit)

    case 'fragmentation'
        setup_workdir(fullfile(tfg_dir, 'HamburgMeteorite'), here, 'meteorfall_ref_frag');
        DATA = baseline_data();
        WND = wind_data(DATA);
        rng(20200115, 'twister');
        rand_sequence = builtin('rand', 1, 100000);
        REF_RAND = rand_sequence; REF_RAND_POS = 0;
        REF_LOG = struct([]); REF_KEEP_TRAJ = false;
        tic; END = onetrajectory(DATA, WND); t_run = toc;
        n_rand_used = REF_RAND_POS;
        frag_log = REF_LOG;
        REF_RAND = [];
        cd(out_dir);
        save(fullfile(out_dir, 'fragmentation.mat'), 'DATA', 'END', 'frag_log', 'rand_sequence', ...
            'n_rand_used', 't_run', 'matlab_version', '-v7');
        fprintf('fragmentation run: %d breakups, %d ground fragments, %d rand draws, %.1f s\n', ...
            END.n_frag, numel(END.mf), n_rand_used, t_run);

    otherwise
        error('unknown stage %s', stage);
end
end

function DATA = baseline_data()
% Thesis Table 5 baseline: m0 = 150 kg (Sec. 7.1), strength 0.3 MPa (Sec. 7.1),
% 2-fragment model. The saved results/no_sens runs match this configuration.
DATA = initial_data();
DATA.atm = 2;
DATA.wind = 1;
DATA.m0 = 150;
DATA.Ki = 0.0046;
DATA.sigma = 0.004e-6;
DATA.rhom = 3400;
DATA.P_s1 = 0.3e6;
DATA.alpha = 0.25;
DATA.V0 = 15.83;
DATA.frag_variant = 'two';
end

function setup_workdir(src, here, name)
work = fullfile(tempdir, name);
if exist(work, 'dir'), rmdir(work, 's'); end
mkdir(work);
copyfile(fullfile(src, '*.m'), work);
copyfile(fullfile(src, '*.mat'), work);
if exist(fullfile(src, 'wind_data'), 'dir')
    copyfile(fullfile(src, 'wind_data'), fullfile(work, 'wind_data'));
end
copyfile(fullfile(here, 'overrides', '*.m'), work, 'f');
cd(work);
rehash;
end
