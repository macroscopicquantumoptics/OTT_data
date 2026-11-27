function beam = buildTrapBeam(params)
%
%   beam = buildTrapBeam(params)
%
% params.trapType selects which of the three traps to build:
%
%   'bottle_single'     - original single-sided (traveling) bottle beam
%   'gaussian_standing'  - counter-propagating Gaussian standing wave
%   'bottle_standing'    - counter-propagating bottle-beam standing wave
%
% For 'bottle_single', params.Gaussian_LGaussian:
%   0 -> two co-propagating Gaussian beams ("gaussian gaussian" option not really useful)
%   1 -> Gaussian - Laguerre-Gaussian bottle beam (always use this one)
%
% The returned beam is normalized to unit OTT power (beam.power = 1) and
% left in the 'regular' basis

addpath('./ott-master');

if ~isfield(params, 'trapType') || isempty(params.trapType)
    trapType = 'bottle_single';
else
    trapType = params.trapType;
end

switch trapType

    case 'gaussian_standing'
        % Counter-propagating Gaussian standing wave
        NA_gaussian          = 0.30;
        phi_gaussian         = pi;
        gaussianPolarisation = [1 0];

        beam = buildGaussianStandingWave(NA_gaussian, gaussianPolarisation, ...
            phi_gaussian, params.n_medium, params.wl_0, params.Nmax);

    case 'bottle_standing'
        % Counter-propagating bottle-beam standing wave
        NA1  = 0.311;
        NA2  = 0.5703;
        p2   = 2.082;
        phi_bottle             = pi;
        bottlePol_forward      = [1  1i];
        bottlePol_backwardSeed = [1 -1i];

        beam = buildBottleStandingWave(NA1, NA2, p2, ...
            bottlePol_forward, bottlePol_backwardSeed, phi_bottle, ...
            params.n_medium, params.wl_0, params.Nmax);

    case 'bottle_single'
        if isfield(params, 'Gaussian_LGaussian') && params.Gaussian_LGaussian == 0
            % ---- two co-propagating Gaussian beams ----
            w1 = 0.5   * 1e-6; % [m] waist of the first Gaussian beam
            w2 = 0.9667* 1e-6; % [m] waist of the second Gaussian beam
            NA1 = 1 * sin(params.wl_0 / pi / w1 / 1);
            NA2 = 1 * sin(params.wl_0 / pi / w2 / 1);

            beam1 = ott.BscPmGauss('NA', NA1, 'polarisation', [1 1i], ...
                'index_medium', 1, 'wavelength0', params.wl_0, 'Nmax', 20, 'power', 1);
            beam2 = ott.BscPmGauss('NA', NA2, 'polarisation', [1 1i], ...
                'index_medium', 1, 'wavelength0', params.wl_0, 'Nmax', 20, 'power', 2.2);

            beam = beam1 - beam2;
        else
            % ---- Gaussian - Laguerre-Gaussian bottle beam (default) ----
            NA1 = 0.311;
            NA2 = 0.5703;

            beam1 = ott.BscPmGauss('NA', NA1, 'polarisation', [1 1i], ...
                'index_medium', 1, 'wavelength0', params.wl_0, 'Nmax', params.Nmax, 'power', 1);
            beam2 = ott.BscPmGauss('lg', [1 0], 'NA', NA2, 'polarisation', [1 1i], ...
                'index_medium', 1, 'wavelength0', params.wl_0, 'Nmax', params.Nmax, 'power', 2.082);

            beam = beam1 - beam2;
        end

    otherwise
        error('buildTrapBeam:unknownTrapType', ...
            'Unknown params.trapType: %s (use ''gaussian_standing'', ''bottle_standing'', or ''bottle_single'')', trapType);
end

beam.power = 1;
beam.basis = 'regular';

end


%%local helper builders 

function beam = buildGaussianStandingWave( ...
    NA, polarisation, phi, n_medium, wl_0, Nmax)
% Build two counter-propagating Gaussian beams with matching lab-frame
% linear polarization and add them coherently.
% The minus sign after rotateY(pi) compensates the global sign acquired by
% the transverse x polarization under a 180-degree y rotation. Therefore
% phi = 0 corresponds approximately to constructive overlap at the focus.

    beam_forward = ott.BscPmGauss( ...
        'NA',NA, ...
        'polarisation',polarisation, ...
        'index_medium',n_medium, ...
        'wavelength0',wl_0, ...
        'Nmax',Nmax, ...
        'power',1);

    beam_backward = beam_forward.rotateY(pi);
    beam_backward = -1*beam_backward;

    beam = beam_forward + exp(1i*phi)*beam_backward;

    beam.basis = 'regular';
end

function beam = buildBottleStandingWave( ...
    NA1, NA2, p2, ...
    pol_forward, pol_backwardSeed, ...
    phi, n_medium, wl_0, Nmax)
% Construct the original bottle beam in +z and an equivalent bottle beam
% in -z, then add the two COMPLETE bottle beams coherently.
% For circular polarization, the backward seed uses the opposite helicity
% BEFORE rotateY(pi). After rotation this matches the forward beam's
% laboratory-frame polarization so interference is retained.

    % ---------------- +z bottle ----------------
    g_forward = ott.BscPmGauss( ...
        'NA',NA1, ...
        'polarisation',pol_forward, ...
        'index_medium',n_medium, ...
        'wavelength0',wl_0, ...
        'Nmax',Nmax, ...
        'power',1);

    lg_forward = ott.BscPmGauss( ...
        'lg',[1 0], ...
        'NA',NA2, ...
        'polarisation',pol_forward, ...
        'index_medium',n_medium, ...
        'wavelength0',wl_0, ...
        'Nmax',Nmax, ...
        'power',p2);

    bottle_forward = g_forward - lg_forward;
    bottle_forward.power = 1;

    % ---------------- backward seed, initially +z ----------------
    g_backwardSeed = ott.BscPmGauss( ...
        'NA',NA1, ...
        'polarisation',pol_backwardSeed, ...
        'index_medium',n_medium, ...
        'wavelength0',wl_0, ...
        'Nmax',Nmax, ...
        'power',1);

    lg_backwardSeed = ott.BscPmGauss( ...
        'lg',[1 0], ...
        'NA',NA2, ...
        'polarisation',pol_backwardSeed, ...
        'index_medium',n_medium, ...
        'wavelength0',wl_0, ...
        'Nmax',Nmax, ...
        'power',p2);

    bottle_backwardSeed = g_backwardSeed - lg_backwardSeed;
    bottle_backwardSeed.power = 1;

    % Rotate the complete second bottle beam into -z.
    % The minus sign compensates the global transverse-field sign so phi
    % has the intuitive meaning: phi=0 gives constructive phase alignment.
    bottle_backward = bottle_backwardSeed.rotateY(pi);
    bottle_backward = -1*bottle_backward;

    % ---------------- coherent superposition ----------------
    beam = bottle_forward + exp(1i*phi)*bottle_backward;

    beam.basis = 'regular';
end
