function main_datagen_pulse_lfm_wb_0624()
% Generate the 5 s single-channel LFM record used by the Fig. 8 workflow.
% The orbit segment, waveform, and noise model follow the submitted run.

root = fileparts(mfilename('fullpath'));
cfg.gpsFile = 'new_geo_1230.txt';
cfg.orbitStartRow = 8170;
cfg.fs = 20e6;
cfg.Nf = 8192;                         % samples per PRI
cfg.Ns = 2441 * 5;                     % number of pulses
T = cfg.Ns*cfg.Nf/cfg.fs;				% CPI
cfg.PRI = cfg.Nf / cfg.fs;
cfg.Tp = 51.2e-6;
cfg.B = 18e6;
cfg.fc = 2e9;
cfg.src_llh_deg_m = [35.24, 116.35, 0];
cfg.SNR_dB = -5;                       % during the active part of a pulse

c = 299792458.0;
lambda = c / cfg.fc;
numSamples = cfg.Nf * cfg.Ns;
pulseSamples = round(cfg.Tp * cfg.fs);
cfg.Tp = pulseSamples / cfg.fs;
chirpRate = cfg.B / cfg.Tp;
pulseTime = (0:pulseSamples-1).' / cfg.fs;
tx_waveform = exp(1j * pi * chirpRate * (pulseTime - cfg.Tp/2).^2);

orbit = readmatrix(fullfile(root, cfg.gpsFile));
orbit = orbit(cfg.orbitStartRow:end,:);
orbitTime = orbit(:,1);
tStart = orbitTime(1);
tEnd = tStart + (numSamples-1) / cfg.fs;
assert(all(diff(orbitTime) > 0) && tEnd <= orbitTime(end), ...
    'The ephemeris must cover the full record with increasing time stamps.');

t = tStart + (0:numSamples-1).' / cfg.fs;
rs = zeros(numSamples, 3);
for k = 1:3
    rs(:,k) = interp1(orbitTime, orbit(:,k+1), t, 'pchip');
end

% The single receiver is at the platform position (zero element offset).
src_ecef = llh2ecef_wgs84(cfg.src_llh_deg_m);
delta = src_ecef - rs;
R = sqrt(sum(delta.^2, 2));
clear delta

% Apply the propagation delay and carrier phase at each receive sample.
uTx = mod(t - R/c - tStart, cfg.PRI);
active = uTx < cfg.Tp;
k0 = 2*pi*cfg.fc/c;
X_clean = zeros(numSamples, 1);
chirp = exp(1j * pi * chirpRate * (uTx(active) - cfg.Tp/2).^2);
X_clean(active) = chirp .* exp(-1j * k0 * R(active));
clear uTx active chirp R

noisePower = 10^(-cfg.SNR_dB/10);
noiseSigma = sqrt(noisePower/2);
X = X_clean + noiseSigma * (randn(size(X_clean)) + 1j*randn(size(X_clean)));
clear X_clean

sim = struct('cfg', cfg, 'c', c, 'lambda', lambda, 't', t, ...
    'tx_waveform', tx_waveform, 'rs_ecef', rs, 'src_ecef', src_ecef, 'X', X);
save(fullfile(root, 'Simulated_LFM_data.mat'), 'sim', '-v7.3');
end

function ecef = llh2ecef_wgs84(llh)
    a = 6378137.0;
    e2 = 6.69437999014e-3;
    lat = deg2rad(llh(1));
    lon = deg2rad(llh(2));
    h = llh(3);
    N = a / sqrt(1 - e2*sin(lat)^2);
    ecef = [(N+h)*cos(lat)*cos(lon), (N+h)*cos(lat)*sin(lon), ...
        (N*(1-e2)+h)*sin(lat)];
end
