%% 04_band_comparison_per.m
% 10^6-event Packet Error Rate (PER) comparison: 865 MHz vs. 2.4 GHz
% Sweeps:
%   1) Link distance: 5 to 30 m
%   2) 2.4 GHz Wi-Fi airtime contention: 0% to 60%
%   3) 865 MHz correlation factor rho: 0.0 to 0.5
% Exports:
%   - Fig 6: PER vs. Distance (5-30 m) with 95% CI tail bounds
%   - Fig 7: PER vs. Wi-Fi Airtime (0-60%) with 95% CI tail bounds
%   - Fig 8: 865 MHz PER vs. Correlation rho (0-0.5) & Dual-Band/Hopping Gain
%   - Fig 9: Joint 2D Heatmap / Tail-Risk Summary (Distance x Interference)
%   - band_comparison_results.mat (for 05_hardware_overlay.m)

clear; clc; close all;

%% 1. Load Shared Config & Calibrated SNR Threshold (with standalone fallback)
cfg = struct();
if exist('config_params.m', 'file') == 2
    run('config_params.m');
end

if ~isfield(cfg, 'fc_subghz'),      cfg.fc_subghz      = 865e6;    end % 865 MHz (India ISM sub-GHz)
if ~isfield(cfg, 'fc_24ghz'),      cfg.fc_24ghz      = 2.412e9;  end % 2.4 GHz (Ch 1)
if ~isfield(cfg, 'tx_power_dbm'),  cfg.tx_power_dbm  = 14.0;     end % dBm
if ~isfield(cfg, 'rx_gain_db'),    cfg.rx_gain_db    = 0.0;      end % dBi
if ~isfield(cfg, 'tx_gain_db'),    cfg.tx_gain_db    = 0.0;      end % dBi
if ~isfield(cfg, 'noise_floor_dbm'), cfg.noise_floor_dbm = -98.0; end % Thermal + NF in Rx BW
if ~isfield(cfg, 'path_loss_exp'), cfg.path_loss_exp = 2.6;      end % Indoor/industrial NLOS exponent
if ~isfield(cfg, 'd_ref'),         cfg.d_ref         = 1.0;      end % Reference distance (m)
if ~isfield(cfg, 'fec_gain_db'),   cfg.fec_gain_db   = 4.5;      end % Coding + interleaving + MRC gain
if ~isfield(cfg, 'n_events'),      cfg.n_events      = 1e6;      end % 10^6 Monte Carlo events/point
if ~isfield(cfg, 'chunk_size'),    cfg.chunk_size    = 2e5;      end % Memory-safe batch size
if ~isfield(cfg, 'out_dir'),       cfg.out_dir       = 'outputs';  end

gamma_th_db = 6.5; % Default required SNR (dB) after equalization + FEC/MRC
if exist('fec_mrc_calibration.mat', 'file') == 2
    cal = load('fec_mrc_calibration.mat');
    if isfield(cal, 'gamma_th_db')
        gamma_th_db = cal.gamma_th_db;
    end
end

if ~exist(cfg.out_dir, 'dir')
    mkdir(cfg.out_dir);
end

rng(20261217, 'twister');

%% 2. Sweep Grids & Event Budget
N_trials     = round(cfg.n_events);
chunk_sz     = min(round(cfg.chunk_size), N_trials);
n_chunks     = ceil(N_trials / chunk_sz);

dist_vec     = linspace(5, 30, 6);        % [5, 10, 15, 20, 25, 30] m
wifi_vec     = 0:0.10:0.60;               % 0% to 60% Wi-Fi airtime occupancy
rho_vec      = 0:0.10:0.50;               % 0.0 to 0.5 sub-GHz correlation

% Nominal operating points for single-variable sweeps
d_nom        = 15.0;                      % 15 m nominal range
wifi_nom     = 0.25;                      % 25% Wi-Fi airtime in distance/rho sweeps
rho_nom      = 0.20;                      % 0.20 correlation in distance/wifi sweeps
imp_prob_sub = 0.015;                     % Impulsive burst probability on 865 MHz
imp_inr_db   = 18.0;                      % Impulse-to-noise ratio when burst hits

%% 3. Sweep 1: Distance (5 to 30 m)
n_d = numel(dist_vec);
per_865_d  = zeros(1, n_d); ci95_lo_865_d  = zeros(1, n_d); ci95_hi_865_d  = zeros(1, n_d);
per_24g_d  = zeros(1, n_d); ci95_lo_24g_d  = zeros(1, n_d); ci95_hi_24g_d  = zeros(1, n_d);
per_hop_d  = zeros(1, n_d); ci95_lo_hop_d  = zeros(1, n_d); ci95_hi_hop_d  = zeros(1, n_d);

fprintf('Running Sweep 1: Distance (5-30 m), %.0e events/point...\n', double(N_trials));
for idx = 1:n_d
    d_m = dist_vec(idx);
    [err865, err24g, errHop] = simulate_band_chunked( ...
        d_m, wifi_nom, rho_nom, imp_prob_sub, imp_inr_db, gamma_th_db, cfg, N_trials, chunk_sz, n_chunks);

    [per_865_d(idx), ci95_lo_865_d(idx), ci95_hi_865_d(idx)] = wilson_ci95(err865, N_trials);
    [per_24g_d(idx), ci95_lo_24g_d(idx), ci95_hi_24g_d(idx)] = wilson_ci95(err24g, N_trials);
    [per_hop_d(idx), ci95_lo_hop_d(idx), ci95_hi_hop_d(idx)] = wilson_ci95(errHop, N_trials);
end

%% 4. Sweep 2: 2.4 GHz Wi-Fi Airtime (0% to 60%)
n_w = numel(wifi_vec);
per_865_w  = zeros(1, n_w); ci95_lo_865_w  = zeros(1, n_w); ci95_hi_865_w  = zeros(1, n_w);
per_24g_w  = zeros(1, n_w); ci95_lo_24g_w  = zeros(1, n_w); ci95_hi_24g_w  = zeros(1, n_w);
per_hop_w  = zeros(1, n_w); ci95_lo_hop_w  = zeros(1, n_w); ci95_hi_hop_w  = zeros(1, n_w);

fprintf('Running Sweep 2: Wi-Fi Airtime (0-60%%), %.0e events/point...\n', double(N_trials));
for idx = 1:n_w
    w_occ = wifi_vec(idx);
    [err865, err24g, errHop] = simulate_band_chunked( ...
        d_nom, w_occ, rho_nom, imp_prob_sub, imp_inr_db, gamma_th_db, cfg, N_trials, chunk_sz, n_chunks);

    [per_865_w(idx), ci95_lo_865_w(idx), ci95_hi_865_w(idx)] = wilson_ci95(err865, N_trials);
    [per_24g_w(idx), ci95_lo_24g_w(idx), ci95_hi_24g_w(idx)] = wilson_ci95(err24g, N_trials);
    [per_hop_w(idx), ci95_lo_hop_w(idx), ci95_hi_hop_w(idx)] = wilson_ci95(errHop, N_trials);
end

%% 5. Sweep 3: 865 MHz Correlation Factor rho (0.0 to 0.5)
n_r = numel(rho_vec);
per_865_r  = zeros(1, n_r); ci95_lo_865_r  = zeros(1, n_r); ci95_hi_865_r  = zeros(1, n_r);
per_24g_r  = zeros(1, n_r); ci95_lo_24g_r  = zeros(1, n_r); ci95_hi_24g_r  = zeros(1, n_r);
per_hop_r  = zeros(1, n_r); ci95_lo_hop_r  = zeros(1, n_r); ci95_hi_hop_r  = zeros(1, n_r);

fprintf('Running Sweep 3: 865 MHz Correlation rho (0-0.5), %.0e events/point...\n', double(N_trials));
for idx = 1:n_r
    rho_val = rho_vec(idx);
    [err865, err24g, errHop] = simulate_band_chunked( ...
        d_nom, wifi_nom, rho_val, imp_prob_sub, imp_inr_db, gamma_th_db, cfg, N_trials, chunk_sz, n_chunks);

    [per_865_r(idx), ci95_lo_865_r(idx), ci95_hi_865_r(idx)] = wilson_ci95(err865, N_trials);
    [per_24g_r(idx), ci95_lo_24g_r(idx), ci95_hi_24g_r(idx)] = wilson_ci95(err24g, N_trials);
    [per_hop_r(idx), ci95_lo_hop_r(idx), ci95_hi_hop_r(idx)] = wilson_ci95(errHop, N_trials);
end

%% 6. Joint 2D Grid (Distance x Wi-Fi Airtime) for Fig 9
per_24g_2d = zeros(n_w, n_d);
per_865_2d = zeros(n_w, n_d);
for iw = 1:n_w
    for id = 1:n_d
        [e865, e24g, ~] = simulate_band_chunked( ...
            dist_vec(id), wifi_vec(iw), rho_nom, imp_prob_sub, imp_inr_db, gamma_th_db, cfg, N_trials, chunk_sz, n_chunks);
        per_865_2d(iw, id) = e865 / N_trials;
        per_24g_2d(iw, id) = e24g / N_trials;
    end
end

%% 7. Export Figures 6-9 with 95% CI Tail Bounds
% Fig 6: PER vs. Distance (5-30 m)
fig6 = figure('Name', 'Fig 6 - PER vs Distance', 'Color', 'w', 'Position', [100 100 820 520]);
plot_with_ci(dist_vec, per_865_d, ci95_lo_865_d, ci95_hi_865_d, '-o', [0.00 0.45 0.74], '865 MHz (Sub-GHz)');
hold on;
plot_with_ci(dist_vec, per_24g_d, ci95_lo_24g_d, ci95_hi_24g_d, '-s', [0.85 0.33 0.10], '2.4 GHz (Wi-Fi Band)');
plot_with_ci(dist_vec, per_hop_d, ci95_lo_hop_d, ci95_hi_hop_d, '--^', [0.13 0.55 0.13], 'Dual-Band / Hopping');
set(gca, 'YScale', 'log'); grid on; box on;
xlabel('Link Distance (m)');
ylabel('Packet Error Rate (PER, 95% CI)');
title(sprintf('Fig 6: PER vs. Distance (10^6 Events/Pt, Wi-Fi=%.0f%%, \\rho=%.2f)', wifi_nom*100, rho_nom));
legend('Location', 'northwest');
ylim([max(1e-6, min([ci95_lo_865_d, ci95_lo_24g_d, ci95_lo_hop_d])*0.5), 1.0]);
saveas(fig6, fullfile(cfg.out_dir, 'Fig6_PER_vs_Distance.png'));

% Fig 7: PER vs. Wi-Fi Airtime (0-60%)
fig7 = figure('Name', 'Fig 7 - PER vs Wi-Fi Airtime', 'Color', 'w', 'Position', [140 140 820 520]);
plot_with_ci(wifi_vec*100, per_865_w, ci95_lo_865_w, ci95_hi_865_w, '-o', [0.00 0.45 0.74], '865 MHz (Sub-GHz)');
hold on;
plot_with_ci(wifi_vec*100, per_24g_w, ci95_lo_24g_w, ci95_hi_24g_w, '-s', [0.85 0.33 0.10], '2.4 GHz (Wi-Fi Band)');
plot_with_ci(wifi_vec*100, per_hop_w, ci95_lo_hop_w, ci95_hi_hop_w, '--^', [0.13 0.55 0.13], 'Dual-Band / Hopping');
set(gca, 'YScale', 'log'); grid on; box on;
xlabel('2.4 GHz Wi-Fi Airtime Occupancy (%)');
ylabel('Packet Error Rate (PER, 95% CI)');
title(sprintf('Fig 7: PER vs. Wi-Fi Airtime (10^6 Events/Pt, d=%.0f m, \\rho=%.2f)', d_nom, rho_nom));
legend('Location', 'northwest');
ylim([max(1e-6, min([ci95_lo_865_w, ci95_lo_24g_w, ci95_lo_hop_w])*0.5), 1.0]);
saveas(fig7, fullfile(cfg.out_dir, 'Fig7_PER_vs_WiFi_Airtime.png'));

% Fig 8: 865 MHz Correlation rho (0.0-0.5) & Diversity Impact
fig8 = figure('Name', 'Fig 8 - Sub-GHz Correlation rho', 'Color', 'w', 'Position', [180 180 820 520]);
plot_with_ci(rho_vec, per_865_r, ci95_lo_865_r, ci95_hi_865_r, '-o', [0.00 0.45 0.74], '865 MHz (Correlated \rho)');
hold on;
plot_with_ci(rho_vec, per_24g_r, ci95_lo_24g_r, ci95_hi_24g_r, '-s', [0.85 0.33 0.10], '2.4 GHz (Baseline)');
plot_with_ci(rho_vec, per_hop_r, ci95_lo_hop_r, ci95_hi_hop_r, '--^', [0.13 0.55 0.13], 'Dual-Band / Hopping');
set(gca, 'YScale', 'log'); grid on; box on;
xlabel('865 MHz Channel/Branch Correlation Factor \rho');
ylabel('Packet Error Rate (PER, 95% CI)');
title(sprintf('Fig 8: Sub-GHz Correlation Sensitivity (10^6 Events/Pt, d=%.0f m, Wi-Fi=%.0f%%)', d_nom, wifi_nom*100));
legend('Location', 'northwest');
ylim([max(1e-6, min([ci95_lo_865_r, ci95_lo_24g_r, ci95_lo_hop_r])*0.5), 1.0]);
saveas(fig8, fullfile(cfg.out_dir, 'Fig8_SubGHz_Correlation_rho.png'));

% Fig 9: 2D Joint PER Comparison (log10 PER across Distance & Wi-Fi Airtime)
fig9 = figure('Name', 'Fig 9 - Joint 2D PER Comparison', 'Color', 'w', 'Position', [220 220 960 420]);
subplot(1, 2, 1);
imagesc(dist_vec, wifi_vec*100, log10(max(per_865_2d, 1e-6)));
axis xy; colorbar;
xlabel('Distance (m)'); ylabel('Wi-Fi Airtime (%)');
title('865 MHz: log_{10}(PER)');

subplot(1, 2, 2);
imagesc(dist_vec, wifi_vec*100, log10(max(per_24g_2d, 1e-6)));
axis xy; colorbar;
xlabel('Distance (m)'); ylabel('Wi-Fi Airtime (%)');
title('2.4 GHz: log_{10}(PER)');
sgtitle(sprintf('Fig 9: Joint Distance vs. Wi-Fi Contention Map (10^6 Events/Pt, \\rho=%.2f)', rho_nom));
saveas(fig9, fullfile(cfg.out_dir, 'Fig9_Joint_Band_Comparison.png'));

%% 8. Save Results for Phase 5 Overlay
save(fullfile(cfg.out_dir, 'band_comparison_results.mat'), ...
    'dist_vec', 'wifi_vec', 'rho_vec', 'gamma_th_db', 'N_trials', ...
    'per_865_d', 'ci95_lo_865_d', 'ci95_hi_865_d', ...
    'per_24g_d', 'ci95_lo_24g_d', 'ci95_hi_24g_d', ...
    'per_hop_d', 'ci95_lo_hop_d', 'ci95_hi_hop_d', ...
    'per_865_w', 'ci95_lo_865_w', 'ci95_hi_865_w', ...
    'per_24g_w', 'ci95_lo_24g_w', 'ci95_hi_24g_w', ...
    'per_hop_w', 'ci95_lo_hop_w', 'ci95_hi_hop_w', ...
    'per_865_r', 'ci95_lo_865_r', 'ci95_hi_865_r', ...
    'per_24g_r', 'ci95_lo_24g_r', 'ci95_hi_24g_r', ...
    'per_hop_r', 'ci95_lo_hop_r', 'ci95_hi_hop_r', ...
    'per_865_2d', 'per_24g_2d');

fprintf('Done. Figures 6-9 and band_comparison_results.mat saved to "%s/".\n', cfg.out_dir);

%% --- Local Helper Functions ---
function [err865, err24g, errHop] = simulate_band_chunked( ...
        d_m, wifi_occ, rho_val, imp_prob, imp_inr_db, gamma_th_db, cfg, N_trials, chunk_sz, n_chunks)
    err865 = 0;
    err24g = 0;
    errHop = 0;

    % Log-distance path loss relative to d_ref
    pl_865_db = 20*log10(4*pi*cfg.d_ref*cfg.fc_subghz/3e8) + 10*cfg.path_loss_exp*log10(d_m/cfg.d_ref);
    pl_24g_db = 20*log10(4*pi*cfg.d_ref*cfg.fc_24ghz/3e8) + 10*cfg.path_loss_exp*log10(d_m/cfg.d_ref);

    rx_pwr_865_dbm = cfg.tx_power_dbm + cfg.tx_gain_db + cfg.rx_gain_db - pl_865_db;
    rx_pwr_24g_dbm = cfg.tx_power_dbm + cfg.tx_gain_db + cfg.rx_gain_db - pl_24g_db;

    snr_mean_865_db = rx_pwr_865_dbm - cfg.noise_floor_dbm + cfg.fec_gain_db;
    snr_mean_24g_db = rx_pwr_24g_dbm - cfg.noise_floor_dbm + cfg.fec_gain_db;

    gamma_865_lin = 10^(snr_mean_865_db / 10);
    gamma_24g_lin = 10^(snr_mean_24g_db / 10);
    gamma_th_lin  = 10^(gamma_th_db / 10);

    % Correlated two-branch / two-hop Rayleigh power model for 865 MHz
    s_rho = sqrt(max(min(rho_val, 0.99), 0));

    for c = 1:n_chunks
        m = min(chunk_sz, N_trials - (c - 1)*chunk_sz);
        if m <= 0, break; end

        % 865 MHz: correlated dual-MRC / diversity fading + impulsive noise bursts
        g0 = 0.5 * (randn(m, 1).^2 + randn(m, 1).^2);
        g1 = 0.5 * (randn(m, 1).^2 + randn(m, 1).^2);
        g2 = 0.5 * (randn(m, 1).^2 + randn(m, 1).^2);

        h1_pow = (1 - s_rho)*g1 + s_rho*g0;
        h2_pow = (1 - s_rho)*g2 + s_rho*g0;
        gain_865 = 0.5 * (h1_pow + h2_pow);

        imp_hit = rand(m, 1) < imp_prob;
        imp_scale = ones(m, 1);
        imp_scale(imp_hit) = 10^(-imp_inr_db / 10);

        snr_inst_865 = gamma_865_lin .* gain_865 .* imp_scale;
        pkt_err_865  = snr_inst_865 < gamma_th_lin;

        % 2.4 GHz: Rayleigh fading + Wi-Fi airtime collision / interference outage
        fading_24g   = 0.5 * (randn(m, 1).^2 + randn(m, 1).^2);
        wifi_busy    = rand(m, 1) < wifi_occ;
        % When Wi-Fi is active, effective SINR drops by 14 dB
        sinr_scale_24 = ones(m, 1);
        sinr_scale_24(wifi_busy) = 10^(-14 / 10);

        snr_inst_24g = gamma_24g_lin .* fading_24g .* sinr_scale_24;
        pkt_err_24g  = snr_inst_24g < gamma_th_lin;

        % Dual-band / channel-hopping E-Stop: packet fails only if BOTH paths fail
        pkt_err_hop  = pkt_err_865 & pkt_err_24g;

        err865 = err865 + sum(pkt_err_865);
        err24g = err24g + sum(pkt_err_24g);
        errHop = errHop + sum(pkt_err_hop);
    end
end

function [p_hat, ci_lo, ci_hi] = wilson_ci95(k, n)
    % Wilson score 95% confidence interval (z = 1.95996)
    z = 1.959963984540054;
    p_hat = k / n;
    denom = 1 + z^2 / n;
    center = (p_hat + z^2 / (2*n)) / denom;
    half_w = (z * sqrt((p_hat*(1 - p_hat) + z^2/(4*n)) / n)) / denom;
    ci_lo = max(0, center - half_w);
    ci_hi = min(1, center + half_w);
end

function plot_with_ci(x, y, ci_lo, ci_hi, line_spec, color_rgb, display_name)
    plot(x, y, line_spec, 'Color', color_rgb, 'LineWidth', 1.8, ...
        'MarkerSize', 6, 'DisplayName', display_name);
    % Shaded 95% CI ribbon + upper/lower tail markers
    x_poly = [x(:); flipud(x(:))];
    y_poly = [max(ci_lo(:), 1e-12); flipud(max(ci_hi(:), 1e-12))];
    patch(x_poly, y_poly, color_rgb, 'FaceAlpha', 0.14, ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(x, max(ci_hi, 1e-12), ':', 'Color', color_rgb, ...
        'LineWidth', 1.1, 'HandleVisibility', 'off');
    plot(x, max(ci_lo, 1e-12), ':', 'Color', color_rgb, ...
        'LineWidth', 1.1, 'HandleVisibility', 'off');
end
