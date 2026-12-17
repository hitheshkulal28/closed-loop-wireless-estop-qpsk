%% 01_qpsk_validation.m
% Validates Gray-mapped QPSK BER in AWGN against exact theory (Modules 1 & 2)
% and visualizes the Eb/N0 vs Es/N0 trade-off against BPSK.

clear; clc; close all;
rng(42); % Reproducible random seed
p = config_params();

EbN0_dB    = 0:1:11;
numBits    = 2e6; % 2 million bits per SNR point (1 million QPSK symbols)
ber_sim    = zeros(size(EbN0_dB));

fprintf('Running Script 01: Gray QPSK AWGN Validation (%d bits/point)...\n', numBits);

for idx = 1:length(EbN0_dB)
    ebno = EbN0_dB(idx);
    esno = ebno + 10*log10(p.k); % Es/N0 = Eb/N0 + 3.01 dB for QPSK

    % 1. Generate random bits and Gray-modulate QPSK (unit average power)
    txBits = randi([0 1], numBits, 1);
    txSym  = pskmod(txBits, p.M, pi/4, 'gray', 'InputType', 'bit');

    % 2. Pass through AWGN channel
    rxSym  = awgn(txSym, esno, 'measured');

    % 3. Coherent Gray demodulation
    rxBits = pskdemod(rxSym, p.M, pi/4, 'gray', 'OutputType', 'bit');

    % 4. Count bit errors
    ber_sim(idx) = mean(txBits ~= rxBits);
    fprintf('  Eb/N0 = %2d dB | Simulated BER = %.3e\n', ebno, ber_sim(idx));
end

% Theoretical curves
EbN0_fine = linspace(0, 11, 200);
ber_theory_qpsk = berawgn(EbN0_fine, 'psk', p.M, 'nondiff');

EsN0_sim   = EbN0_dB + 10*log10(p.k);
EsN0_fine  = linspace(0, 14, 200);
ber_vs_es_qpsk = berawgn(EsN0_fine - 10*log10(2), 'psk', 4, 'nondiff');
ber_vs_es_bpsk = berawgn(EsN0_fine, 'psk', 2, 'nondiff');

%% Plot Figure 1: Dual-Panel Validation & SNR Trade-off
fig = figure('Color', 'w', 'Position', [100, 100, 1050, 440]);

% Panel A: BER vs Eb/N0
subplot(1, 2, 1);
semilogy(EbN0_fine, ber_theory_qpsk, '-', 'Color', p.colors.black, 'LineWidth', 2.0); hold on;
semilogy(EbN0_dB, ber_sim, 'o', 'Color', p.colors.blue, 'MarkerFaceColor', p.colors.blue, 'MarkerSize', 6);
grid on;
ylim([1e-6 1]); xlim([0 11]);
xlabel('E_b / N_0 (dB)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Bit Error Rate (BER)', 'FontSize', 11, 'FontWeight', 'bold');
title('(a) QPSK AWGN Validation vs. Theory', 'FontSize', 12);
legend('Exact Theory: Q(\surd(2E_b/N_0))', 'Simulated Gray QPSK (2\times10^6 bits)', 'Location', 'southwest');
set(gca, 'FontSize', 10, 'LineWidth', 1.1);

% Panel B: BER vs Es/N0 (Symbol SNR Trade-off)
subplot(1, 2, 2);
semilogy(EsN0_fine, ber_vs_es_bpsk, '--', 'Color', p.colors.green, 'LineWidth', 2.0); hold on;
semilogy(EsN0_fine, ber_vs_es_qpsk, '-',  'Color', p.colors.orange, 'LineWidth', 2.0);
semilogy(EsN0_sim, ber_sim, 's', 'Color', p.colors.orange, 'MarkerFaceColor', p.colors.orange, 'MarkerSize', 5);
% Annotate 3 dB penalty at BER = 1e-4
xline(8.4, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
xline(11.4, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
text(8.6, 3e-4, '\leftarrow 3.01 dB SNR Cost\newline(Buys 2\times Airtime Speed)', 'FontSize', 9, 'FontWeight', 'bold');
grid on;
ylim([1e-6 1]); xlim([0 14]);
xlabel('Symbol SNR: E_s / N_0 (dB)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Bit Error Rate (BER)', 'FontSize', 11, 'FontWeight', 'bold');
title('(b) Symbol SNR Trade-Off: QPSK vs. BPSK', 'FontSize', 12);
legend('BPSK Theory (1.52 ms frame)', 'QPSK Theory (0.864 ms frame)', 'Simulated QPSK', 'Location', 'southwest');
set(gca, 'FontSize', 10, 'LineWidth', 1.1);

outFile = fullfile(p.fig_dir, 'Fig1_QPSK_AWGN_Validation.png');
exportgraphics(fig, outFile, 'Resolution', p.dpi);
fprintf('Saved 300-DPI figure: %s\n', outFile);
