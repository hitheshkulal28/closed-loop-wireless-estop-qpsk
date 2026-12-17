%% impulsive_fec_mrc.m
% Full E-stop frame chain (128b payload + 32b CRC, Rate-1/2 K=7 FEC, 4-bit
% zero pad, 16x21 block interleaver, QPSK, Middleton Class A impulsive noise,
% 2-antenna MRC, and soft-decision Viterbi). Exports Fig 5 and saves
% calibrated_thresh.mat for Phase 2.

clear; clc; close all;
rng(42);
p = config_params();

snr_dB     = 0:2:14;          % Per-branch average SNR sweep (dB)
numFrames  = 6000;            % Frames per SNR point

nRows      = 16;              % 16 x 21 = 336 bits
nCols      = 21;
blkLen     = nRows * nCols;   % 336

numStages  = 5;
ber_stage  = zeros(numStages, length(snr_dB));
per_stage  = zeros(numStages, length(snr_dB));

fprintf('Running impulsive_fec_mrc.m across %d SNR points...\n', length(snr_dB));

for sIdx = 1:length(snr_dB)
    gamma_dB  = snr_dB(sIdx);
    gamma_lin = 10^(gamma_dB / 10);

    errBits   = zeros(numStages, 1);
    totBits   = zeros(numStages, 1);
    errPkts   = zeros(numStages, 1);

    % Complex noise variance per dimension (I and Q each get noiseVar/2)
    noiseVar  = 1 / gamma_lin;

    for f = 1:numFrames
        % 1. 128-bit payload + 32-bit CRC-32 = 160 info bits
        payload  = randi([0 1], 128, 1);
        crcBits  = compute_crc32_bits(payload);
        infoBits = [payload; crcBits]; % 160x1

        % 2. Rate-1/2 K=7 convolutional encoding + 6 tail bits = 332 coded bits
        coded332 = convenc(infoBits, p.trellis);
        coded332 = coded332(:);
        rawLen   = length(coded332); % 332

        % 3. Pad 4 zero bits -> 336 bits (16 x 21), then block-interleave
        padNeeded = blkLen - rawLen; % 4 bits
        coded336  = [coded332; zeros(padNeeded, 1)]; % 336x1
        intlBits  = matintrlv(coded336, nRows, nCols);
        txQpsk    = pskmod(intlBits, p.M, 0, 'gray', 'InputType', 'bit'); % 168x1 (0 phase offset)

        % Uncoded reference stream (336 bits)
        uncodedBits = intlBits;
        txUncoded   = txQpsk;

        % Two independent fading branches (unit average power each)
        h1 = (randn + 1j*randn) / sqrt(2);
        h2 = (randn + 1j*randn) / sqrt(2);

        imp1 = middleton_class_a(length(txQpsk), noiseVar, p.mid_A, p.mid_Gamma);
        imp2 = middleton_class_a(length(txQpsk), noiseVar, p.mid_A, p.mid_Gamma);

        r1_coded = h1 * txQpsk + imp1;
        r2_coded = h2 * txQpsk + imp2;
        r1_unc   = h1 * txUncoded + imp1;

        % --- Stage 1: Uncoded QPSK (Single branch, known channel phase eq) ---
        z1_unc     = r1_unc * conj(h1) / max(abs(h1)^2, 1e-6);
        rxBits_s1  = pskdemod(z1_unc, p.M, 0, 'gray', 'OutputType', 'bit');
        errBits(1) = errBits(1) + sum(rxBits_s1 ~= uncodedBits);
        totBits(1) = totBits(1) + length(uncodedBits);
        if any(rxBits_s1 ~= uncodedBits), errPkts(1) = errPkts(1) + 1; end

        % --- Stage 2: + Rate-1/2 K=7 FEC (Single branch, un-interleaved) ---
        z1_s2      = r1_coded * conj(h1);
        llr_s2     = qpsk_llr_unquant(z1_s2, abs(h1)^2, noiseVar);
        dec_s2     = vitdec(llr_s2, p.trellis, 35, 'trunc', 'unquant');
        inf_s2     = dec_s2(1:160);
        errBits(2) = errBits(2) + sum(inf_s2 ~= infoBits);
        totBits(2) = totBits(2) + 160;
        if ~check_crc32_bits(inf_s2), errPkts(2) = errPkts(2) + 1; end

        % --- Stage 3: + 16x21 Block Interleaver (Single branch) ---
        llr_s3     = qpsk_llr_unquant(z1_s2, abs(h1)^2, noiseVar);
        deintl_s3  = matdeintrlv(llr_s3, nRows, nCols);
        dec_s3     = vitdec(deintl_s3(1:rawLen), p.trellis, 35, 'trunc', 'unquant');
        inf_s3     = dec_s3(1:160);
        errBits(3) = errBits(3) + sum(inf_s3 ~= infoBits);
        totBits(3) = totBits(3) + 160;
        if ~check_crc32_bits(inf_s3), errPkts(3) = errPkts(3) + 1; end

        % --- Stage 4: + Impulsive Spike Clipper/Blanker (Single branch) ---
        clipThresh = 2.2 * sqrt(noiseVar);
        r1_c4      = clip_impulsive(r1_coded, clipThresh);
        z1_c4      = r1_c4 * conj(h1);
        llr_s4     = qpsk_llr_unquant(z1_c4, abs(h1)^2, noiseVar);
        deintl_s4  = matdeintrlv(llr_s4, nRows, nCols);
        dec_s4     = vitdec(deintl_s4(1:rawLen), p.trellis, 35, 'trunc', 'unquant');
        inf_s4     = dec_s4(1:160);
        errBits(4) = errBits(4) + sum(inf_s4 ~= infoBits);
        totBits(4) = totBits(4) + 160;
        if ~check_crc32_bits(inf_s4), errPkts(4) = errPkts(4) + 1; end

        % --- Stage 5: + 2-Antenna MRC + Clipper + Interleaver + FEC ---
        r1_c5      = clip_impulsive(r1_coded, clipThresh);
        r2_c5      = clip_impulsive(r2_coded, clipThresh);
        y_mrc      = conj(h1) * r1_c5 + conj(h2) * r2_c5;
        h_eff_sq   = abs(h1)^2 + abs(h2)^2;
        llr_s5     = qpsk_llr_unquant(y_mrc, h_eff_sq, noiseVar);
        deintl_s5  = matdeintrlv(llr_s5, nRows, nCols);
        dec_s5     = vitdec(deintl_s5(1:rawLen), p.trellis, 35, 'trunc', 'unquant');
        inf_s5     = dec_s5(1:160);
        errBits(5) = errBits(5) + sum(inf_s5 ~= infoBits);
        totBits(5) = totBits(5) + 160;
        if ~check_crc32_bits(inf_s5), errPkts(5) = errPkts(5) + 1; end
    end

    ber_stage(:, sIdx) = max(errBits ./ totBits, 1e-7);
    per_stage(:, sIdx) = max(errPkts / numFrames, 1e-5);
    fprintf('  SNR = %2d dB | S1 Uncoded PER: %.3f | S3 +Intlv PER: %.3f | S5 +MRC PER: %.4f\n', ...
        gamma_dB, per_stage(1, sIdx), per_stage(3, sIdx), per_stage(5, sIdx));
end

% Calibrate SNR threshold (gamma_th_dB) where Stage 5 PER drops below 1e-2 in MC
idx_good = find(per_stage(5, :) <= 1e-2, 1, 'first');
if isempty(idx_good)
    gamma_th_dB = 8.0;
else
    gamma_th_dB = snr_dB(idx_good);
end

save('calibrated_thresh.mat', 'gamma_th_dB', 'snr_dB', 'ber_stage', 'per_stage');
fprintf('Saved calibrated_thresh.mat (calibrated SNR threshold = %.1f dB)\n', gamma_th_dB);

%% Plot Figure 5: 5-Step Ablation Study (Explicit Log Y-Axis)
fig5 = figure('Color', 'w', 'Position', [100, 100, 820, 460]);
styles = {'-o', '--s', '-.^', ':d', '-p'};
cols   = {p.colors.black, p.colors.orange, p.colors.purple, p.colors.green, p.colors.blue};
labels = {
    '1. Uncoded QPSK (Middleton Class A + Fading)', ...
    '2. + Rate-1/2 K=7 FEC (No Interleaver)', ...
    '3. + 16\times21 Block Interleaver', ...
    '4. + Impulsive Clipper/Blanker', ...
    '5. + 2-Antenna MRC (Full PHY Chain)'
};

ax5 = axes(fig5);
hold(ax5, 'on');
for st = 1:numStages
    semilogy(ax5, snr_dB, ber_stage(st, :), styles{st}, 'Color', cols{st}, ...
        'LineWidth', 2.0, 'MarkerSize', 6, 'MarkerFaceColor', cols{st});
end
set(ax5, 'YScale', 'log', 'YLim', [1e-7 1], 'XLim', [snr_dB(1) snr_dB(end)], ...
    'FontSize', 10, 'LineWidth', 1.1);
grid(ax5, 'on');
xlabel(ax5, 'Per-Branch Average SNR (dB)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel(ax5, 'Bit Error Rate (BER)', 'FontSize', 11, 'FontWeight', 'bold');
title(ax5, 'PHY Ablation Under Middleton Class A Noise (A = 0.1, \Gamma = 0.01)', 'FontSize', 12);
legend(ax5, labels, 'Location', 'southwest', 'FontSize', 9.5);

outFig5 = fullfile(p.fig_dir, 'Fig5_FEC_MRC_Ablation.png');
exportgraphics(fig5, outFig5, 'Resolution', p.dpi);
fprintf('Saved: %s\n', outFig5);

%% Helper Functions
function crcBits = compute_crc32_bits(msgBits)
    poly = [1 0 0 0 0 0 1 0 0 1 1 0 0 0 0 0 1 0 0 0 1 1 1 0 1 1 0 1 1 0 1 1 1];
    reg = ones(1, 32);
    for k = 1:length(msgBits)
        fb = xor(msgBits(k), reg(1));
        reg = [reg(2:end), 0];
        if fb
            reg = xor(reg, poly(2:end));
        end
    end
    crcBits = mod(reg(:), 2);
end

function ok = check_crc32_bits(frameBits)
    if length(frameBits) < 160
        ok = false; return;
    end
    payload = frameBits(1:128);
    rxCrc   = frameBits(129:160);
    ok = isequal(compute_crc32_bits(payload), rxCrc(:));
end

function noise = middleton_class_a(N, baseVar, A, Gamma)
    maxM = 12;
    m_vals = 0:maxM;
    probs  = exp(-A) * (A .^ m_vals) ./ factorial(m_vals);
    probs  = probs / sum(probs);
    edges  = [0, cumsum(probs)];
    u      = rand(N, 1);
    [~, ~, binIdx] = histcounts(u, edges);
    binIdx = max(1, min(maxM + 1, binIdx));
    m_draw = m_vals(binIdx).';

    var_m = baseVar * ((m_draw ./ A) + Gamma) / (1 + Gamma);
    std_c = sqrt(var_m / 2);
    noise = std_c .* (randn(N, 1) + 1j * randn(N, 1));
end

function y_clip = clip_impulsive(x, thresh)
    mag = abs(x);
    scale = min(1, thresh ./ max(mag, 1e-12));
    y_clip = x .* scale;
end

function llr = qpsk_llr_unquant(z_comb, h_pow_sum, noiseVar)
    % For Gray QPSK (phase=0): +1/sqrt(2) -> bit 0 (+LLR), -1/sqrt(2) -> bit 1 (-LLR)
    % Factor sqrt(2) normalizes unit-energy QPSK symbol projection
    scale = (2 * sqrt(2)) / max(noiseVar, 1e-6);
    b0 = real(z_comb) * scale; % Bit 0 (I axis)
    b1 = imag(z_comb) * scale; % Bit 1 (Q axis)
    llr = reshape([b0.'; b1.'], [], 1);
end
