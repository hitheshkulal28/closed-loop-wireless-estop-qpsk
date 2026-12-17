function p = config_params()
% CONFIG_PARAMS Centralized physical, channel, frame, and plot parameters
% for the Closed-Loop Wireless E-Stop System (QPSK Architecture).

    %% 1. Folder & Export Settings
    p.fig_dir = fullfile('..', '04_Report_and_Slides', 'Figures_300DPI');
    if ~exist(p.fig_dir, 'dir')
        mkdir(p.fig_dir);
    end
    p.dpi = 300;

    %% 2. System & RF Constraints (Fixed by Problem Statement)
    p.deadline_ms      = 10.0;        % End-to-end E-stop deadline (ms)
    p.per_target       = 1e-6;        % Target Packet Error Rate
    p.Ptx_dBm          = 10.0;        % Fixed transmit power (dBm)
    p.BW_Hz            = 500e3;       % Fixed channel bandwidth (500 kHz)
    p.N0_dBm           = -100.0;      % Thermal AWGN noise floor (dBm)

    %% 3. Modulation & Pulse Shaping (QPSK + RRC)
    p.M                = 4;           % QPSK (4-ary PSK)
    p.k                = log2(p.M);   % 2 bits per symbol
    p.Rs               = 250e3;       % Symbol rate: 250 ksym/s
    p.Ts               = 1 / p.Rs;    % Symbol period: 4 us
    p.sps              = 8;           % Samples per symbol (Fs = 2 MHz)
    p.Fs               = p.Rs * p.sps;% Sampling frequency: 2 MHz
    p.beta             = 0.35;        % RRC roll-off factor
    p.rrc_span         = 10;          % Filter span in symbols (80 taps)

    %% 4. Frame Structure & Forward Error Correction
    p.payload_bits     = 128;         % E-stop command payload
    p.crc_bits         = 32;          % IEEE CRC-32
    p.info_bits        = p.payload_bits + p.crc_bits; % 160 bits
    p.trellis          = poly2trellis(7, [171 133]);  % Rate 1/2, K=7
    p.tail_bits        = 6;           % Encoder flush bits
    p.coded_bits_raw   = (p.info_bits + p.tail_bits) * 2; % 332 bits
    p.interleaver_rows = 16;
    p.interleaver_cols = 21;          % 16 x 21 = 336 bits
    p.pad_bits         = (p.interleaver_rows * p.interleaver_cols) - p.coded_bits_raw; % 4 bits
    p.coded_bits_pad   = p.coded_bits_raw + p.pad_bits; % 336 bits
    p.data_symbols     = p.coded_bits_pad / p.k;        % 168 QPSK symbols
    p.preamble_symbols = 32;          % RLS training sequence
    p.sync_symbols     = 16;          % Sync + Station ID
    p.total_symbols    = p.preamble_symbols + p.sync_symbols + p.data_symbols; % 216 symbols
    p.frame_airtime_ms = (p.total_symbols / p.Rs) * 1e3; % 0.864 ms

    %% 5. Adaptive Equalizer Parameters
    p.eq_taps          = 5;           % 5-tap symbol-spaced equalizer
    p.rls_lambda       = 0.99;        % RLS forgetting factor
    p.lms_step         = 0.03;        % LMS step size (for convergence comparison)

    %% 6. Channel, Fading & Impulsive Noise Parameters
    p.f_subGHz         = 865e6;       % India sub-GHz ISM band (Hz)
    p.f_24GHz          = 2.4e9;       % 2.4 GHz ISM band (Hz)
    p.d_range_m        = 5:1:30;      % Station distance range (m)
    p.p_LOS            = 0.40;        % 40% LOS, 60% NLOS
    p.n_LOS            = 2.0;         % Path-loss exponent (LOS)
    p.n_NLOS           = 3.2;         % Path-loss exponent (NLOS)
    p.sigma_shadow_dB  = 6.0;         % Log-normal shadowing std dev (dB)
    p.rician_K_dB      = 6.0;         % Rician K-factor for LOS (dB)
    p.tau_rms_subGHz   = 150e-9;      % RMS delay spread at 865 MHz (150 ns)
    p.tau_rms_24GHz    = 100e-9;      % RMS delay spread at 2.4 GHz (100 ns)
    p.doppler_Hz       = 10.0;        % Max Doppler shift (quasi-static in 10 ms)

    % Middleton Class A Impulsive Noise
    p.mid_A            = 0.1;         % Impulsive index
    p.mid_Gamma        = 0.01;        % Gaussian-to-impulsive power ratio

    %% 7. Protocol & Coexistence Parameters
    p.num_repeats      = 4;           % Blind repetitions across 4 channels
    p.hop_guard_ms     = 0.20;        % Frequency hop + PLL settling time
    p.proc_delay_ms    = 0.60;        % TX + RX decode processing
    p.wifi_airtime_vec = 0:0.10:0.60; % Wi-Fi airtime sweep (0% to 60%)
    p.wifi_pkt_bytes   = 1500;        % Background 802.11 frame size
    p.num_mc_events    = 1e6;         % Frame-level Monte Carlo trials

    %% 8. Consistent Colorblind-Safe Plot Palette
    p.colors.blue      = [0.00, 0.45, 0.70];
    p.colors.orange    = [0.84, 0.37, 0.00];
    p.colors.green     = [0.00, 0.62, 0.45];
    p.colors.purple    = [0.80, 0.47, 0.65];
    p.colors.red       = [0.80, 0.15, 0.15];
    p.colors.black     = [0.15, 0.15, 0.15];
end
