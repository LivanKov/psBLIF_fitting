%% Miller2011_accommodation_psBLIF_vs_aLIFP.m
% Miller 2011 Fig 1 – PSTH
% Probe recovery after high-rate masker
% like Boulet16PhD 4.9 (bio), 5.17 (cable), not for pheno
% 300 ms 5000 pps masker, 300 ms 100 pps probe
% 5.17 says 50% biphasic probe train
% 4.3.3 says: current level was set to a
% FE = 50 % (or the single pulse threshold) in the probe-alone condition

% (bio)    FE:  1%, 50%, 99.99%, 99.9999%
% (cables) FE: 10%, 50%, 99.99%, 99.9999%

clear; clc;

%% ------------------------------------------------------------------------
% Parameters
% ------------------------------------------------------------------------

masker_duration = 0.3;          % seconds
masker_rate    = 5000;          % pps

probe_duration  = 0.3;          % seconds
probe_rate      = 100;          % pps


pulse_psBLIF.pulse_onset        = 0;
pulse_psBLIF.positive_duration  = 40e-6;
pulse_psBLIF.positive_amplitude = 1;
pulse_psBLIF.interphase_gap     = 0;
pulse_psBLIF.negative_duration  = 00e-6;
pulse_psBLIF.negative_amplitude = -1;


C = psBLIF_default_parameters();
% C = psBLIF_precompute_canc_idx(pulse_psBLIF, C);

C.dont_carry_voltage = 1;
C.TLIF_only = 1;
C.use_t0 = 1;
C.dont_charge_during_ARP = 1;

% facil
C.use_facil = 0;

C.use_exp_facil = 1;
C.facil_tau     = .6e-3;
C.f_inc         = 5.5;
C.f_max         = inf;%10;

% acc
C.use_alifp_facil = 0;

C.use_exp_acc = 1;
C.acc_f_tau   = 1.5e-3;
C.acc_f_inc   = .4;
C.acc_s_tau   = 50e-3;
C.acc_s_inc   = .01;
C.acc_max     = inf; %3;

% sra
C.use_adap = 1;
C.t_a = 100e-3; %60e-3;
C.m_a = inf; %1.06;
C.c_inc = 0.005;

% ref
C.use_refrac = 1;
C.arp = 0.3e-3;
C.rrp = 0; %1.5e-3;

% good double params

C = psBLIF_good_boulet_double_params();

C.arp = 0.3e-3;

% C.use_adap = 1;
% C.t_a = 100e-3; %60e-3;
% C.m_a = 1.06; %1.06;
% C.c_inc = 0.01;

C.use_t0 = 1;
C.dont_charge_during_ARP = 1;


C.use_exp_facil = 1;

C.facil_tau     = .2e-3;
C.f_inc         = 4.8;


C.use_exp_acc = 1;

C.acc_f_tau   = 1.3e-3;
C.acc_f_inc   = .3;

C.acc_s_tau   = 60e-3;
C.acc_s_inc   = .03;

% C = psBLIF_default_parameters();


C = psBLIF_good_boulet_mask_probe();

% felsheim ref
C.arp = 370e-6;
C.rrp = 2556e-6;
C.q = 0.102;
C.r = 0.377; % p


% javel
C.subthr_scaling = 2;

C.acc_f_inc   = 0.30;
C.acc_s_inc   = 0.006;

C.f_inc       = 1.5;

C.c_inc       = 0.012;



% mp like here

C.rrp = 596e-6;

% sra
C.c_inc       = 0.0055;
C.t_a         = 100e-3;

% facil
C.use_exp_facil = 1;
C.f_inc         = 2.5;
C.facil_tau     = 220e-6;    


% acc
C.use_exp_acc = 1;

C.acc_f_inc   = 0.1;
C.acc_f_tau   = 900e-6;

C.acc_s_inc   = 0.0015;
C.acc_s_tau   = 100e-3;

% C.acc_max = 2;


% C.acc_f_tau   = 1.5e-3;
% C.acc_f_inc   = .4;
% C.acc_s_tau   = 50e-3;
% C.acc_s_inc   = .01;


%% ------------------------------------------------------------------------
% Find amplitudes for thresholds
% -------------------------------------------------------------------------

eval_prob = @(amp) psBLIF_single_pulse_prob(pulse_psBLIF, amp, C);

tic
fprintf('Finding levels... ')
I01 = psBLIF_find_threshold(eval_prob, 0.01);
I10 = psBLIF_find_threshold(eval_prob, 0.10);
I30 = psBLIF_find_threshold(eval_prob, 0.30);
I50 = psBLIF_find_threshold(eval_prob, 0.50);
I75 = psBLIF_find_threshold(eval_prob, 0.75);
I99 = psBLIF_find_threshold(eval_prob, 0.99);

fprintf('I50 = %f uA; Took %f sec\n', I50*1e6, toc)

levels = [I01, I10, I30, I50, I75, I99];

%% ------------------------------------------------------------------------
% Time bins
% ------------------------------------------------------------------------

pulse_rates = [250, 800, 1000, 5000, 10000];
% pulse_rates = [250, 800, 1000, 5000, 10000];

x_bins = [0;4;12;24;36;48;100;200;300] * 1e-3; % seconds
x_values = x_bins(2:end) - diff(x_bins)/2;


%% ------------------------------------------------------------------------
% probe only response
% -------------------------------------------------------------------------

amp_probe = I50;

probe_train = build_psBLIF_train(probe_duration-1e-9, ... % 25 pulses
    probe_rate, pulse_psBLIF);
scaled_probe_train = scale_train_psBLIF(probe_train, amp_probe);

fprintf('Probe only... ')
[~, probe_out]  = psBLIF(scaled_probe_train, C);
fprintf('Done.\n')

%% probe statistics
probe_probs = psBLIF_per_pulse_prob(probe_out);
t_max = probe_train(end).pulse_onset + 1e-3;

hist_fs = 1e6;

[probe_dist, t_vec] = psBLIF_get_spike_distribution_fast(probe_out, ...
    probe_train, t_max, hist_fs);

probe_sps = mean(probe_probs)*probe_rate % spikes per second

%% plot probe
% figure
% row_col = [2 1];
%
% t = tiledlayout(row_col(1), row_col(2), ...
%     'TileSpacing','compact','Padding','compact');
%
% ax = gobjects(row_col);
%
% ax(1, 1) = nexttile;
% onsets = [probe_train.pulse_onset];
% bar(onsets, probe_probs);
%
% ax(2, 1) = nexttile;
% plot(t_vec, probe_dist)

%% ------------------------------------------------------------------------
% storage
% ------------------------------------------------------------------------

outputs = cell(length(levels));
probs = cell(length(levels));
dists = cell(length(levels));

%% ========================================================================
% MAIN LOOP
% ========================================================================

masker_train = build_psBLIF_train(masker_duration-1e-9, ...
    masker_rate, pulse_psBLIF);


parfor lvl_idx = 1:length(levels)

    this_lvl = levels(lvl_idx);

    scaled_masker_train = scale_train_psBLIF(masker_train, this_lvl);
    full_train = concat_trains(scaled_masker_train, scaled_probe_train, 0.2e-3);

    tic
    fprintf('Running probe amp = %f uA... ',this_lvl*1e6)
    [~, out_ps] = psBLIF(full_train, C);
    fprintf('Took %f sec\n', toc)

    outputs{lvl_idx} = out_ps;
end

%% ========================================================================
% Statistics
% ========================================================================

hist_fs = 1e6;

mean_spiking_probability = cell(length(levels), length(x_values));

% for parfor
full_train = concat_trains(masker_train, probe_train, 0.2e-3);
for lvl_idx = 1:length(levels)
    t_max = full_train(end).pulse_onset + 1e-2;

    this_out = outputs{lvl_idx};

    probs{lvl_idx} = psBLIF_per_pulse_prob(this_out);

    % dists{lvl_idx} = psBLIF_get_spike_distribution_fast(this_out, full_train, ...
    %                                                 t_max, hist_fs);

    mean(probs{lvl_idx}(1:length(masker_train)))*masker_rate
end

%% % ---- Bin into spike rate ----
for lvl_idx = 1:length(levels)
    for ind = 1:(length(x_bins)-1)
        idx_low  = find([full_train.pulse_onset] >= x_bins(ind), 1);
        idx_high = find([full_train.pulse_onset] > x_bins(ind+1), 1) - 1;
        mean_spiking_probability{lvl_idx, ind} = ...
            mean(probs{lvl_idx}(idx_low:idx_high));
    end
end

%% ========================================================================
% Plot
% ========================================================================

figure
x = [full_train.pulse_onset]
y = probs{6, 1}
bar(x(1:1500), y(1:1500), 1)
set(gcf,'Color','white')

%% ========================================================================
% Plot
% ========================================================================

figure
row_col = [length(levels)+1 1];

t = tiledlayout(row_col(1), row_col(2), ...
    'TileSpacing','compact','Padding','compact');

ax = gobjects(row_col);

% first panel: probe only
ax(1) = nexttile;
onsets = [full_train(end-length(probe_train)+1:end).pulse_onset];
bar(onsets, probe_probs, 0.1);
xlim([0, t_max])
ylim([0,1])
%

for lvl_idx = 1:length(levels)

    ax(lvl_idx+1) = nexttile;

    bar([full_train.pulse_onset], probs{lvl_idx}, 1)

    hold on

    plot(x_values, cell2mat(mean_spiking_probability(lvl_idx, :)) ...
    , 'o-' ...
    )
    % 'LineWidth',2, ...
    % "Color","#D95319");
    xlim([0, t_max])
    ylim([0,1])
end

set(gcf,'Color','white')

%% ========================================================================
% Helper functions
% ========================================================================

function pulse_train = build_psBLIF_train(duration_s, rate, pulse)

    ipi = 1/rate;
    n   = 1 + floor(duration_s/ipi);

    for k = 1:n
        pulse_train(k) = pulse;
        pulse_train(k).pulse_onset = (k-1)*ipi;
    end
end

function p = psBLIF_single_pulse_prob(pulse, amp, C)

    scaled = pulse;
    scaled.positive_amplitude = scaled.positive_amplitude * amp;
    scaled.negative_amplitude = scaled.negative_amplitude * amp;

    [~, out] = psBLIF(scaled, C);
    p = psBLIF_per_pulse_prob({out{1}});
end

function scaled = scale_train_psBLIF(train, amp)

    scaled = train;
    for k = 1:length(train)
        scaled(k).positive_amplitude = train(k).positive_amplitude * amp;
        scaled(k).negative_amplitude = train(k).negative_amplitude * amp;
    end
end


function FE = firing_efficiency_psBLIF(out_struct)
    FE = mean(psBLIF_per_pulse_prob(out_struct));
end

function p = wrap_prob_psBLIF(prob_calc_fun, stim, C)
    [~, alifp_ret] = psBLIF(stim, C);
    p = prob_calc_fun(alifp_ret);
end

function train_concat = concat_trains(first_train, second_train, gap)
    train_concat = first_train;
    last_pulse = train_concat(end).pulse_onset;
    for k = 1:length(second_train)
        pulse = second_train(k);
        pulse.pulse_onset = last_pulse + gap + pulse.pulse_onset;
        train_concat(end+1) = pulse;
    end
end
