%% Miller2011_accommodation_psBLIF_vs_aLIFP.m
% Miller 2011 Fig 2 – Accommodation
% Probe recovery after high-rate masker
% Comparison: aLIFP vs psBLIF
%
% Unclear to me how to set the levels
% old Takanen script said 70% firing efficiency is targeted
% but is this for the first pulse or the whole train?
%
% Experimental maskers and probes were pulse
% trains, each typically having 300 ms train durations,
% unless noted otherwise. A post probe-train silent
% interval of 1,200 ms was used to facilitate neural
% recovery. Two masker pulse rates (250 and
% 5,000 pulse/s) were systematically varied, and masker
% current levels were varied so that probe responses
% were obtained for sub-threshold maskers (i.e., too low
% to elicit any spikes) and rates approaching maximal
% (saturation) rates. Probe pulses were presented at
% 100 pulse/s, a compromise between high rates for
% good temporal resolution and low rates that avoid
% cumulative stimulus-evoked effects
% Once a fiber was
% encountered, probe level was fixed to achieve a mid-
% range firing efficiency (FE), typically between 30%
% and 70%. Probe-alone FEs at or near 100% FE were
% avoided so that FE and probe-level changes would be
% correlated. Masker level was then varied to obtain a
% range of masking effects. Finally, when fiber contact
% time permitted, a series of post-stimulus-time histo-
% grams (PSTHs) were collected for multiple probe
% levels, so as to explore the effect of the magnitude of
% the probe response.
% ...
% Probe levels were selected so that
% responses were in the upper part of the modeled
% fiber’s dynamic range (i.e., FEs between 80% and
% 95%).
%
% PROBE
% level fixed (FE~90%)
% 250ms long (300?)
% 100pps
% Probe-train onset followed the masker offset by a
% delay equal to one masker interpulse interval
%
% MASK
% mask level varies (30-70%)
% dB rel Mask threshold (see below)
% 200ms long (300?)
% 250pps or 5000pps
%
% PULSE
% 40 μs/phase symmetric biphasic rectangular pulses NO IPG
%
% Group trends
% Group analyses of cat data (Fig. 2 A, B) show robust
% sub-threshold masking that is dependent on masker
% level and pulse rate. The abscissa (“Masker level”) is
% defined relative to the lowest masker level that evoked
% spikes for each ANF. The ordinate is the ratio of the
% number of spikes evoked by masked and unmasked
% probe trains
%
% Felsheim probe only levels WAY too low. 0.007! should be 0.7
% masker levels also too low (maybe)!

clear; clc;

%% ------------------------------------------------------------------------
% Load data
% ------------------------------------------------------------------------

load Miller_2011_fig2.mat

%% ------------------------------------------------------------------------
% Pulse Parameters
% -------------------------------------------------------------------------

% All electric stimuli were composed of 40 μs/phase
% symmetric biphasic rectangular pulses, with a leading
% cathodic phase
% no IPG but Takanen use 30us

phase_len = 40; % us
ipg       = 0;

pulse_psBLIF.pulse_onset        = 0;
pulse_psBLIF.positive_duration  = phase_len*1e-6;
pulse_psBLIF.positive_amplitude = 1;
pulse_psBLIF.interphase_gap     = ipg*1e-6;
pulse_psBLIF.negative_duration  = phase_len*1e-6;
pulse_psBLIF.negative_amplitude = -1;

%% ------------------------------------------------------------------------
% Model Parameters
% -------------------------------------------------------------------------

C = psBLIF_default_parameters();

C = psBLIF_good_boulet_mask_probe();

C = psBLIF_good_fels_refrac_javel_params();

% %%%% mp like here

% C.rrp = 596e-6;
%
% % sra
% C.c_inc       = 0.0055;
% C.t_a         = 100e-3;
%
% % facil
% C.use_exp_facil = 1;
% C.f_inc         = 2.5;
% C.facil_tau     = 220e-6;
%
%
% % acc
% C.use_exp_acc = 1;
%
% C.acc_f_inc   = 0.1;
% C.acc_f_tau   = 900e-6;
%
% C.acc_s_inc   = 0.0015;
% C.acc_s_tau   = 100e-3;


%% ------------------------------------------------------------------------
% Experiment parameters
% -------------------------------------------------------------------------


% target_probe_FE = 0.7;          % mid dynamic range
masker_rates    = [250 5000];   % pps
probe_rate      = 100;          % pps
% threshold_mask_FE = 0.005;      % is this ok?


probe_duration  = 0.3;          % seconds
masker_duration = 0.3;          % seconds

levels_dB = -4:.5:5;             % masker levels (relative to threshold)

%% ------------------------------------------------------------------------
% Find I50
% -------------------------------------------------------------------------

eval_prob = @(amp) psBLIF_single_pulse_prob(pulse_psBLIF, amp, C);

tic
fprintf('Finding levels... ')
I50 = psBLIF_find_threshold(eval_prob, 0.50);

fprintf('I50 = %f uA; Took %f sec\n', I50*1e6, toc)

%% ------------------------------------------------------------------------
% Find Probe rate over I50
% -------------------------------------------------------------------------

probe_train = build_psBLIF_train(probe_duration, probe_rate, pulse_psBLIF);

scaled_probe_train = scale_train_psBLIF(probe_train, I50);

fprintf('Probe only... ')
[~, probe_out]  = psBLIF(scaled_probe_train, C);
fprintf('Done.\n')

% probe statistics
probe_probs = psBLIF_per_pulse_prob(probe_out);
probe_sps = mean(probe_probs)*probe_rate % spikes per second


%% loop over dB
db_range = linspace(-4, 4, 21);

fprintf('Level over SPS \n')
for idx = 1:length(db_range)
    probe_db = db_range(idx);
    amp = 10^(probe_db/20)*I50;

    scaled_probe_train = scale_train_psBLIF(probe_train, amp);

    [~, probe_out]  = psBLIF(scaled_probe_train, C);
    % fprintf('Done.\n')

    % probe statistics
    probe_probs = psBLIF_per_pulse_prob(probe_out);

    probe_sps = mean(probe_probs)*probe_rate; % spikes per second
    fprintf(['%.2f dB re I50: %f sps \n'], probe_db, probe_sps);
end

%% probe target sps

probe_target_sps = 50;

eval_probe_target_sps = @(out_struct) mean(psBLIF_per_pulse_prob(out_struct))*probe_rate;

eval_prob_psBLIF = @(amp) wrap_prob_psBLIF(eval_probe_target_sps, ...
    scale_train_psBLIF(probe_train, amp), C);

fprintf('Finding %.2f SPS...', probe_target_sps)
probe_amp = psBLIF_find_threshold(eval_prob_psBLIF, probe_target_sps);
fprintf('I=%f mA, %.2f re I50\n', probe_amp*1e3, 20*log10(probe_amp/I50))

scaled_probe_train = scale_train_psBLIF(probe_train, probe_amp);
[~, probe_out]  = psBLIF(scaled_probe_train, C);

probs = psBLIF_per_pulse_prob(probe_out);

figure
t_max = probe_train(end).pulse_onset + 1e-3;
[p, t] = psBLIF_get_spike_distribution_fast(probe_out, scaled_probe_train,...
                                             t_max, 1e6);
% plot(t, p);
bar(probs);


%% ------------------------------------------------------------------------
% Find Masker rate over I50 250 pps
% -------------------------------------------------------------------------

mask_250_train = build_psBLIF_train(masker_duration, masker_rates(1), pulse_psBLIF);

scaled_mask_250_train = scale_train_psBLIF(mask_250_train, I50);
fprintf('Probe only... ')
[~, ps_out]  = psBLIF(scaled_mask_250_train, C);
fprintf('Done.\n')

% probe statistics
mask_250_probs = psBLIF_per_pulse_prob(ps_out);
mask_250_sps = mean(mask_250_probs)*masker_rates(1); % spikes per second


%% loop over dB
db_range = linspace(-4, 4, 21);

fprintf('Level over SPS \n')
parfor idx = 1:length(db_range)
    mask_250 = db_range(idx);
    amp = 10^(mask_250/20)*I50;

    scaled_mask_250_train = scale_train_psBLIF(mask_250_train, amp);

    [~, ps_out]  = psBLIF(scaled_mask_250_train, C);
    % fprintf('Done.\n')

    % probe statistics
    probe_probs = psBLIF_per_pulse_prob(ps_out);

    probe_sps = mean(probe_probs)*masker_rates(1); % spikes per second
    fprintf(['%.2f dB re I50: %f sps \n'], mask_250, probe_sps);
end

%% mask 250 target sps

mask_250_target_sps = 10;

eval_mask_rate = @(out_struct) mean( ...
                    psBLIF_per_pulse_prob(out_struct))*masker_rates(1);

eval_prob_psBLIF = @(amp) wrap_prob_psBLIF(eval_mask_rate, ...
    scale_train_psBLIF(mask_250_train, amp), C);

fprintf('Finding %.2f SPS 250pps...', mask_250_target_sps)
mask_250_amp = psBLIF_find_threshold(eval_prob_psBLIF, mask_250_target_sps);
fprintf('I=%f mA, %.2f re I50\n', mask_250_amp*1e3, 20*log10(mask_250_amp/I50))

scaled_mask_250_train = scale_train_psBLIF(mask_250_train, mask_250_amp);
[~, ps_out]  = psBLIF(scaled_mask_250_train, C);


figure
t_max = mask_250_train(end).pulse_onset + 5e-3;
[p, t] = psBLIF_get_spike_distribution_fast(ps_out, mask_250_train,...
                                             t_max, 1e6);
plot(t, p);
% bar(probs);


%% ------------------------------------------------------------------------
% Find Masker rate over I50 5000 pps
% -------------------------------------------------------------------------

mask_5000_train = build_psBLIF_train(masker_duration, masker_rates(2), pulse_psBLIF);

scaled_mask_5000_train = scale_train_psBLIF(mask_5000_train, I50);
fprintf('Probe only... ')
[~, ps_out]  = psBLIF(scaled_mask_5000_train, C);
fprintf('Done.\n')

% probe statistics
mask_5000_probs = psBLIF_per_pulse_prob(ps_out);
mask_5000_sps = mean(mask_5000_probs)*masker_rates(2); % spikes per second


%% loop over dB
db_range = linspace(-4, 4, 21);

fprintf('Level over SPS \n')
parfor idx = 1:length(db_range)
    mask_5000 = db_range(idx);
    amp = 10^(mask_5000/20)*I50;

    scaled_mask_5000_train = scale_train_psBLIF(mask_5000_train, amp);

    [~, ps_out]  = psBLIF(scaled_mask_5000_train, C);
    % fprintf('Done.\n')

    % probe statistics
    probe_probs = psBLIF_per_pulse_prob(ps_out);

    probe_sps = mean(probe_probs)*masker_rates(2); % spikes per second
    fprintf(['%.2f dB re I50: %f sps \n'], mask_5000, probe_sps);
end

%% mask 5000 target sps

mask_5000_target_sps = 3;

eval_mask_rate = @(out_struct) mean( ...
                    psBLIF_per_pulse_prob(out_struct))*masker_rates(2);

eval_prob_psBLIF = @(amp) wrap_prob_psBLIF(eval_mask_rate, ...
    scale_train_psBLIF(mask_5000_train, amp), C);

fprintf('Finding %.2f SPS 5000pps...', mask_5000_target_sps)
mask_5000_amp = psBLIF_find_threshold(eval_prob_psBLIF, mask_5000_target_sps);
fprintf('I=%f mA, %.2f re I50\n', mask_5000_amp*1e3, 20*log10(mask_5000_amp/I50))

scaled_mask_5000_train = scale_train_psBLIF(mask_5000_train, mask_5000_amp);
[~, ps_out]  = psBLIF(scaled_mask_5000_train, C);

%%
figure
t_max = mask_5000_train(end).pulse_onset + 5e-3;
[p, t] = psBLIF_get_spike_distribution_fast(ps_out, mask_5000_train,...
                                             t_max, 1e6);
plot(t, p);
% bar(probs);


%% ------------------------------------------------------------------------
% Preallocate
% ------------------------------------------------------------------------


%% ========================================================================
% MAIN LOOP
% ========================================================================

scaled_mask_250_train = scale_train_psBLIF(mask_250_train, mask_250_amp);
scaled_mask_5000_train = scale_train_psBLIF(mask_5000_train, mask_5000_amp);
scaled_probe_train = scale_train_psBLIF(probe_train, probe_amp);

%% 250 mask
levels_dB_250 = [-4:1:5];

outputs_250 = cell(length(levels_dB_250), 1);
probs_250 = cell(length(levels_dB_250), 1);
sps_250_mask = NaN(length(levels_dB_250), 1);
sps_250_probe = NaN(length(levels_dB_250), 1);

fprintf("Running simulation mask 250 pps...\n")
for lvl_idx = 1:length(levels_dB_250)
    % 250 pps
    level = levels_dB_250(lvl_idx);
    fac = 10^(level/20);
    this_mask_250 = scale_train_psBLIF(scaled_mask_250_train, fac);
    full_train = concat_trains(this_mask_250, scaled_probe_train, 4e-3);

    [~, this_out]  = psBLIF(full_train, C);
    this_probs = psBLIF_per_pulse_prob(this_out);

    this_mask_sps = mean(this_probs(1:length(mask_250_train)))* ...
                                                        masker_rates(1);
    this_probe_sps = mean(this_probs(end-length(probe_train)+1:end))* ...
                                                        probe_rate;

    fprintf(...
        "%.2f dB re I50: %.2f mask sps, " + ...
        "%.2f probe sps, %.2f decrement\n"...
        , level + 20*log10(mask_250_amp/I50), ...
        this_mask_sps, this_probe_sps, this_probe_sps/probe_target_sps);

    outputs_250{lvl_idx} = this_out;
    probs_250{lvl_idx} = this_probs;
    sps_250_mask(lvl_idx) = this_mask_sps;
    sps_250_probe(lvl_idx) = this_probe_sps;
end

%% 5000 mask

levels_dB_5000 = [-4:1:10];

outputs_5000 = cell(length(levels_dB_5000), 1);
probs_5000 = cell(length(levels_dB_5000), 1);
sps_5000_mask = NaN(length(levels_dB_5000), 1);
sps_5000_probe = NaN(length(levels_dB_5000), 1);

fprintf("Running simulation mask 5000 pps...\n")
parfor lvl_idx = 1:length(levels_dB_5000)
    % 5000 pps
    level = levels_dB_5000(lvl_idx);
    fac = 10^(level/20);
    this_mask_5000 = scale_train_psBLIF(scaled_mask_5000_train, fac);
    full_train = concat_trains(this_mask_5000, scaled_probe_train, 4e-3);

    [~, this_out]  = psBLIF(full_train, C);
    this_probs = psBLIF_per_pulse_prob(this_out);

    this_mask_sps = mean(this_probs(1:length(mask_5000_train)))* ...
                                                        masker_rates(1);
    this_probe_sps = mean(this_probs(end-length(probe_train)+1:end))* ...
                                                        probe_rate;

    fprintf(...
        "%.2f dB re I50: %.2f mask sps, " + ...
        "%.2f probe sps, %.2f decrement\n"...
        , level + 20*log10(mask_5000_amp/I50), ...
        this_mask_sps, this_probe_sps, this_probe_sps/probe_target_sps);

    outputs_5000{lvl_idx} = this_out;
    probs_5000{lvl_idx} = this_probs;
    sps_5000_mask(lvl_idx) = this_mask_sps;
    sps_5000_probe(lvl_idx) = this_probe_sps;
end

%% ========================================================================
% Plot
% ========================================================================

fig = figure("Name","Miller2011_psBLIF_vs_aLIFP", ...
             "DefaultAxesFontSize",13);
fig.Position(3:4) = [1000 420];

tiledlayout(1,2,"Padding","compact","TileSpacing","compact");

% ---- 250 pps ----
nexttile
hold on

scatter(accommodation_Miller2011.Masker250.Raw.MaskerLevel, ...
        accommodation_Miller2011.Masker250.Raw.Recovery, ...
        'o','MarkerEdgeColor','#5b802e','MarkerEdgeAlpha',0.4);

plot(accommodation_Miller2011.Masker250.Medians.MaskerLevel, ...
     accommodation_Miller2011.Masker250.Medians.Recovery, ...
     "kx-","LineWidth",2,"MarkerSize",8);

plot(levels_dB_250, sps_250_probe/probe_target_sps, "o-","LineWidth",2);

xlabel("Masker level [dB re thr]")
ylabel("Probe recovery ratio")
title("250 pps")
grid on

% ---- 5000 pps ----
nexttile
hold on

scatter(accommodation_Miller2011.Masker5000.Raw.MaskerLevel, ...
        accommodation_Miller2011.Masker5000.Raw.Recovery, ...
        'o','MarkerEdgeColor','#5b802e','MarkerEdgeAlpha',0.4);

plot(accommodation_Miller2011.Masker5000.Medians.MaskerLevel, ...
     accommodation_Miller2011.Masker5000.Medians.Recovery, ...
     "kx-","LineWidth",2,"MarkerSize",8);

plot(levels_dB_5000, sps_5000_probe/probe_target_sps, "o-","LineWidth",2);

xlabel("Masker level [dB re thr]")
ylabel("Probe recovery ratio")
title("5000 pps")
grid on

lg = legend("raw data","median data","psBLIF", ...
            "Orientation","horizontal");
lg.Layout.Tile = "north";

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
