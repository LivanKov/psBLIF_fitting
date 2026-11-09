% Demo script path vs stochastic model
clear; clc;

%% ------------------------------------------------------------------------
% Model parameters
% -------------------------------------------------------------------------

C = psBLIF_default_parameters();
C.use_facil = 0;
C.use_exp_acc = 0;
C.use_exp_facil = 0;
C.use_adap = 0;
C.use_t0 = 0;

C.use_refrac = 1;
C.dont_carry_voltage = 1;
C.scale_negative_amplitude = 1;

C.dont_charge_during_ARP = 1;

C.t_a = 0.1;
C.m_a = inf;
% C.c_inc

C.max_path = 40;
C.TLIF_only = 1;

% C.arp = 280e-6;
C.rrp = 0;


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


%% ------------------------------------------------------------------------
% Build pulse train
% -------------------------------------------------------------------------


pulse_psBLIF.pulse_onset        = 0;
pulse_psBLIF.positive_duration  = 1e-6;
pulse_psBLIF.positive_amplitude = 1;
pulse_psBLIF.interphase_gap     = 0;
pulse_psBLIF.negative_duration  = 00e-6;
pulse_psBLIF.negative_amplitude = -1;

%% ------------------------------------------------------------------------
% Amplitudes
% ------------------------------------------------------------------------

eval_prob = @(amp) psBLIF_final_pulse_prob( ...
                    @(a) psBLIF_wrapper_scale_all(a, pulse_psBLIF, C), amp);

tic
fprintf('Find I50, RS...\n')

I50 = psBLIF_find_threshold(eval_prob, 0.5);
I_u = psBLIF_find_threshold(eval_prob, 0.5+.341);
I_l = psBLIF_find_threshold(eval_prob, 0.5-.341);
I99 = psBLIF_find_threshold(eval_prob, 0.99);

sigma = (I_u-I_l)/2;
relative_spread = sigma/I50;

fprintf('I50 = %f uA; RS = %f; Took %f sec\n', I50*1e6, ...
    relative_spread, toc)

%% ------------------------------------------------------------------------
% FE function
% -------------------------------------------------------------------------

amps = linspace(I50-10*sigma, I50+10*sigma);
outs = cell(size(amps));
probs = NaN(size(amps));

for i_amp = 1:length(amps)
    amplitude = amps(i_amp);
    [hist, out] = psBLIF_wrapper_scale_all(amplitude, pulse_psBLIF, C);
    outs{i_amp} = out;
    probs(i_amp) = psBLIF_final_pulse_prob_from_struct(out);
end

%% plot FE
% figure
% plot(amps, probs)


%% ------------------------------------------------------------------------
% Run psBLIF
% -------------------------------------------------------------------------

rate = 5000; % pps
dur = 0.3; % s

% rate = 1/250e-6;
% dur = 2*250e-6;

pulse_train = build_psBLIF_train(dur, rate, pulse_psBLIF);

onsets = [pulse_train.pulse_onset];
amplitude = I99;

fprintf('Running model...')
tic
[history, alifp_ret] = psBLIF_wrapper_scale_all(amplitude, pulse_train, C);
% WSA(amplitude, pulse_train, C);
fprintf('Took %f sec\n', toc)


%% ------------------------------------------------------------------------
% Extract spike probabilities per pulse
% -------------------------------------------------------------------------

n_pulses = length(pulse_train);
p_spike = zeros(1, n_pulses);

for k = 1:n_pulses
    paths = alifp_ret{k};
    if isempty(paths)
        p_spike(k) = 0;
    else
        p_spike(k) = sum([paths.path_prob]);
    end
end

%% ------------------------------------------------------------------------
% Plot results BAR
% -------------------------------------------------------------------------

figure;
% bar(1:n_pulses, p_spike);
bar(onsets, p_spike, 1);
% xlabel('Pulse index');
ylabel('Spike probability');
title('psBLIF spike probability per pulse');
grid on;

%% ------------------------------------------------------------------------
% DO MC
% -------------------------------------------------------------------------

scaled_train = scale_train(amplitude, pulse_train);
[aaa, bbb] = psBLIF_mc(scaled_train, C);

%%
n_mc = 1000;

res_cell_arr = cell(n_mc, length(scaled_train));
fprintf('Running model...')
tic
for nnn = 1:n_mc
    [aaa, bbb] = psBLIF_mc(scaled_train, C);
    res_cell_arr(nnn,:) = aaa;
end
fprintf('Took %f sec\n', toc)

mean_spike = mean(cellfun(@(x) x.spike, res_cell_arr), 1);

%% plot

figure;
% bar(1:n_pulses, p_spike);
bar(onsets, mean_spike, 1);
% xlabel('Pulse index');
ylabel('Spike probability');
title('psBLIF\_mc spike probability per pulse');
grid on;



%% ========================================================================
% Helper functions
% ========================================================================

function pulse_train = build_psBLIF_train(duration_s, rate, pulse)

    ipi = 1/rate;
    n   = floor(duration_s / ipi);

    pulse_train = repmat(pulse, 1, n);

    for k = 1:n
        pulse_train(k).pulse_onset = (k-1)*ipi;
    end
end

function [scaled] = scale_train(amplitude, pulse_train)
    scaled = pulse_train;

    for k = 1:numel(scaled)
        scaled(k).positive_amplitude = ...
            scaled(k).positive_amplitude * amplitude;

        scaled(k).negative_amplitude = ...
            scaled(k).negative_amplitude * amplitude;
    end
end

function [history, out] = ...
        psBLIF_wrapper_scale_all(amplitude, pulse_train, C)

    scaled = pulse_train;

    for k = 1:numel(scaled)
        scaled(k).positive_amplitude = ...
            scaled(k).positive_amplitude * amplitude;

        scaled(k).negative_amplitude = ...
            scaled(k).negative_amplitude * amplitude;
    end

    [history, out] = psBLIF(scaled, C);
end
% DEF
WSA = @psBLIF_wrapper_scale_all;


function p = psBLIF_final_pulse_prob_from_struct(out)
    if length(out{end}) == 0
        p = 0;
    else
        p = sum([out{end}.path_prob]);
    end
end


function p = psBLIF_final_pulse_prob(fun, amp)
    [~, out] = fun(amp);
    if length(out{end}) == 0
        p = 0;
    else
        p = sum([out{end}.path_prob]);
    end
end

function rate = psBLIF_spike_rate(amp, pulse_train, C, bin_width)
    [history, alifp_ret] = psBLIF_wrapper_scale_all(amp, pulse_train, C);
    p_vec = psBLIF_per_pulse_prob(alifp_ret);
    rate = sum(p_vec)/bin_width;
end
