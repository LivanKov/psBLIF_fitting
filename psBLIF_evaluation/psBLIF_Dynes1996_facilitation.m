%% Dynes1996_psBLIF_vs_aLIFP.m
% Reproduction of Dynes 1996 Fig 4-1
% Comparison between psBLIF and aLIFP
%
% INFO:
% Dynes1996 use monophasic. Felsheim use biphasic.
% In the model, monophasic makes significant difference to biphasic
% as the voltage carried over is negative for biphasic pulses therfore requiring
% much larger amps for the subsequent pulses.

clear; clc;

%% ------------------------------------------------------------------------
% Load experimental data
% ------------------------------------------------------------------------

measured_data = readtable("Dynes_1996_fig4-1.csv");

masker_counts = [1 4 40];        % conditions in paper
phase_len     = 100e-6;          % 100 us
% In the paper, pulses are 100us cathodic monophasic pulses
% sblif use 40 us monophasic for whatever reason

masker_interval = 1e-3; % spacing is 1ms for maskers

pulse.pulse_onset        = 0;
pulse.positive_duration  = phase_len;
pulse.positive_amplitude = 1;
pulse.interphase_gap     = 0;
pulse.negative_duration  = 0;
pulse.negative_amplitude = 0;

%% ------------------------------------------------------------------------
% Model parameters
% ------------------------------------------------------------------------

C = psBLIF_default_parameters();
C.use_facil = 1;
C.use_alifp_facil = 0;
% C.tau = C.tau/4
C.dont_carry_voltage = 0;

% C = ALF_default_parameters();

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



% %%%% mp like here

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
% Compute single pulse threshold (reference)
% ------------------------------------------------------------------------

% ---- psBLIF ----
% single_pulse = build_psBLIF_pulse_train(1, phase_len);

eval_prob_single = @(amp) psBLIF_single_pulse_prob(pulse, amp, C);

I50_single_pulse = psBLIF_find_threshold(eval_prob_single, 0.5);


%% ------------------------------------------------------------------------
% Masker amplitude (89% of single pulse threshold)
% ------------------------------------------------------------------------
% as of paper, maskers are 1dB below resting threshold

masker_amp = 0.89 * I50_single_pulse;

%% ------------------------------------------------------------------------
% Loop over masker conditions
% ------------------------------------------------------------------------

for m_ind = 1:numel(masker_counts)

    num_masker = masker_counts(m_ind);

    masker_probe_interval = measured_data.(sprintf('x%d', num_masker)) * 1e-3; % data is in ms -> s
    masker_probe_ration_db = measured_data.(sprintf('y%d', num_masker));

    % remove nan
    not_nan = ~isnan(masker_probe_interval);
    masker_probe_interval = masker_probe_interval(not_nan);
    masker_probe_ration_db = masker_probe_ration_db(not_nan);

    masker_probe_ratio = 10.^(masker_probe_ration_db / 20);  % dB to linear

    %% preallocate for output
    I50_ratio = nan(size(masker_probe_interval));

    %% Loop over IPIs

    for ind = 1:numel(masker_probe_interval)

        mpi  = masker_probe_interval(ind);

        % ipi_us = round(masker_probe_interval(ind));

        %% ---------------- psBLIF ----------------

        % Build full pulse train: maskers + probe
        probe_train = build_masker_probe_psBLIF( ...
                        num_masker, ...
                        masker_amp, ...
                        masker_interval, ...
                        mpi, ...
                        pulse);

        eval_probe_ps = @(amp) psBLIF_final_pulse_prob( ...
                            @(a) psBLIF_wrapper_scale_probe(a, probe_train, C), amp);

        % Because of voltage carry over, even though the second pulse is
        % almost 0, the probability might still be high, so the threshold
        % finding will not work.
        try
            I50_probe_ps = psBLIF_find_threshold(eval_probe_ps, 0.5);
        catch ME
            if ME.identifier == 'MATLAB:fzero:ValuesAtEndPtsSameSign'
                I50_probe_ps = NaN;
            else
                rethrow(ME)
            end
        end


        I50_ratio(ind) = I50_probe_ps / I50_single_pulse;

    end

    %% --------------------------------------------------------------------
    % Plot
    %% --------------------------------------------------------------------

    fig = figure("Name", sprintf("Dynes1996_%dMaskers", num_masker), ...
                 "DefaultAxesFontSize",13);
    fig.OuterPosition(3:4) = [650 600];

    hold on;

    plot(masker_probe_interval*1e3, masker_probe_ratio, 'x', ...
        'MarkerSize',10,'LineWidth',2);

    plot(masker_probe_interval*1e3, I50_ratio, ...
        'LineWidth',2, "Color","#0072BD");

    % plot(masker_probe_interval*1e3, I50_ratio_a, ...
    %     '--','LineWidth',2, "Color","#D95319");

    legend("data","psBLIF","aLIFP","Location","southeast");
    ylabel("I_{50} / Single pulse I_{50}");
    xlabel("Masker probe Interval [ms]");
    ylim([0.2 1.3]);
    grid on;

end

%% ========================================================================
% Helper functions
% ========================================================================

function pulse_train = build_psBLIF_pulse_train(n, phase_dur)
    % 1 ms ipi
    % amp must be scaled later

    pulse_train = struct([]);

    for k = 1:n
        pulse_train(k).pulse_onset        = (k-1)*1e-3; % dummy spacing
        pulse_train(k).positive_duration  = phase_dur;
        pulse_train(k).positive_amplitude = 1;
        pulse_train(k).interphase_gap     = 0;
        pulse_train(k).negative_duration  = 0;
        pulse_train(k).negative_amplitude = 0;
    end
end

function p = psBLIF_single_pulse_prob(pulse, amp, C)

    scaled = pulse;
    scaled.positive_amplitude = scaled.positive_amplitude * amp;
    scaled.negative_amplitude = scaled.negative_amplitude * amp;

    [~, out] = psBLIF(scaled, C);
    % [~, out] = ALF(scaled, C);
    p = psBLIF_per_pulse_prob(out);
    p = p(1);
end

function p = psBLIF_final_pulse_prob(fun, amp)
    [~, alifp_ret] = fun(amp);
    p = psBLIF_per_pulse_prob(alifp_ret);
    p = p(end);
    % fprintf("end %d\n", p);
    % fprintf("fst %d %d\n", sum([alifp_ret{1}.path_prob]), amp);
end


function pulse_train = build_masker_probe_psBLIF( ...
                        num_masker, masker_amp, masker_interval, mpi, pulse)
    % amp of masker is fixed,
    % amp of probe must be scaled later

    % ---- Maskers ----
    for k = 1:num_masker
        pulse_train(k) = pulse;
        pulse_train(k).pulse_onset        = (k-1) * masker_interval;
        pulse_train(k).positive_amplitude = ...
            pulse_train(k).positive_amplitude * masker_amp;
        pulse_train(k).negative_amplitude = ...
            pulse_train(k).negative_amplitude * masker_amp;
    end

    % ---- Probe ----
    pulse_train(num_masker+1) = pulse;
    pulse_train(num_masker+1).pulse_onset        = ...
        pulse_train(num_masker).pulse_onset + mpi;
end

function [history, alifp_ret] = ...
        psBLIF_wrapper_scale_probe(amplitude, pulse_train, C)

    scaled = pulse_train;

    % Only scale last pulse (probe)

    scaled(end).positive_amplitude = ...
        scaled(end).positive_amplitude * amplitude;

    scaled(end).negative_amplitude = ...
        scaled(end).negative_amplitude * amplitude;

    [history, alifp_ret] = psBLIF(scaled, C);
    % [history, alifp_ret] = ALF(scaled, C);
end
