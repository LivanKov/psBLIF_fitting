%% aaaaaaaaaa.m
% Doubelpulses like in Boulet16PhD
% fig 3.11 3.12 4.11 5.8 5.11
clear; clc;

% Monophasic paired pulse stimuli were created with an initial masker
% pulse, followed by a probe pulse, each with a pulse duration of 50 μs.
% Masker and probe pulses were temporally separated by 60 various IPIs
% drawn from 20 exponentially-spaced IPIs from 0.15 to 10 ms and 40
% linearly-spaced IPIs from 0.151 to 4 ms. The masker pulse current level
% was set to the 50 % single-pulse-equivalent FE Probe pulses were then
% delivered at 80 linearly-spaced current levels ranging from 0 to 200 pA.


% also add 100 us for 10k pps! 150 us would be just 6.66k pps
spacing_ipi = sort([0.1 linspace(0.151, 4, 40), ...
              logspace(log10(0.15), log10(10), 20)])*1e-3; % in sec

%% ------------------------------------------------------------------------
% pulse parameters
% -------------------------------------------------------------------------

pulse_psBLIF.pulse_onset        = 0;
pulse_psBLIF.positive_duration  = 40e-6;
pulse_psBLIF.positive_amplitude = 1;
pulse_psBLIF.interphase_gap     = 0e-6;
pulse_psBLIF.negative_duration  = 0e-6;
pulse_psBLIF.negative_amplitude = 0;


%% ------------------------------------------------------------------------
% Model parameters
% -------------------------------------------------------------------------

% C = psBLIF_default_parameters();
% C.TLIF_only = 0;
% 
% C.use_facil = 0;
% 
% %% new set
% 
% pulse_psBLIF.pulse_onset        = 0;
% pulse_psBLIF.positive_duration  = 40e-6;
% pulse_psBLIF.positive_amplitude = 1;
% pulse_psBLIF.interphase_gap     = 0;
% pulse_psBLIF.negative_duration  = 00e-6;
% pulse_psBLIF.negative_amplitude = -1;
% 
% 
% C = psBLIF_default_parameters();
% % C = psBLIF_precompute_canc_idx(pulse_psBLIF, C);
% 
% C.dont_carry_voltage = 1;
% C.TLIF_only = 1;
% C.use_t0 = 1;
% C.dont_charge_during_ARP = 1;
% 
% % facil
% C.use_facil = 0;
% 
% C.use_exp_facil = 1;
% C.facil_tau     = .3e-3;
% C.f_inc         = 4.8;
% C.f_max         = inf;%10;
% 
% % acc
% C.use_alifp_facil = 0;
% 
% C.use_exp_acc = 1;
% C.acc_f_tau   = 1.3e-3;
% C.acc_f_inc   = .3;
% C.acc_s_tau   = 50e-3;
% C.acc_s_inc   = .01;
% C.acc_max     = inf; %3;
% 
% % sra
% C.use_adap = 1;
% C.t_a = 100e-3; %60e-3;
% C.m_a = inf; %1.06;
% C.c_inc = 0.005;
% 
% % ref
% C.use_refrac = 1;
% C.arp = 0.35e-3;
% C.rrp = 0.9e-3; %1.5e-3;
% C.q = 0.76*.5;
% C.r = 0.00877*2;

%
C = psBLIF_good_boulet_double_params();

C = psBLIF_good_boulet_mask_probe();

C.subthr_scaling = 2;

C.acc_f_inc   = 0.1;
C.acc_s_inc   = 0.02;

C.f_inc       = 4.2;

% felsheim
C.arp = 370e-6;
C.rrp = 2556e-6;
C.q = 0.102;
C.r = 0.377; % p

C.use_refrac = 1;

% javel



%% ------------------------------------------------------------------------
% Compute single pulse threshold (reference)
% -------------------------------------------------------------------------

eval_prob = @(amp) psBLIF_single_pulse_prob(pulse_psBLIF, amp, C);

tic
fprintf('Find I50, RS...\n')

I50 = psBLIF_find_threshold(eval_prob, 0.5);
I_u = psBLIF_find_threshold(eval_prob, 0.5+.341);
I_l = psBLIF_find_threshold(eval_prob, 0.5-.341);

sigma = (I_u-I_l)/2;
relative_spread = sigma/I50;

fprintf('I50 = %f uA; RS = %f; Took %f sec\n', I50*1e6, ...
    relative_spread, toc)


%% ------------------------------------------------------------------------
% Loop over ipi
% -------------------------------------------------------------------------

subthr_ipi = zeros(length(spacing_ipi), 1);
supra_ipi  = zeros(length(spacing_ipi), 1);


for ind = 1:length(spacing_ipi)

    ipi  = spacing_ipi(ind);

    first_pulse = pulse_psBLIF;
    first_pulse.positive_amplitude = first_pulse.positive_amplitude*I50;
    first_pulse.negative_amplitude = first_pulse.negative_amplitude*I50;

    second_pulse = pulse_psBLIF;
    second_pulse.pulse_onset = ipi;

    double_pulse(1) = first_pulse;
    double_pulse(2) = second_pulse;


    supra_fun = @(amp) second_supra(@(a) psBLIF_wrapper_scale_probe(a, ...
                                                    double_pulse, C), ...
                                    amp);
    subthr_fun = @(amp) second_subthr(@(a) psBLIF_wrapper_scale_probe(a, ...
                                                    double_pulse, C), ...
                                    amp);

    try
        I_subthr = psBLIF_find_threshold(subthr_fun, 0.5);
    catch ME
        if ME.identifier == 'MATLAB:fzero:ValuesAtEndPtsSameSign'
            I_subthr = -Inf;
        else
            rethrow(ME)
        end
    end


    try
        I_supra = psBLIF_find_threshold(supra_fun, 0.5);
    catch ME
        if ME.identifier == 'MATLAB:fzero:ValuesAtEndPtsSameSign'
            I_supra = Inf;
        else
            rethrow(ME)
        end
    end

    subthr_ipi(ind) = I_subthr;
    supra_ipi (ind) = I_supra;
end


%% ------------------------------------------------------------------------
% Plot
% -------------------------------------------------------------------------

figure
row_col = [2 1];

t = tiledlayout(row_col(1), row_col(2), ...
    'TileSpacing','compact','Padding','compact');

ax = gobjects(row_col);

% first panel: subthreshold
ax(1) = nexttile;

plot(spacing_ipi*1e3, subthr_ipi/I50 ...
    ,'o-' ...
    )
xscale log
xlim([0.09 10])
ylim([0.5 1.1])
grid on
ylabel('I_{sub}/I_{thr}')

% second panel: supra
ax(2) = nexttile;

plot(spacing_ipi*1e3, supra_ipi/I50...
    ,'o-' ...
    )
yscale log
xscale log
xlim([0.09 10])
ylim([0.8, 7])
grid on
ylabel('I_{supra}/I_{thr}')
xlabel('mS')

set(gcf,'Color','white')

%% ========================================================================
% Helper functions
% =========================================================================


function p = psBLIF_single_pulse_prob(pulse, amp, C)

    scaled = pulse;
    scaled.positive_amplitude = scaled.positive_amplitude * amp;
    scaled.negative_amplitude = scaled.negative_amplitude * amp;

    [~, out] = psBLIF(scaled, C);
    p = psBLIF_per_pulse_prob({out{1}});

end

function subthr_prob = second_subthr(fun, amp)
    [subthr_prob, ~] = psBLIF_second_pulse_prob_gpt(fun, amp);
end

function supra_prob = second_supra(fun, amp)
    [~, supra_prob] = psBLIF_second_pulse_prob_gpt(fun, amp);
end

function [subthr_prob, supra_prob] = psBLIF_second_pulse_prob(fun, amp)
    [hist, alifp_ret] = fun(amp);
    assert(length(hist) == 2)
    assert(length(alifp_ret{2}) == 2)

    % frist pulse spiking
    assert(hist{1}(1).spike == 1)
    assert(hist{1}(1).prev_idx == 0)
    assert(hist{1}(1).path_idx == 1)

    % frist pulse no spiking
    assert(hist{1}(2).spike == 0)
    assert(hist{1}(2).prev_idx == 0)
    assert(hist{1}(1).path_idx == 2)

    % second pulse supra
    assert(hist{2}(1).spike == 1)
    assert(hist{2}(1).prev_idx == 1)

    % second pulse sub
    assert(hist{2}(3).spike == 1)
    assert(hist{2}(3).prev_idx == 2)

    supra_prob = hist{2}(1).spk_prob
    subthr_prob = hist{2}(3).spk_prob

end

function [subthr_prob, supra_prob] = psBLIF_second_pulse_prob_gpt(fun, amp)

    [hist, alifp_ret] = fun(amp);

    assert(length(hist) == 2)

    supra_prob = 0;
    subthr_prob = 0;

    % Find first-pulse path indices
    first_spike_idx = [];
    first_nospike_idx = [];

    for i = 1:length(hist{1})
        assert(hist{1}(i).prev_idx == 0)

        if hist{1}(i).spike
            first_spike_idx = hist{1}(i).path_idx;
        else
            first_nospike_idx = hist{1}(i).path_idx;
        end
    end

    % Find second-pulse spike probabilities
    for i = 1:length(hist{2})

        if ~hist{2}(i).spike
            continue
        end

        parent_idx = hist{2}(i).prev_idx;

        if ~isempty(first_spike_idx) && parent_idx == first_spike_idx
            supra_prob = hist{2}(i).spk_prob;
        elseif ~isempty(first_nospike_idx) && parent_idx == first_nospike_idx
            subthr_prob = hist{2}(i).spk_prob;
        end
    end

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
end
