%% Shepherd 1999 Firing efficency
% Monophasic vs biphasic pulse comparison
% Comparison: data vs psBLIF
clear; clc;

%% ------------------------------------------------------------------------
% Load data
% ------------------------------------------------------------------------

measured_data = readtable("test_data/Shepherd_Javel_1999_fig4.csv");

% convert dB → linear current
x_monophasic = 10 .^ (measured_data.x_nm / 20) * 1e-3;
x_biphasic   = 10 .^ (measured_data.x_nb / 20) * 1e-3;

data_monophasic = measured_data.negative_monophasic(~isnan(x_monophasic));
x_monophasic(isnan(x_monophasic)) = [];

data_biphasic = measured_data.negative_biphasic(~isnan(x_biphasic));
x_biphasic(isnan(x_biphasic)) = [];

% experimental I50 (monophasic reference)
[mono_I50_data, ~] = aLIFP_fit_gaussian(x_monophasic, data_monophasic);

% convert x-axis to dB re monophasic I50
x_monophasic = 20 * log10(x_monophasic / mono_I50_data);
x_biphasic   = 20 * log10(x_biphasic   / mono_I50_data);

%% ------------------------------------------------------------------------
% psBLIF parameters
% ------------------------------------------------------------------------

C = psBLIF_default_parameters();
% C = ALF_default_parameters();

phase_us = 100;
phase_s  = phase_us * 1e-6;

C = psBLIF_good_boulet_mask_probe();

%% ------------------------------------------------------------------------
% Define pulses
% ------------------------------------------------------------------------

% ---- monophasic (cathodic) ----
pulse_mono.pulse_onset        = 0;
pulse_mono.positive_duration  = phase_s;
pulse_mono.positive_amplitude = 1;
pulse_mono.interphase_gap     = 0;
pulse_mono.negative_duration  = 0;
pulse_mono.negative_amplitude = 0;

% ---- biphasic ----
pulse_bi.pulse_onset        = 0;
pulse_bi.positive_duration  = phase_s;
pulse_bi.positive_amplitude = 1;
pulse_bi.interphase_gap     = 0;
pulse_bi.negative_duration  = phase_s;
pulse_bi.negative_amplitude = -1;

%% find I50

eval_prob_mono = @(amp) psBLIF_single_pulse_prob(pulse_mono, amp, C);
mono_I50 = psBLIF_find_threshold(eval_prob_mono, 0.5);

eval_prob_bi = @(amp) psBLIF_single_pulse_prob(pulse_bi, amp, C);
bi_I50 = psBLIF_find_threshold(eval_prob_bi, 0.5);


%% ------------------------------------------------------------------------
% Compute probabilities
% ------------------------------------------------------------------------

% amplitudes = 0.5:0.01:0.8;   % relative scale (same as original)

db_list = -3:.1:3;

prob_mono = zeros(size(db_list));
prob_bi   = zeros(size(db_list));

prob_m_a   = zeros(size(db_list));
prob_b_a   = zeros(size(db_list));


% amplitudes = zeros(size(db_list));

for a_ind = 1:length(db_list)

    amp = 10^(db_list(a_ind)/20);

    prob_mono(a_ind) = psBLIF_single_pulse_prob(pulse_mono, amp*mono_I50, C);
    prob_bi(a_ind)   = psBLIF_single_pulse_prob(pulse_bi,   amp*mono_I50, C);

    prob_m_a(a_ind) = aLIFP(psBLIF_to_aLIFP_train(pulse_mono, 1e6)*amp*mono_I50).total_probability;
    prob_b_a(a_ind) = aLIFP(psBLIF_to_aLIFP_train(pulse_bi, 1e6)*amp*mono_I50).total_probability;

end

%% ------------------------------------------------------------------------
% Normalize amplitudes (dB re monophasic I50)
% ------------------------------------------------------------------------

% [mono_I50_model, ~] = aLIFP_fit_gaussian(amplitudes, prob_mono);

% amplitudes_dB = 20 * log10(amplitudes / mono_I50_model);

%% ------------------------------------------------------------------------
% Plot
% ------------------------------------------------------------------------

fig = figure("Name","Shepherd_Javel_1999_psBLIF_fig5b", ...
             "DefaultAxesFontSize",13);

hold on

plot(x_monophasic, data_monophasic, ...
     'x','LineWidth',2,'MarkerSize',10,'Color','#000000', ...
     'DisplayName',"data monophasic");

plot(db_list, prob_mono, ...
     '-','LineWidth',2,'Color','#0072BD', ...
     'DisplayName',"psBLIF monophasic");

plot(x_biphasic, data_biphasic, ...
     'x','LineWidth',2,'MarkerSize',10,'Color','#D95319', ...
     'DisplayName',"data biphasic");

plot(db_list, prob_bi, ...
     '-','LineWidth',2,'Color','#D95319', ...
     'DisplayName',"psBLIF biphasic");

plot(db_list, prob_m_a, ...
     '-','LineWidth',2,'Color','#d919b9', ...
     'DisplayName',"aLIFP mono");

plot(db_list, prob_b_a, ...
     '-','LineWidth',2,'Color','#19d926', ...s
     'DisplayName',"aLIFP biphasic");

xlim([-2 3])
ylim([0 1.01])
grid on

legend("Location","southeast");

xlabel("Amplitude [dB re monophasic threshold]")
ylabel("Spiking probability P_s")

%% ------------------------------------------------------------------------
% Helper
% ------------------------------------------------------------------------

function p = psBLIF_single_pulse_prob(pulse, amp, C)

    scaled = pulse;
    scaled.positive_amplitude = scaled.positive_amplitude * amp;
    scaled.negative_amplitude = scaled.negative_amplitude * amp;

    [~, out] = psBLIF(scaled, C);
    % [~, out] = ALF(scaled, C);
    p = psBLIF_per_pulse_prob(out(1));
end

ffun = @psBLIF_single_pulse_prob;
