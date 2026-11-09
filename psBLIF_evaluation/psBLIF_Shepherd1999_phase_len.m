%% Shepherd 1999 Phase Length
% Threshold vs phase length
clear; clc;

%% ------------------------------------------------------------------------
% Load data
% ------------------------------------------------------------------------

measured_data = readtable("Shepherd_Javel_1999_fig5.csv");

phase_lengths = 50:10:200; % µs

data_I50 = nan(7,1);

% figure
% hold on
% for ind = 1:7
%     curr_x = measured_data{:, (ind * 2 - 1)};
%     curr_data = measured_data{:, (ind * 2)};
%     plot(curr_x, curr_data)
% end
%% ------------------------------------------------------------------------
% Extract experimental I50
% ------------------------------------------------------------------------

for ind = 1:7
    curr_x = measured_data{:, (ind * 2 - 1)};
    curr_data = measured_data{:, (ind * 2)};

    curr_x = 10 .^ (curr_x / 20) * 1e-3;

    valid = ~isnan(curr_x);
    curr_x = curr_x(valid);
    curr_data = curr_data(valid);

    [m, ~] = aLIFP_fit_gaussian(curr_x, curr_data);

    data_I50(ind) = m;
end

%% ------------------------------------------------------------------------
% psBLIF parameters
% ------------------------------------------------------------------------

C = psBLIF_default_parameters();
% C = ALF_default_parameters();

C = psBLIF_good_boulet_mask_probe();

psBLIF_I50 = nan(size(phase_lengths));
aLIFP_I50 = nan(size(phase_lengths));


%% ========================================================================
% MAIN LOOP
% ========================================================================

for idx = 1:length(phase_lengths)

    phase_us = phase_lengths(idx);
    phase_s  = phase_us * 1e-6;

    % ---- define biphasic pulse ----
    pulse.pulse_onset        = 0;
    pulse.positive_duration  = phase_s;
    pulse.positive_amplitude = 1;
    pulse.interphase_gap     = 1e-6; % corresponds to the "0" sample
    pulse.negative_duration  = phase_s;
    pulse.negative_amplitude = -1;

    % ---- evaluate firing probability ----
    eval_prob = @(amp) psBLIF_single_pulse_prob(pulse, amp, C);

    % ---- find threshold ----
    psBLIF_I50(idx) = psBLIF_find_threshold(eval_prob, 0.5);


    % === aLIFP ===
    % a_pulse = [zeros(10,1); -1 * ones(phase_lengths(idx), 1);0; ...
    %         ones(phase_lengths(idx),1); zeros(100,1)];

    a_pulse = psBLIF_to_aLIFP_train(pulse, 1e6);

    eval_aLIFP = @(amp) evaluate_probability_aLIFP(a_pulse, amp);

    aLIFP_I50(idx) = psBLIF_find_threshold(eval_aLIFP, 0.5);

end


%% ------------------------------------------------------------------------
% Normalize to 100 µs
% ------------------------------------------------------------------------

[~, idx100] = min(abs(phase_lengths - 100));

data_norm   = data_I50   / data_I50(3);   % data uses 100 µs as reference
ps_model_norm  = psBLIF_I50 / psBLIF_I50(idx100);
a_model_norm  = aLIFP_I50 / aLIFP_I50(idx100);

%% ------------------------------------------------------------------------
% Plot
% ------------------------------------------------------------------------

fig = figure("Name","Shepherd_Javel_1999_psBLIF", ...
             "DefaultAxesFontSize",13);
fig.InnerPosition(3:4) = [550 420];

hold on

plot([60, 80, 100, 120, 140, 160, 180], ...
     data_norm, ...
     'x','MarkerSize',10,'LineWidth',2,'Color','#000000', ...
     'DisplayName','Data');

plot(phase_lengths, ps_model_norm, ...
     '-','LineWidth',2,"Color","#D95319", ...
     'DisplayName','psBLIF');
plot(phase_lengths, a_model_norm, ...
     '--','LineWidth',2,'Color','#0072BD', ...
     'DisplayName','aLIFP');

grid on
ylabel("I_{50} / I_{50} at 100 µs")
xlabel("Phase length [µs]")
legend("Location","best")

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

function p_total = evaluate_probability_aLIFP(pulse, amplitude)
    [out_dist] = aLIFP(pulse * amplitude);
    p_total = sum([out_dist.total_probability]);
end
