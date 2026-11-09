%% Javel1990_psBLIF_vs_aLIFP.m
% Reproduction of Javel 1990
% Mean firing probability vs stimulus level
% Comparison: psBLIF vs aLIFP

clear; clc;

%% ------------------------------------------------------------------------
% Load experimental data
% ------------------------------------------------------------------------

load('Javel1990.mat')

colors = ["#0072BD", "#D95319", "#EDB120", "#7E2F8E"];

%% ------------------------------------------------------------------------
% Stimulation parameters
% ------------------------------------------------------------------------

pulse_rates = [100, 200, 400, 800];   % pps
duration_s  = 0.1;                    % 100 ms
amplitudes_a   = (1:0.1:3.2) * 1e-3;
amplitudes_ps  = (1:0.1:3.2) * 1e-3 *0.6;
amplitudes_ps  = (1:0.1:3.2) * 1e-3; % alf

db_list = (-2:.5:8);


%% ------------------------------------------------------------------------
% Pulse definition (100 µs biphasic)
% ------------------------------------------------------------------------

% ---- aLIFP ----
pulse_aLIFP = [-1*ones(50,1); ones(50,1)];

% ---- psBLIF ----
phase_len_s = 50e-6;

pulse_psBLIF.pulse_onset        = 0;
pulse_psBLIF.positive_duration  = phase_len_s;
pulse_psBLIF.positive_amplitude = 1;
pulse_psBLIF.interphase_gap     = 0;
pulse_psBLIF.negative_duration  = phase_len_s;
pulse_psBLIF.negative_amplitude = -1;

C = psBLIF_default_parameters();
% C = ALF_default_parameters();
C = psBLIF_good_boulet_mask_probe();

C.subthr_scaling = 2;

C.acc_f_inc   = 0.01;
C.acc_s_inc   = 0.005;

C.f_inc       = 1.2;

C.c_inc       = 0.007;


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

% C.rrp = 596e-6;

% % sra
% C.c_inc       = 0.0055;
% C.t_a         = 100e-3;

% % facil
% C.use_exp_facil = 1;
% C.f_inc         = 2.5;
% C.facil_tau     = 220e-6;


% % acc
% C.use_exp_acc = 1;

% C.acc_f_inc   = 0.1;
% C.acc_f_tau   = 900e-6;

% C.acc_s_inc   = 0.0015;
% C.acc_s_tau   = 100e-3;



%% ------------------------------------------------------------------------
% Find 50%, 100pps
% ------------------------------------------------------------------------

stim_100 = build_psBLIF_train(duration_s, ...
                            100, pulse_psBLIF);
stim_100 = stim_100(1:end-1); % to match aLIFP code


eval_prob = @(amp) psBLIF_train_prob( ...
                @(a) psBLIF_wrapper_scale_all(a, stim_100, C), ...
                                    amp);


psBLIF_I50 = psBLIF_find_threshold(eval_prob, 0.5)

%% --- aLIFP
alifp_train = psBLIF_to_aLIFP_train(stim_100, 1e6);

% eval_prob_alifp = @(amp) evaluate_probability_aLIFP_train(alifp_train, amp);
% aLIFP_I50 = psBLIF_find_threshold(eval_prob_alifp, 0.5)

%% ------------------------------------------------------------------------
% Preallocate
% ------------------------------------------------------------------------

mean_prob_a  = zeros(length(pulse_rates), length(db_list));
mean_prob_a_2  = zeros(length(pulse_rates), length(db_list));
mean_prob_ps = zeros(length(pulse_rates), length(db_list));

%% ========================================================================
% MAIN LOOP psBLIF
% ========================================================================

tic();
for p_ind = 1:length(pulse_rates)

    rate = pulse_rates(p_ind);

    pulse_train_ps = build_psBLIF_train(duration_s, ...
                                        rate, pulse_psBLIF);
    pulse_train_ps = pulse_train_ps(1:end-1); % like alifp

    % ---- Amplitude loop ----
    for a_ind = 1:length(db_list)

        amp = 10^(db_list(a_ind)/20)*psBLIF_I50;

        % ---- psBLIF ----
        [~, alifp_ret] = ...
            psBLIF_wrapper_scale_all(amp, ...
                                     pulse_train_ps, C);

        per_pulse_prob = psBLIF_per_pulse_prob(alifp_ret);

        mean_prob_ps(p_ind, a_ind) = ...
            mean(per_pulse_prob);

        % % ---- aLIFP ----
        % out_a = aLIFP(psBLIF_to_aLIFP_train(pulse_train_ps, 1e6) * amp);
        % mean_prob_a(p_ind, a_ind) = ...
        %     mean([out_a.total_probability]);
    end
end
toc()


%% ========================================================================
% MAIN LOOP aLIFP
% ========================================================================

% alifp_pulse = [-1 * ones(50,1); zeros(0,1); ones(50,1)];

% tic();
% for p_ind = 1:length(pulse_rates)
%
%     rate = pulse_rates(p_ind);
%
%     pulse_train_ps = build_psBLIF_train(duration_s, ...
%                                         rate, pulse_psBLIF);
%     pulse_train_ps = pulse_train_ps(1:end-1); % like alifp
%
%     % ---- Amplitude loop ----
%     for a_ind = 1:length(db_list)
%
%         amp = 10^(db_list(a_ind)/20)*aLIFP_I50;
%
%         % ---- aLIFP ----
%
%         alifp_train = psBLIF_to_aLIFP_train(pulse_train_ps, 1e6);
%
%         % alifp_train = aLIFP_get_pulse_train(0.1e6, ...
%             % pulse_rates(p_ind), alifp_pulse);
%
%         out_a = aLIFP(alifp_train * amp);
%         mean_prob_a_2(p_ind, a_ind) = ...
%             mean([out_a.total_probability]);
%     end
% end
% toc

%% ------------------------------------------------------------------------
% Reference threshold (100 pps)
% ------------------------------------------------------------------------

% [I50_a,  ~] = aLIFP_fit_gaussian(amplitudes_a, mean_prob_a(1,:));
% [I50_ps, ~] = aLIFP_fit_gaussian(amplitudes_ps, mean_prob_ps(1,:));

%% ========================================================================
% Plot
% ========================================================================

fig = figure("Name","Javel1990_psBLIF_vs_aLIFP", ...
             "DefaultAxesFontSize",13);
fig.InnerPosition(3:4) = [700 550];
hold on

for p_ind = 1:length(pulse_rates)

    rate = pulse_rates(p_ind);

    [data_amp, data_prob] = ...
        extract_javel_data(data_Javel1990, rate);

    data_amp = 10.^(data_amp/20);

    if rate == 100
        [data_threshold,~] = ...
            aLIFP_fit_gaussian(data_amp, data_prob);
    end

    % ---- Plot experimental ----
    plot(20*log10(data_amp/data_threshold), ...
         data_prob, ...
         'x', ...
         'Color',"#4b4b4b", ...
         'MarkerSize',10, ...
         'LineWidth',2, ...
         'DisplayName',sprintf("Data %d pps\n", rate));

    % ---- Plot aLIFP ----
    % plot(20*log10(amplitudes_a/I50_a), ...
    %      mean_prob_a(p_ind,:), ...
    %      '--', ...
    %      'Color',colors(p_ind), ...
    %      'LineWidth',1.8);
    plot(db_list, ...
         mean_prob_a(p_ind,:), ...
         '--', ...
         'Color',"#ca1ccd", ...
         'LineWidth',1.8, ...
         'DisplayName',sprintf("aLIFP %d pps\n", rate));


    % ---- Plot psBLIF ----
    % plot(20*log10(amplitudes_ps/I50_ps), ...
    %      mean_prob_ps(p_ind,:), ...
    %      '-', ...
    %      'Color',colors(p_ind), ...
    %      'LineWidth',1.8);
    plot(db_list, ...
         mean_prob_ps(p_ind,:), ...
         '-', ...
         'Color',"#cd951c", ...
         'LineWidth',1.8, ...
         'DisplayName',sprintf("psBLIF %d pps\n", rate));

    % ---- Plot aLIFP2 ----
    % plot(20*log10(amplitudes_ps/I50_ps), ...
    %      mean_prob_ps(p_ind,:), ...
    %      '-', ...
    %      'Color',colors(p_ind), ...
    %      'LineWidth',1.8);
    plot(db_list, ...
         mean_prob_a_2(p_ind,:), ...
         '-', ...
         'Color',"#3fd919", ...
         'LineWidth',1.8, ...
         'DisplayName',sprintf("aLIFP2 %d pps\n", rate));
end

ylabel("Mean firing probability")
xlabel("Stimulus level [dB re 100 pps]")
xlim([-2 8])
grid on

legend("Location","northoutside", ...
    "Orientation","horizontal", ...
    "NumColumns",3);

%% ========================================================================
% Helper Functions
% ========================================================================

function [history, alifp_ret] = ...
        psBLIF_wrapper_scale_all(amplitude, pulse_train, C)

    scaled = pulse_train;

    for k = 1:numel(scaled)
        scaled(k).positive_amplitude = ...
            scaled(k).positive_amplitude * amplitude;

        scaled(k).negative_amplitude = ...
            scaled(k).negative_amplitude * amplitude;
    end

    [history, alifp_ret] = psBLIF(scaled, C);
    % [history, alifp_ret] = ALF(scaled, C);

end

function pulse_train = build_psBLIF_train(duration_s, rate, pulse)

    ipi = 1/rate;
    n   = 1 + floor(duration_s/ipi);

    for k = 1:n
        pulse_train(k) = pulse;
        pulse_train(k).pulse_onset = (k-1)*ipi;
    end
end

function [amp, prob] = extract_javel_data(data_struct, rate)

    switch rate
        case 100
            amp  = data_struct.hundred(:,1);
            prob = data_struct.hundred(:,2);

        case 200
            amp  = data_struct.twoH(:,1);
            prob = data_struct.twoH(:,2);

        case 400
            amp  = data_struct.fourH(:,1);
            prob = data_struct.fourH(:,2);

        case 800
            amp  = data_struct.eightH(:,1);
            prob = data_struct.eightH(:,2);

        otherwise
            error("Unsupported pulse rate.")
    end
end


function p = psBLIF_train_prob(fun, amp)
    [~, alifp_ret] = fun(amp);
    p = mean(psBLIF_per_pulse_prob(alifp_ret));
    % fprintf("end %d\n", p);
    % fprintf("fst %d %d\n", sum([alifp_ret{1}.path_prob]), amp);
end


function p_total = evaluate_probability_aLIFP_train(train, amplitude)
    [out_dist] = aLIFP(train * amplitude);
    p_total = mean([out_dist.total_probability]);
end
