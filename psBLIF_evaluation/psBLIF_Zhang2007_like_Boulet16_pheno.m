%% Zhang2007_psBLIF.m
% Spike rate over time bins
clear; clc;


%% ------------------------------------------------------------------------
% Pulse definition (biphasic)
% ------------------------------------------------------------------------

pulse_psBLIF.pulse_onset        = 0;
pulse_psBLIF.positive_duration  = 40e-6;
pulse_psBLIF.positive_amplitude = 1;
pulse_psBLIF.interphase_gap     = 0;
pulse_psBLIF.negative_duration  = 40e-6;
pulse_psBLIF.negative_amplitude = -1;

C = psBLIF_default_parameters();
C = psBLIF_precompute_canc_idx(pulse_psBLIF, C);

C.use_facil = 0;
C.use_adap = 1;
C.scale_negative_amplitude = .5;
C.dont_carry_voltage = 1;

C.use_exp_facil = 0;
C.use_exp_acc = 0;

C.m_a = 99;
C.c_inc = 0.09;
C.t_a = 100e-3;


C.use_refrac = 0;
C.arp = C.arp/1.5;
C.rrp = C.rrp/1.5;

%% new set

pulse_psBLIF.pulse_onset        = 0;
pulse_psBLIF.positive_duration  = 40e-6;
pulse_psBLIF.positive_amplitude = 1;
pulse_psBLIF.interphase_gap     = 0;
pulse_psBLIF.negative_duration  = 40e-6;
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



% C = psBLIF_default_parameters();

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
% Amplitudes
% ------------------------------------------------------------------------


eval_prob = @(amp) psBLIF_final_pulse_prob( ...
                    @(a) psBLIF_wrapper_scale_all(a, pulse_psBLIF, C), amp);

tic
fprintf('Find I50, RS...\n')

I50 = psBLIF_find_threshold(eval_prob, 0.5);
I_u = psBLIF_find_threshold(eval_prob, 0.5+.341);
I_l = psBLIF_find_threshold(eval_prob, 0.5-.341);

sigma = (I_u-I_l)/2;
relative_spread = sigma/I50;

fprintf('I50 = %f uA; RS = %f; Took %f sec\n', I50*1e6, ...
    relative_spread, toc)


amp_fac = [(1-2*relative_spread), 1, ...
    (1+5*relative_spread), (1+10*relative_spread)];


%% ------------------------------------------------------------------------
% Time bins
% ------------------------------------------------------------------------

pulse_rates = [250, 800, 1000, 5000, 10000];
% pulse_rates = [250, 800, 1000, 5000, 10000];

x_bins = [0;4;12;24;36;48;100;200;300] * 1e-3; % seconds
x_values = x_bins(2:end) - diff(x_bins)/2;

%% ------------------------------------------------------------------------
% storage
% ------------------------------------------------------------------------
mean_spiking_probability = nan(length(pulse_rates), length(amp_fac), ...
                                 length(x_values));

histograms = cell(length(pulse_rates), length(amp_fac));

dists = cell(length(pulse_rates), length(amp_fac));
trains = cell(length(pulse_rates), length(amp_fac));

%% ========================================================================
% MAIN LOOP
% ========================================================================


for p_ind = 1:length(pulse_rates)

    rate = pulse_rates(p_ind);

    % ---- Build pulse train ----
    pulse_train = build_psBLIF_train(0.3, rate, pulse_psBLIF);

    parfor amp_ind = 1:length(amp_fac)

        amp = amp_fac(amp_ind) * I50;

        % ---- Run model ----
        tic
        fprintf('pps = %f; amp = %f ...', rate, amp)
        [~, out_ps] = psBLIF_wrapper_scale_all(amp, pulse_train, C);
        fprintf('Took %f sec\n', toc)

        dists{p_ind, amp_ind} = out_ps;
        trains{p_ind, amp_ind} = pulse_train;

    end
end

%% ========================================================================
% Statistics
% ========================================================================

hist_fs = 1e6;


for p_ind = 1:length(pulse_rates)
    for amp_ind = 1:length(amp_fac)
        % ---- Spike distribution ----
        train = trains{p_ind, amp_ind};
        t_max = train(end).pulse_onset + 1e-2;
        out_ps = dists{p_ind, amp_ind};

        dist = psBLIF_get_spike_distribution_fast(out_ps, train, ...
                                                    t_max, hist_fs);

        histograms{p_ind, amp_ind} = dist;

        % ---- Bin into spike rate ----
        for ind = 1:(length(x_bins)-1)

            i1 = round(x_bins(ind)     * hist_fs) + 1;
            i2 = round(x_bins(ind + 1) * hist_fs);

            curr_dist = dist(i1:i2);

            mean_spiking_probability(p_ind, amp_ind, ind) = ...
                sum(curr_dist) / (x_bins(ind+1) - x_bins(ind));
        end
    end
end

%% Nonesense
% hist_fs_plot = 10e2;
% 
% nnn = round(hist_fs/hist_fs_plot);
% bla = psBLIF_get_spike_distribution_fast(dists{1, 4}, trains{1,4}, ...
%                                                     400e-3, hist_fs);
% m = floor(length(dist)/nnn);
% new_dist = sum(reshape(bla(1:m*nnn), nnn, []));
% 
% figure
% plot(new_dist)



%% ========================================================================
% Plot
% ========================================================================

hist_fs_plot = 1e3;

nnn = round(hist_fs/hist_fs_plot);


fig = figure("Name","Zhang2007_psBLIF", ...
             "DefaultAxesFontSize",13);
fig.OuterPosition(3:4) = [1200, 700];

set(gcf,'Color','white')

row_col = [length(amp_fac), length(pulse_rates)];

t = tiledlayout(row_col(1), row_col(2), ...
    'TileSpacing','compact','Padding','compact');

ax = gobjects(row_col);

for row_amp_ind = 1:length(amp_fac)
    for column_rate_ind = 1:length(pulse_rates)

        ax(row_amp_ind, column_rate_ind) = nexttile;
        hold on

        dist = histograms{column_rate_ind, row_amp_ind};

        m = floor(length(dist)/nnn);

        new_dist = sum(reshape(dist(1:m*nnn), nnn, []));

        t_vec = (0:length(new_dist)-1)/hist_fs_plot;
        dt_ = t_vec(2)-t_vec(1);
        plot(t_vec, new_dist/dt_);

        grid on

        ylim([0, 2000])
        xlim([0, 0.3])


        plot(x_values, squeeze(mean_spiking_probability(column_rate_ind, row_amp_ind, :)), ...
            'o-', ...
            'LineWidth',2, ...
            "Color","#D95319");

    end
end
%%
% leg = legend(ax, "psBLIF", Orientation="horizontal");
% leg.Layout.Tile = 'north';

% Column headers
for c = 1:length(pulse_rates)
    title(ax(1,c), pulse_rates(c), ...
        'FontWeight','bold', 'FontSize',14);
end

% Row labels on right side
rows = {'x','y','z','w'};
for r = 1:length(amp_fac)
    ylabel(ax(r,1), sprintf('%.2f      \n*thr      ',amp_fac(r)), ...
        'Rotation',0, ...
        ...% 'HorizontalAlignment','right', ...
        'VerticalAlignment','middle', ...
        'FontWeight','bold', ...
        'FontSize',14);
end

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
