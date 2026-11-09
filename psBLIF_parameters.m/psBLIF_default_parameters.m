function C = psBLIF_default_parameters()
    % pBLIF
    C.fs     = 1e6;
    C.tau    = 250e-6;
    C.varphi = 35e-6;

    C.mu     = 105e-6;
    C.sigma  = 4.6e-6;

    C.jit_a1 = 109e-6;
    C.jit_a2 = 3.24e-6;
    C.jit_a3 = 136e-6;

    C.lat_a1 = 106e-6;
    C.lat_a2 = 5.14e-6;
    C.lat_a3 = 368e-6;
    C.lat_a4 = 472e-6;

    % refractory
    C.use_refrac = true;
    C.arp = 0.3e-3;
    C.rrp = 1.5e-3;
    C.q = 0.76;
    C.r = 8.77e-3;

    % adaptation
    C.use_adap = true;
    C.t_a = 60e-3;
    C.m_a = 1.06;
    C.c_inc = 0.01;

    % facilitation
    C.use_facil = true;
    C.coeffs = [1.3e9, -2.42e6, 1.68e3, 0.51];

    % bookeeping
    C.max_path = 40;

    % aLIFP facil
    C.use_alifp_facil = false;
    C.facil_f1 =  0.1e-3;
    C.facil_f2 = -1.4e-3;
    C.facil_f3 =  0.45;
    C.facil_f4 =  0.9e3;
    C.limit_facil = 1;
    C.facil_f5 = 0.5; % the limit value

    % voltage carry over and negative amplitude scaling/compression
    % this does not influence BLIF calculation, only the voltage
    % carry over to the next pulse
    C.dont_carry_voltage = 0;
    C.scale_negative_amplitude = 1;
    % scale_negative_amplitude:
    % 1: no scaling; 0: no negative amplitude (like monphasic)
    % Joshi: 0.75; Goldwyn: 0.33

    C.dont_charge_during_ARP = true;

    % else
    C.precompute = false;
    C.use_t0 = true;
    C.TLIF_only = false;

    % boulet like facil and acc
    % scaling:
    % 1: scale on prob
    % 2: scale on 'effective' voltage
    % 3: scale but clip to 50%
    C.subthr_scaling = 1; % scale on prob

    % facil
    C.use_exp_facil = false;
    C.facil_tau     = .6e-3;
    C.f_inc         = 5.5;
    C.f_max         = 10;

    % accommodation
    C.use_exp_acc = false;
    C.acc_f_inc   = .4;
    C.acc_s_inc   = .01;
    C.acc_f_tau   = 1.5e-3;
    C.acc_s_tau   = 50e-3;
    C.acc_max     = 3;
end
