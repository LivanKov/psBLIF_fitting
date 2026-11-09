function C = psBLIF_good_boulet_double_params()
    C = psBLIF_default_parameters();
    % C = psBLIF_precompute_canc_idx(pulse_psBLIF, C);

    C.dont_carry_voltage = 1;
    C.TLIF_only = 1;
    C.use_t0 = 1;
    C.dont_charge_during_ARP = 1;

    % facil
    C.use_facil = 0;

    C.use_exp_facil = 1;
    C.facil_tau     = .3e-3;
    C.f_inc         = 4.8;
    C.f_max         = inf;%10;

    % acc
    C.use_alifp_facil = 0;

    C.use_exp_acc = 1;
    C.acc_f_tau   = 1.3e-3;
    C.acc_f_inc   = .3;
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
    C.arp = 0.35e-3;
    C.rrp = 0.9e-3; %1.5e-3;
    C.q = 0.76*.5;
    C.r = 0.00877*2;

end
