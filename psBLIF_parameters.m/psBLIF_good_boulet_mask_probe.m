function C = psBLIF_good_boulet_mask_probe()
    C = psBLIF_good_boulet_double_params();

    C.arp = 0.3e-3;

    % C.use_adap = 1;
    % C.t_a = 100e-3; %60e-3;
    % C.m_a = 1.06; %1.06;
    % C.c_inc = 0.01;

    C.use_t0 = 1;
    C.dont_charge_during_ARP = 1;


    C.use_exp_facil = 1;

    C.facil_tau     = .2e-3;
    C.f_inc         = 4.8;


    C.use_exp_acc = 1;

    C.acc_f_tau   = 1.3e-3;
    C.acc_f_inc   = .3;

    C.acc_s_tau   = 60e-3;
    C.acc_s_inc   = .03;

end
