function C = psBLIF_good_fels_refrac_javel_params()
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

end
