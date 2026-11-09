function facil = aLIFP_facil(t, path, C)

    facil = ones(size(t));
    if isempty(path.facil)
        return
    end

    for f_idx = 1:numel(path.facil)

        t_vec = t - path.facil(f_idx);

        f1 = 1 -              exp(- C.facil_f4 * (t_vec + C.facil_f1));
        f2 = 1 + C.facil_f3 * exp(- C.facil_f4 * (t_vec + C.facil_f2));
        facil = facil .* f1 .* f2;
    end
end
