function model = fit_sh_cue_field(r, q, cfg)
% Fit each cue feature as a smooth real spherical-harmonic field.

    Y = real_sh_basis_cartesian(r, cfg.shOrder);
    coefficients = pinv(Y) * q;

    model.coefficients = coefficients;
    model.order = cfg.shOrder;

end
