function [R2m, R2c] = r2lme(mdl)
% Nakagawa & Schielzeth marginal / conditional R2 for fitlme models
% (random-intercept models only)
    Ffix = fitted(mdl, 'Conditional', false);   % fixed effects only
    vf   = var(Ffix);
    [psi, mse] = covarianceParameters(mdl);
    vr   = 0;
    for i = 1:numel(psi)
        vr = vr + sum(diag(psi{i}));            % random-intercept variances
    end
    ve   = mse;                                  % residual variance
    tot  = vf + vr + ve;
    R2m  = vf / tot;
    R2c  = (vf + vr) / tot;
end