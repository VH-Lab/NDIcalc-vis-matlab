function r = predict(params, cp, co, lp, lo)
% PREDICT - responses of the visual/optogenetic normalization model
%
% R = vis.normalization.predict(PARAMS, CP, CO, LP, LO)
%
% Evaluates the divisive normalization model of Wang et al. (2026):
%
%   R = R_0 + R_max * (cp^n + p_OpPref*lp + p_OpOrth*lo + p_VisOrth*co^n) / ...
%                     (c50^n + cp^n + q_OpPref*lp + q_OpOrth*lo + q_VisOrth*co^n)
%
% CP and CO are the visual contrasts shown to the preferred and the
% orthogonal orientation columns (0-1), and LP and LO the optogenetic drives
% to the preferred and the orthogonal columns, normalized to 0-1. They are
% arrays of the same size (or scalars).
%
% PARAMS is the 1x10 vector
%   [c50 n p_OpPref p_OpOrth p_VisOrth q_OpPref q_OpOrth q_VisOrth R_0 R_max]
% (see vis.normalization.parameterNames).
%
% See also: vis.normalization.fit, vis.normalization.parameterNames

    c50      = params(1);
    n        = params(2);
    pOpPref  = params(3);
    pOpOrth  = params(4);
    pVisOrth = params(5);
    qOpPref  = params(6);
    qOpOrth  = params(7);
    qVisOrth = params(8);
    R0       = params(9);
    Rmax     = params(10);

    num = cp.^n + pOpPref.*lp + pOpOrth.*lo + pVisOrth.*(co.^n);
    den = c50.^n + cp.^n + qOpPref.*lp + qOpOrth.*lo + qVisOrth.*(co.^n);
    r = R0 + Rmax .* (num ./ den);
end
