function names = parameterNames()
% PARAMETERNAMES - names of the parameters of the visual/optogenetic normalization model
%
% NAMES = vis.normalization.parameterNames()
%
% Returns the 1x10 cell array
%   {'c50','n','p_OpPref','p_OpOrth','p_VisOrth','q_OpPref','q_OpOrth','q_VisOrth','R_0','R_max'}
% in the order of the parameter vectors of vis.normalization.predict and
% vis.normalization.fit.
%
% See also: vis.normalization.predict

    names = {'c50','n','p_OpPref','p_OpOrth','p_VisOrth', ...
             'q_OpPref','q_OpOrth','q_VisOrth','R_0','R_max'};
end
