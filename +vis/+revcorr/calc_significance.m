function [p_val, cdf, rescale] = calc_significance(sta,spike_num)
%CALC_SIGNIFICANCE - generate the p-value array and the rescaled matrix
%for plotting by taking in the sta and spike_num
%
% [P_VAL, RESCALE] = CALC_SIGNIFICANCE(STA,SPIKE_NUM)
%
% Inputs:
%  STA - the STA array for calculation
%  SPIKE_NUM, the number of spikes in the original json file
%
% OUTPUTS:
%  P_VAL - an array with the same size as STA array, and record the
%  significance of each pixel
%  RESCALE - an array with the same size as STA array. It takes the value
%  of P_VAL array and rescale it for plotting purposes. 

cdf = vis.revcorr.get_cdf_val(sta, spike_num);

p_val = log10(2 * cdf);
above = cdf >= 0.5;
p_val(above) = -1 * log10(2 * (1 - cdf(above)));

rescale = zeros(size(sta));
high = p_val >= -log10(2*0.05);
low = p_val <= log10(2*0.05);
rescale(high) = vlt.math.rescale(p_val(high), [-log10(2*0.05) -log10(2*1e-8)], [193 256]);
rescale(low) = vlt.math.rescale(p_val(low), [log10(2*1e-8) log10(2*0.05)], [0 64]);

end
