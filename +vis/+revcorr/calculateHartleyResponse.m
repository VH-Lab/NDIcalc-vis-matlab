function [response, spikeTimes] = calculateHartleyResponse(s, kx_v, ky_v, frameTimes, rf, kwargs)
%CALCULATEHARTLEYRESPONSE - Compute the response of a model cell to a Hartley stimulus
%
% [RESPONSE, SPIKETIMES] = vis.revcorr.calculateHartleyResponse(S, KX_V, KY_V, FRAMETIMES, RF, 'NAME', VALUE, ...)
%
% Calculates the linear response of a model neuron with a spatiotemporal receptive field (RF)
% to a Hartley stimulus sequence. The response is the mean dot product of the stimulus and the
% receptive field at each time point.
%
% Inputs:
%  S - the s parameters of the Hartley stimulus
%  KX_V - the kx parameters of the Hartley stimulus
%  KY_V - the ky parameters of the Hartley stimulus
%  FRAMETIMES - the time points of the Hartley stimulus frames
%  RF - the spatiotemporal receptive field (MxMxNumTimeSteps)
%
% Optional Name-Value pairs:
%  rfDeltaT - the time step of the receptive field (default: 0.005)
%  rfNumTimeSteps - the number of time steps in the receptive field (default: size(RF,3))
%  responseDeltaT - the time step for reconstructing the response (default: 0.01)
%  max_TimeBlock_StartTime - maximum start time to consider for response calculation (default: 500)
%  threshold - threshold for detecting spikes in the response (default: 1)
%  rfTimeRange - the total duration of the receptive field (default: rfDeltaT * rfNumTimeSteps)
%  Verbose - if true, print the percentage complete as the calculation runs
%     (default: true)
%  progressFcn - an optional handle called as PROGRESSFCN(FRACTION), with
%     FRACTION from 0 to 1, as the calculation proceeds. See
%     ndi.fun.progressReporter. Defaults to doing nothing.
%
% Outputs:
%  RESPONSE - the continuous response trace of the model cell
%  SPIKETIMES - the times where the response exceeds the threshold

arguments
    s
    kx_v
    ky_v
    frameTimes
    rf
    kwargs.rfDeltaT (1,1) double = 0.005
    kwargs.rfNumTimeSteps (1,1) double = size(rf, 3)
    kwargs.responseDeltaT (1,1) double = 0.01
    kwargs.max_TimeBlock_StartTime (1,1) double = 500
    kwargs.threshold (1,1) double = 1
    kwargs.rfTimeRange double = []
    kwargs.Verbose (1,1) logical = true
    kwargs.progressFcn = []
end

rfDeltaT = kwargs.rfDeltaT;
rfNumTimeSteps = kwargs.rfNumTimeSteps;
responseDeltaT = kwargs.responseDeltaT;
max_TimeBlock_StartTime = kwargs.max_TimeBlock_StartTime;
threshold = kwargs.threshold;
Verbose = kwargs.Verbose;

if isempty(kwargs.rfTimeRange)
    rfTimeRange = rfDeltaT * size(rf,3);
else
    rfTimeRange = kwargs.rfTimeRange;
end

M = size(rf, 1);

% Define response times
responseTimes = frameTimes(1):responseDeltaT:frameTimes(end) + rfTimeRange;

% Filter response times based on max_TimeBlock_StartTime
I = responseTimes < max_TimeBlock_StartTime;
responseTimes = responseTimes(I);

numTimeSteps = size(responseTimes, 2);
response = zeros(numTimeSteps, 1);

% RF needs to be applied backwards in time for convolution/dot product
rf_backwards = rf(:, :, end:-1:1);

if size(rf_backwards,3) ~= rfNumTimeSteps
    error('rfNumTimeSteps is %d, but RF has %d time steps.', rfNumTimeSteps, size(rf,3));
end

% The mean of each image times the receptive field, for each ky, kx and time
% step. An image is the real plus the imaginary part of a product of complex
% exponentials; see vis.revcorr.generate_STA.
[kx,~,kx_index] = unique(kx_v(:));
[ky,~,ky_index] = unique(ky_v(:));
E_ky = exp(2i*pi*ky*(0:M-1)/M);
E_kx = exp(2i*pi*kx*(0:M-1)/M);
drive = zeros(numel(ky), numel(kx), rfNumTimeSteps);
for k = 1:rfNumTimeSteps
    Z = E_ky * rf_backwards(:,:,k) * E_kx.';
    drive(:,:,k) = (real(Z) + imag(Z)) / numel(rf);
end

% Calculate response
 % The worker limit comes from the user's NDI parallel preferences. At 0 this
 % loop runs serially in the client, which is what happens unless the user has
 % opened a pool or asked NDI to open one. See ndi.fun.parallelWorkers.
numberOfWorkers = ndi.fun.parallelWorkers();

 % Progress is counted in completed iterations rather than read off the loop
 % index: parfor works through the range in an arbitrary order, so i tells us
 % nothing about how much is left. See ndi.fun.parforProgress.
[tick, tickEvery] = ndi.fun.parforProgress(numTimeSteps,...
	@(fraction) calculateHartleyResponseProgress(fraction,Verbose,kwargs.progressFcn),...
	numberOfWorkers);

parfor (i = 1:numTimeSteps, numberOfWorkers)
    % Determine the time interval for the current response point
    % We need stimulus history of length rfTimeRange ending at responseTimes(i)
    t_end = responseTimes(i);
    t_start = t_end - rfTimeRange;

    [p, hartley_stimulus_times] = vis.revcorr.get_frames(s, kx_index, ky_index, frameTimes, t_start, t_end);

    % Which image was shown at each RF time step, sampled as in
    % vis.revcorr.hartley_stimulus_resampled_time
    shown = vlt.math.stepfunc(reshape(hartley_stimulus_times,1,[]), [p.s p.kx_v p.ky_v]', ...
        linspace(t_start, t_end-eps, rfNumTimeSteps));

    % s is 0 for a grey screen, which adds nothing
    k = find(shown(1,:)~=0 & ~isnan(shown(1,:)));
    response(i) = sum(shown(1,k) .* drive(sub2ind(size(drive), shown(3,k), shown(2,k), k)));
    if any(isnan(shown(1,:)))
        response(i) = NaN;
    end

    if isnan(response(i))
        error('Error. \n NaN at idx %d.', i)
    end

     % Gate here rather than inside tick: parfor cannot tell a function handle
     % called with the loop variable from an array sliced by it, and rejects
     % tick(i) as MATLAB:parfor:sliced_function_handle. This also costs nothing
     % but a mod on the iterations that do not report.
    if mod(i,tickEvery)==0 || i==numTimeSteps
        tick();
    end
end

% Find spikes
peak_idx = find(response > threshold);
spikeTimes = responseTimes(peak_idx);

end % calculateHartleyResponse()

function calculateHartleyResponseProgress(fraction,Verbose,progressFcn)

if Verbose,
    disp([num2str(round(100*fraction)) '%']);
end;

if ~isempty(progressFcn),
    progressFcn(fraction);
end;

end
