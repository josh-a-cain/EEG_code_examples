function result = restingConnectivity(EEG, regions, csdG, csdH)
%RESTINGCONNECTIVITY Region-to-region phase coupling from a cleaned EEG recording.
%   RESULT = RESTINGCONNECTIVITY(EEG, REGIONS, CSDG, CSDH) follows one recording
%   from cleaned data to region-by-region connectivity in five steps:
%
%     1. Sharpen the signal in space with a surface Laplacian.
%     2. Split the recording into stretches that contain no cuts.
%     3. Find this person's alpha peak and build frequency bands around it.
%     4. Band-pass filter each stretch, take its phase, and compare channels in
%        short windows using three coupling measures.
%     5. Average channel pairs into region pairs.
%
%   Inputs
%     EEG         EEGLAB dataset with fields data, srate, chanlocs and event
%     regions     struct array with fields name (char) and channels (cell array)
%     csdG, csdH  transform matrices from the CSD Toolbox function GetGH
%
%   Output fields
%     wpli, dwpli, ispc   region x region x band x condition
%     windowCount         band x condition, windows behind each average
%     bandsHz             band x 2, lower and upper edges
%     alphaPeakHz         this person's alpha peak
%
%   Needs the Signal Processing Toolbox and the CSD Toolbox.

% Analysis settings
windowSeconds   = 2;          % length of each connectivity window
trimCycles      = 3;          % cycles dropped at both ends of every stretch
alphaSearchHz   = [8 14];     % where to look for the alpha peak
spectrumSeconds = 4;          % window length for the power spectrum

sampleRate = EEG.srate;
nSamples   = size(EEG.data, 2);
labels     = upper({EEG.chanlocs.labels});

%% 1. Surface Laplacian
% Neighbouring electrodes pick up much of the same activity through the scalp. The
% Laplacian keeps what is local to each electrode, which reduces false coupling.
data = double(CSD(single(EEG.data), csdG, csdH));
nChannels = size(data, 1);

%% 2. Stretches without cuts
% Cleaning removes bad sections and joins what is left. EEGLAB marks each join with
% a "boundary" event. Phase jumps there, so no filter or window may cross one.
isBoundary = strcmp({EEG.event.type}, 'boundary');     % false for numeric event types
cutSamples = ceil([EEG.event(isBoundary).latency]);

% [OMITTED E1] Decodes the recording's markers into experimental conditions.
% Returns the condition names and a table of blocks: [first last condition].
[conditionNames, blocks] = omitted('E1', EEG.event, nSamples);
nConditions = numel(conditionNames);

stretches = zeros(0, 3);      % [first last condition], in samples
for iBlock = 1:size(blocks, 1)
    first = blocks(iBlock, 1);
    last  = blocks(iBlock, 2);
    inner = cutSamples(cutSamples > first & cutSamples <= last);

    starts = unique([first, inner])';
    stops  = [starts(2:end) - 1; last];
    stretches = [stretches; ...
        starts, stops, repmat(blocks(iBlock, 3), numel(starts), 1)]; %#ok<AGROW>
end
stretchLength = stretches(:, 2) - stretches(:, 1) + 1;

%% 3. Frequency bands built around this person's alpha peak
% The alpha rhythm sits near 10 Hz on average but differs between people. Fixed bands
% can split one person's alpha across two bands, so the edges follow the peak.
%
% The spectrum uses Welch's method, written out here so that no window crosses a cut.
nFft   = round(spectrumSeconds * sampleRate);
taper  = 0.5 - 0.5 * cos(2 * pi * (0:nFft - 1) / nFft);
power  = zeros(nChannels, nFft);
nTaken = 0;
for iStretch = 1:size(stretches, 1)
    for first = stretches(iStretch, 1):floor(nFft / 2):(stretches(iStretch, 2) - nFft + 1)
        piece  = data(:, first:first + nFft - 1);
        piece  = bsxfun(@minus, piece, mean(piece, 2));
        power  = power + abs(fft(bsxfun(@times, piece, taper), [], 2)) .^ 2;
        nTaken = nTaken + 1;
    end
end
if nTaken == 0
    error('restingConnectivity:TooShort', ...
        'No clean stretch is as long as %g seconds.', spectrumSeconds);
end

% Interpolate log power onto a fine grid with equal steps in octaves. The peak can
% then be placed more precisely than the spacing of the FFT allows.
fftHz    = (0:nFft - 1) * sampleRate / nFft;
isUsed   = fftHz >= 2 & fftHz <= 40;
fineHz   = 2 .^ (log2(alphaSearchHz(1)):0.01:log2(alphaSearchHz(2)));
logPower = mean(log10(power(:, isUsed) / nTaken), 1);    % average over channels
finePower = interp1(log2(fftHz(isUsed)), logPower, log2(fineHz), 'spline');

% A maximum at the edge of the range is the slope of the spectrum, not a rhythm.
[~, iPeak] = max(finePower);
if iPeak == 1 || iPeak == numel(fineHz)
    error('restingConnectivity:NoAlphaPeak', ...
        'No alpha peak between %g and %g Hz.', alphaSearchHz);
end
alphaPeakHz = fineHz(iPeak);

%               delta theta  low alpha        high alpha   beyond   beta
edgesHz    = [1, 3, alphaPeakHz - 2, alphaPeakHz, alphaPeakHz + 3, 20, 30];
bandsHz    = [edgesHz(1:end - 1)', edgesHz(2:end)'];
nBands     = size(bandsHz, 1);

%% 4. Phase coupling between every pair of channels
measures = {'wpli', 'dwpli', 'ispc'};
channelSums = struct();
for iMeasure = 1:numel(measures)
    channelSums.(measures{iMeasure}) = zeros(nChannels, nChannels, nBands, nConditions);
end
windowCount  = zeros(nBands, nConditions);
windowLength = round(windowSeconds * sampleRate);

for iBand = 1:nBands
    % Slow rhythms need long filters. Setting the length in cycles, not in samples,
    % keeps it proportionate: a fixed length suits only one band.
    filterOrder  = 2 * ceil(trimCycles * sampleRate / bandsHz(iBand, 1) / 2);
    coefficients = fir1(filterOrder, bandsHz(iBand, :) / (sampleRate / 2), 'bandpass');

    % The filter and the Hilbert transform both distort the ends of a stretch. For the
    % same reason, the trim is also set in cycles.
    trimLength = ceil(trimCycles * sampleRate / bandsHz(iBand, 1));
    minLength  = max(3 * filterOrder + 1, windowLength + 2 * trimLength);

    for iStretch = find(stretchLength >= minLength)'
        condition = stretches(iStretch, 3);
        piece     = data(:, stretches(iStretch, 1):stretches(iStretch, 2));

        % FILTFILT runs forwards and backwards, so it adds no delay of its own. Both
        % functions work down columns, hence the transposes. Given the matrix the
        % other way round, they would mix channels instead of time points.
        analytic = hilbert(filtfilt(coefficients, 1, piece')).';
        analytic = analytic(:, trimLength + 1:end - trimLength);

        for iWindow = 1:floor(size(analytic, 2) / windowLength)
            last   = iWindow * windowLength;
            signal = analytic(:, last - windowLength + 1:last);

            % Phase clustering: how steady is the phase difference? With unit-length
            % phasors, one matrix product answers this for all pairs at once.
            phasor = signal ./ abs(signal);
            ispc   = abs(phasor * phasor') / windowLength;

            % Weighted phase-lag index: does one channel lead or trail consistently?
            % Only the imaginary part counts, so coupling with zero lag, which volume
            % conduction can produce, is ignored.
            sumImag    = zeros(nChannels);
            sumAbsImag = zeros(nChannels);
            sumSquares = zeros(nChannels);
            for iSeed = 1:nChannels
                imagCross = imag(bsxfun(@times, signal(iSeed, :), conj(signal)));
                sumImag(iSeed, :)    = sum(imagCross, 2);
                sumAbsImag(iSeed, :) = sum(abs(imagCross), 2);
                sumSquares(iSeed, :) = sum(imagCross .^ 2, 2);
            end
            wpli = abs(sumImag) ./ sumAbsImag;

            % The debiased form removes the terms that pair a sample with itself. They
            % push the estimate up when a window holds few samples. It can be negative.
            dwpli = (sumImag .^ 2 - sumSquares) ./ (sumAbsImag .^ 2 - sumSquares);

            % With no imaginary part at all the ratio is 0/0: no lagged coupling.
            wpli(sumAbsImag == 0)  = 0;
            dwpli(sumAbsImag == 0) = 0;

            channelSums.wpli(:, :, iBand, condition) = ...
                channelSums.wpli(:, :, iBand, condition) + wpli;
            channelSums.dwpli(:, :, iBand, condition) = ...
                channelSums.dwpli(:, :, iBand, condition) + dwpli;
            channelSums.ispc(:, :, iBand, condition) = ...
                channelSums.ispc(:, :, iBand, condition) + ispc;
            windowCount(iBand, condition) = windowCount(iBand, condition) + 1;
        end
    end
end

%% 5. From channel pairs to region pairs
% Labels must match in full. A substring search would put FP1 in a region that lists
% P1, and so move a frontal electrode to the back of the head.
nRegions = numel(regions);
members  = cell(1, nRegions);
for iRegion = 1:nRegions
    members{iRegion} = find(ismember(labels, upper(regions(iRegion).channels)));
    if isempty(members{iRegion})
        error('restingConnectivity:EmptyRegion', ...
            'No channels found for region "%s".', regions(iRegion).name);
    end
end

for iMeasure = 1:numel(measures)
    name = measures{iMeasure};
    regionMeans = nan(nRegions, nRegions, nBands, nConditions);

    for iCondition = 1:nConditions
        for iBand = 1:nBands
            % With no usable windows this is 0/0, so the result stays NaN (missing).
            channelMeans = channelSums.(name)(:, :, iBand, iCondition) ...
                / windowCount(iBand, iCondition);
            channelMeans(logical(eye(nChannels))) = NaN;     % ignore self-pairs

            for iRow = 1:nRegions
                for iColumn = iRow:nRegions                  % symmetric: do half
                    block = channelMeans(members{iRow}, members{iColumn});
                    value = mean(block(~isnan(block)));
                    regionMeans(iRow, iColumn, iBand, iCondition) = value;
                    regionMeans(iColumn, iRow, iBand, iCondition) = value;
                end
            end
        end
    end
    result.(name) = regionMeans;
end

result.windowCount    = windowCount;
result.bandsHz        = bandsHz;
result.alphaPeakHz    = alphaPeakHz;
result.regionNames    = {regions.name};
result.conditionNames = conditionNames;

% [OMITTED E2] How the full pipeline uses these values after this point.
end

function varargout = omitted(id, varargin) %#ok<STOUT>
% Stands in for a step that is not published. The README explains each ID.
error('CodeExamples:Omitted', 'Step %s is intentionally not published.', id);
end
