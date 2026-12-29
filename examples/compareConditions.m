function [stats, figureHandle] = compareConditions(values, conditionNames, bandNames, yLabel)
%COMPARECONDITIONS Compare conditions within subjects, and draw the result.
%   [STATS, FIGUREHANDLE] = COMPARECONDITIONS(VALUES, CONDITIONNAMES, BANDNAMES, YLABEL)
%   runs a paired t-test for every pair of conditions in every frequency band. It then
%   draws grouped bars with each subject's data, standard errors, and a bracket over
%   each difference that survives correction for multiple tests.
%
%   VALUES is subject x condition x band. Missing recordings are NaN. A subject counts
%   in a comparison only when both conditions are present.
%
%   STATS is a struct array with one element per test: band, conditions, n, meanDiff,
%   t, df, p and pHolm.

alpha = 0.05;
[nSubjects, nConditions, nBands] = size(values);
if nConditions < 2 || numel(conditionNames) ~= nConditions || numel(bandNames) ~= nBands
    error('compareConditions:SizeMismatch', ...
        'VALUES must be subject x condition x band and match the names given.');
end

%% Paired t-tests
pairs  = nchoosek(1:nConditions, 2);
nPairs = size(pairs, 1);
stats  = struct('band', {}, 'conditions', {}, 'n', {}, 'meanDiff', {}, ...
                't', {}, 'df', {}, 'p', {}, 'pHolm', {});

for iBand = 1:nBands
    for iPair = 1:nPairs
        difference = values(:, pairs(iPair, 1), iBand) - values(:, pairs(iPair, 2), iBand);
        difference = difference(~isnan(difference));

        n  = numel(difference);
        df = n - 1;
        if n < 2
            t = NaN;
            p = NaN;
        else
            t = mean(difference) / (std(difference) / sqrt(n));
            % Two-sided p value from the t distribution, written with the incomplete
            % beta function so that the Statistics Toolbox is not needed.
            p = betainc(df / (df + t ^ 2), df / 2, 0.5);
        end
        stats(end + 1) = struct('band', iBand, 'conditions', pairs(iPair, :), ...
            'n', n, 'meanDiff', mean(difference), 't', t, 'df', df, ...
            'p', p, 'pHolm', NaN); %#ok<AGROW>
    end
end

%% Holm correction across every test in the figure
% Testing many pairs in many bands makes some small p values likely by chance alone.
% Holm's method controls that risk and is never weaker than Bonferroni's.
tested      = find(~isnan([stats.p]));
[sorted, order] = sort([stats(tested).p]);
nTests      = numel(sorted);
corrected   = min(1, sorted .* (nTests:-1:1));
for iTest = 2:nTests
    corrected(iTest) = max(corrected(iTest), corrected(iTest - 1));   % keep the order
end
for iTest = 1:nTests
    stats(tested(order(iTest))).pHolm = corrected(iTest);
end

%% Bars with standard errors
means  = nan(nBands, nConditions);
errors = nan(nBands, nConditions);
for iBand = 1:nBands
    for iCondition = 1:nConditions
        column = values(:, iCondition, iBand);
        column = column(~isnan(column));
        means(iBand, iCondition)  = mean(column);
        errors(iBand, iCondition) = std(column) / sqrt(numel(column));  % n present
    end
end

figureHandle = figure('Color', 'w', 'Visible', 'off');
hold on

% BAR does not report where it puts the bars in a group, and it draws a single group
% differently. Working out the centres here keeps points, error bars and brackets lined
% up with their bars in every case.
groupWidth = min(0.8, nConditions / (nConditions + 1.5));
barWidth   = groupWidth / nConditions;
centres    = bsxfun(@plus, (1:nBands)', ...
    ((1:nConditions) - (nConditions + 1) / 2) * barWidth);

colours    = 0.35 + 0.5 * repmat(linspace(0, 1, nConditions)', 1, 3);
barHandles = zeros(1, nConditions);
for iCondition = 1:nConditions
    barHandles(iCondition) = patch( ...
        bsxfun(@plus, centres(:, iCondition)', [-1; 1; 1; -1] * barWidth * 0.45), ...
        [zeros(2, nBands); repmat(means(:, iCondition)', 2, 1)], ...
        colours(iCondition, :), 'EdgeColor', 'none');
end

% One dot per subject, joined across conditions. The lines show whether the group
% difference is shared by most people or carried by a few.
for iBand = 1:nBands
    plot(centres(iBand, :), values(:, :, iBand)', '-', 'Color', [0.75 0.75 0.75]);
    plot(centres(iBand, :), values(:, :, iBand)', 'k.', 'MarkerSize', 8);
end
errorHandle = errorbar(centres(:), means(:), errors(:), 'r.');
set(errorHandle, 'LineWidth', 1.2);

%% Brackets over the differences that survive correction
% Brackets are stacked from the narrowest to the widest, starting just above the tallest
% point in the group. Wider brackets then pass over narrower ones.
finite   = values(~isnan(values));
step     = 0.07 * (max([finite(:); 0]) - min([finite(:); 0]));
topOfAll = max(finite);
for iBand = 1:nBands
    inBand = find([stats.band] == iBand & [stats.pHolm] < alpha);
    if isempty(inBand)
        continue
    end
    ends       = vertcat(stats(inBand).conditions);
    [~, order] = sort(ends(:, 2) - ends(:, 1));

    height = max(max(values(:, :, iBand)));
    for iTest = inBand(order)
        height = height + step;
        x = centres(iBand, stats(iTest).conditions);
        plot(x([1 1 2 2]), height - [0.25 0 0 0.25] * step, 'k-');
        text(mean(x), height, pLabel(stats(iTest).pHolm), 'FontSize', 8, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
    topOfAll = max(topOfAll, height);
end

lowest = min([finite(:); 0]);
ylim([lowest - 0.5 * step * (lowest < 0), topOfAll + 1.5 * step]);
xlim([0.5, nBands + 0.5]);
set(gca, 'XTick', 1:nBands, 'XTickLabel', bandNames);
ylabel(yLabel);
title(sprintf('Within-subject comparison (up to %d subjects)', nSubjects));
legend(barHandles, conditionNames, 'Location', 'southoutside', 'Orientation', 'horizontal');
hold off
end

function label = pLabel(p)
% "p = 0.000" is never true, so very small values are given as a limit.
if p < 0.001
    label = 'p < 0.001';
else
    label = sprintf('p = %.3f', p);
end
end
