function plotResults(cfg)
%PLOTRESULTS Plot C errors for the dimension and perturbation experiments.

if nargin < 1
    cfg = defaultConfig();
end
validateConfig(cfg);
if ~isfile(cfg.files.results) || ~isfile(cfg.files.cases)
    error('PlotResults:MissingFiles', 'Both cases.csv and results.csv must exist.');
end

cases = readtable(cfg.files.cases, 'TextType', 'string');
results = readtable(cfg.files.results, 'TextType', 'string');
required = {'case_id','n','absolute_error','relative_error'};
for k = 1:numel(required)
    if ~ismember(required{k}, results.Properties.VariableNames)
        error('PlotResults:MissingColumn', 'results.csv is missing column %s.', required{k});
    end
end

% Attach experiment metadata to C output by the stable case_id.
[found, location] = ismember(results.case_id, cases.case_id);
if ~all(found)
    error('PlotResults:UnknownCase', 'results.csv contains case_id values absent from cases.csv.');
end
results.experiment = extractBefore(results.case_id, '_');
results.spectrum_type = cases.spectrum_type(location);
results.matrix_type = cases.matrix_type(location);
results.perturbation = cases.perturbation(location);

plotDimensionStudy(results);
plotPerturbationStudy(results);
printSummary(results);
end

function plotDimensionStudy(results)
subset = results(results.experiment == "dimension", :);
if isempty(subset)
    warning('PlotResults:NoDimensionData', 'No dimension-study rows found.');
    return;
end

figure('Name', 'Influence of matrix dimension', 'Color', 'w');
tiledlayout(1,2);

nexttile;
hold on;
plotByCombination(subset, 'absolute_error');
xlabel('Matrix dimension n');
ylabel('Absolute coefficient error');
title('Absolute error vs dimension');
grid on;

nexttile;
hold on;
plotByCombination(subset, 'relative_error');
xlabel('Matrix dimension n');
ylabel('Relative coefficient error');
title('Relative error vs dimension');
grid on;
legend('Location','best');
end

function plotByCombination(data, valueName)
keys = unique(data(:, {'matrix_type','spectrum_type'}), 'rows');
for k = 1:height(keys)
    mask = data.matrix_type == keys.matrix_type(k) & ...
        data.spectrum_type == keys.spectrum_type(k);
    d = sortrows(data(mask,:), 'n');
    label = sprintf('%s / %s', char(keys.matrix_type(k)), char(keys.spectrum_type(k)));
    plot(d.n, d.(valueName), '-o', 'DisplayName', label, 'LineWidth', 1.2);
end
end

function plotPerturbationStudy(results)
subset = results(results.experiment == "perturbation", :);
if isempty(subset)
    warning('PlotResults:NoPerturbationData', 'No perturbation-study rows found.');
    return;
end

figure('Name', 'Influence of perturbation', 'Color', 'w');
tiledlayout(1,2);

nexttile;
hold on;
plotPerturbationByCombination(subset, 'absolute_error');
xlabel('Relative perturbation');
ylabel('Absolute coefficient error');
title('Absolute error vs perturbation');
grid on;

nexttile;
hold on;
plotPerturbationByCombination(subset, 'relative_error');
xlabel('Relative perturbation');
ylabel('Relative coefficient error');
title('Relative error vs perturbation');
grid on;
legend('Location','best');
end

function plotPerturbationByCombination(data, valueName)
keys = unique(data(:, {'matrix_type','spectrum_type'}), 'rows');
for k = 1:height(keys)
    mask = data.matrix_type == keys.matrix_type(k) & ...
        data.spectrum_type == keys.spectrum_type(k);
    d = sortrows(data(mask,:), 'perturbation');
    label = sprintf('%s / %s', char(keys.matrix_type(k)), char(keys.spectrum_type(k)));
    plot(100*d.perturbation, d.(valueName), '-o', ...
        'DisplayName', label, 'LineWidth', 1.2);
end
xlabel('Perturbation, %');
end

function printSummary(results)
fprintf('\nC experiment results:\n');
summary = results(:, {'case_id','n','absolute_error','relative_error'});
disp(summary);
end
