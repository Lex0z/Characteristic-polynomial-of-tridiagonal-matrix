clc;
close all;
clearvars;

% Путь к Data определяется относительно расположения этого скрипта.
scriptDir = fileparts(mfilename('fullpath'));
dataDir = fullfile(scriptDir, '..', 'Data');

methodsData = readExperiment(fullfile(dataDir, 'methods.csv'));
dimensionData = readExperiment(fullfile(dataDir, 'dimension.csv'));
perturbationData = readExperiment(fullfile(dataDir, 'perturbation.csv'));

%% Эксперимент 1. Влияние характеристик матрицы
% Все повторы одного типа теста объединяются; на графиках показано среднее.
if ~isempty(methodsData)
    methodsSummary = summarizeBy(methodsData, 'test');

    disp('Эксперимент 1. Средние значения по типам тестов:');
    disp(methodsSummary);

    methodLabels = string(methodsSummary.parameter);
    methodLabels(methodLabels == "symmetric_clustered") = "Симметричная, близкие";
    methodLabels(methodLabels == "nonsymmetric_separated") = "Несимметричная, разделённые";
    methodLabels(methodLabels == "nonsymmetric_clustered") = "Несимметричная, близкие";
    methodLabels(methodLabels == "symmetric_separated") = "Симметричная, разделённые";

    figure('Name', 'Эксперимент 1. Характеристики матрицы', 'Color', 'w');

    ax = subplot(1, 3, 1);
    plotMethodMetric(ax, methodLabels, ...
        methodsSummary.meanRelError, ...
        'Средняя относительная ошибка', ...
        'Относительная ошибка', true);

    ax = subplot(1, 3, 2);
    plotMethodMetric(ax, methodLabels, ...
        methodsSummary.meanAbsError, ...
        'Средняя абсолютная ошибка', ...
        'Абсолютная ошибка', true);

    ax = subplot(1, 3, 3);
    plotMethodMetric(ax, methodLabels, ...
        methodsSummary.meanTimeMs, ...
        'Среднее время вычисления', ...
        'Время, мс', false);
end

%% Эксперимент 2. Влияние размерности матрицы
% Группировка выполняется по n, номер повтора в неё не входит.
if ~isempty(dimensionData)
    dimensionSummary = summarizeBy(dimensionData, 'n');

    disp('Эксперимент 2. Средние значения по размерностям:');
    disp(dimensionSummary);

    figure('Name', 'Эксперимент 2. Влияние размерности', 'Color', 'w');

    % ax = subplot(1, 3, 1);
    % plotParameterMetric(ax, dimensionSummary.parameter, ...
    %     dimensionSummary.meanRelError, ...
    %     'Размерность матрицы, n', ...
    %     'Относительная ошибка', ...
    %     'Средняя относительная ошибка', true);
    % 
    % ax = subplot(1, 3, 2);
    % plotParameterMetric(ax, dimensionSummary.parameter, ...
    %     dimensionSummary.meanAbsError, ...
    %     'Размерность матрицы, n', ...
    %     'Абсолютная ошибка', ...
    %     'Средняя абсолютная ошибка', true);
    % 
    % ax = subplot(1, 3, 3);
    % plotParameterMetric(ax, dimensionSummary.parameter, ...
    %     dimensionSummary.meanTimeMs, ...
    %     'Размерность матрицы, n', ...
    %     'Время, мс', ...
    %     'Среднее время вычисления', false);

    ax = subplot(1, 2, 1);

    plotErrorsSameAxis(ax, dimensionSummary.parameter, ...
        dimensionSummary.meanAbsError, ...
        dimensionSummary.meanRelError, ...
        'Размерность матрицы, n', ...
        'Зависимость ошибок от размерности');

    ax = subplot(1, 2, 2);
    plotParameterMetric(ax, dimensionSummary.parameter, ...
        dimensionSummary.meanTimeMs, ...
        'Размерность матрицы, n', ...
        'Время, мс', ...
        'Среднее время вычисления', false);
end

%% Эксперимент 3. Влияние возмущения
% Все повторы для одного значения perturbation усредняются.
if ~isempty(perturbationData)
    perturbationSummary = summarizeBy(perturbationData, 'perturbation');

    disp('Эксперимент 3. Средние значения по уровням возмущения:');
    disp(perturbationSummary);

    % figure('Name', 'Эксперимент 3. Влияние возмущения', 'Color', 'w');
    % 
    % ax = subplot(1, 3, 1);
    % plotParameterMetric(ax, perturbationSummary.parameter, ...
    %     perturbationSummary.meanRelError, ...
    %     'Возмущение, %', ...
    %     'Относительная ошибка', ...
    %     'Средняя относительная ошибка', true);
    % 
    % ax = subplot(1, 3, 2);
    % plotParameterMetric(ax, perturbationSummary.parameter, ...
    %     perturbationSummary.meanAbsError, ...
    %     'Возмущение, %', ...
    %     'Абсолютная ошибка', ...
    %     'Средняя абсолютная ошибка', true);
    % 
    % ax = subplot(1, 3, 3);
    % plotParameterMetric(ax, perturbationSummary.parameter, ...
    %     perturbationSummary.meanTimeMs, ...
    %     'Возмущение, %', ...
    %     'Время, мс', ...
    %     'Среднее время вычисления', false);

    figure('Name', 'Эксперимент 3. Влияние возмущения', 'Color', 'w');

    ax = subplot(1, 2, 1);
    
    plotErrorsSameAxis(ax, perturbationSummary.parameter, ...
        perturbationSummary.meanAbsError, ...
        perturbationSummary.meanRelError, ...
        'Возмущение, %', ...
        'Зависимость ошибок от возмущения');
    
    ax = subplot(1, 2, 2);
    
    plotParameterMetric(ax, perturbationSummary.parameter, ...
        perturbationSummary.meanTimeMs, ...
        'Возмущение, %', ...
        'Время, мс', ...
        'Среднее время вычисления', false);
end

%% Локальные функции
function data = readExperiment(filePath)
    if ~isfile(filePath)
        warning('Файл не найден: %s', filePath);
        data = table();
        return;
    end

    data = readtable(filePath);

    if height(data) == 0
        warning('Файл не содержит результатов: %s', filePath);
        return;
    end

    required = {'test', 'n', 'perturbation', 'repeat', ...
                'abs_error', 'rel_error', 'time_ms'};
    missingColumns = setdiff(required, data.Properties.VariableNames);
    if ~isempty(missingColumns)
        error('В файле %s отсутствуют столбцы: %s', ...
            filePath, strjoin(missingColumns, ', '));
    end

    % Не учитываем строки с некорректными числовыми результатами.
    validRows = isfinite(data.abs_error) & ...
                isfinite(data.rel_error) & ...
                isfinite(data.time_ms);
    data = data(validRows, :);

    if height(data) == 0
        warning('В файле нет корректных результатов: %s', filePath);
    end
end

function summary = summarizeBy(data, groupingVariable)
    groupValues = data.(groupingVariable);

    % В readtable текстовый столбец может быть представлен как cell array.
    if iscell(groupValues) || ischar(groupValues)
        groupValues = string(groupValues);
    end

    if isnumeric(groupValues)
        validGroups = isfinite(groupValues);
    else
        groupValues = string(groupValues);
        validGroups = ~ismissing(groupValues) & strlength(groupValues) > 0;
    end

    data = data(validGroups, :);
    groupValues = groupValues(validGroups);

    [groupIndex, parameter] = findgroups(groupValues);

    meanAbsError = splitapply(@mean, data.abs_error, groupIndex);
    meanRelError = splitapply(@mean, data.rel_error, groupIndex);
    meanTimeMs = splitapply(@mean, data.time_ms, groupIndex);
    sampleCount = splitapply(@numel, data.abs_error, groupIndex);

    summary = table(parameter, meanAbsError, meanRelError, ...
        meanTimeMs, sampleCount, ...
        'VariableNames', {'parameter', 'meanAbsError', ...
                          'meanRelError', 'meanTimeMs', 'sampleCount'});
end

function plotMethodMetric(ax, labels, values, plotTitle, yLabelText, useLogScale)
    values = values(:);
    x = 1:numel(values);

    bar(ax, x, values, 0.65);
    set(ax, 'XTick', x, 'XTickLabel', cellstr(string(labels)));
    xtickangle(ax, 15);

    if useLogScale && all(values > 0)
        set(ax, 'YScale', 'log');
    elseif useLogScale && any(values <= 0)
        warning('На графике "%s" есть нулевые значения; оставлена линейная шкала.', plotTitle);
    end

    title(ax, plotTitle, "Position", [0,.1,0]);
    xlabel(ax, 'Тип теста');
    ylabel(ax, yLabelText);
    grid(ax, 'on');
    box(ax, 'on');
end

function plotParameterMetric(ax, x, y, xLabelText, yLabelText, plotTitle, useLogScale)
    x = x(:);
    y = y(:);

    plot(ax, x, y, 'o-', 'LineWidth', 1.4, 'MarkerSize', 6);

    if useLogScale && all(y > 0)
        set(ax, 'YScale', 'log');
    elseif useLogScale && any(y <= 0)
        warning('На графике "%s" есть нулевые значения; оставлена линейная шкала.', plotTitle);
        fprintf('На графике "%s" есть нулевые значения; оставлена линейная шкала.', plotTitle);
    end

    title(ax, plotTitle);
    xlabel(ax, xLabelText);
    ylabel(ax, yLabelText);
    grid(ax, 'on');
    box(ax, 'on');
end


function plotErrorsSameAxis(ax, x, absError, relError, xLabelText, plotTitle)
    hold(ax, 'on');

    plot(ax, x, absError, 'o-', ...
        'LineWidth', 1.5, 'MarkerSize', 6);

    plot(ax, x, relError, 's-', ...
        'LineWidth', 1.5, 'MarkerSize', 6);

    % Общая логарифмическая шкала для обеих ошибок
    allErrors = [absError(:); relError(:)];

    if all(allErrors > 0)
        set(ax, 'YScale', 'log');
    end

    xlabel(ax, xLabelText);
    ylabel(ax, 'Ошибка');
    title(ax, plotTitle);

    legend(ax, {'Абсолютная ошибка', 'Относительная ошибка'}, ...
        'Location', 'best');

    grid(ax, 'on');
    box(ax, 'on');
    hold(ax, 'off');
end