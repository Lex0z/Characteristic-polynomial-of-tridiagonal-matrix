function generateTests(cfg)
%GENERATETESTS Generate cases, random eigenvalues and initial reference coefficients.
%
% CSV contract:
% cases.csv: case_id,n,spectrum_type,matrix_type,perturbation,trial,seed,min_eigenvalue_gap
% eigenvalues.csv: case_id,eigenvalue_index,eigenvalue
% reference_coefficients*.csv: case_id,coefficient_index,coefficient
%
% Coefficients are stored in ascending powers: c0,c1,...,cn.

if nargin < 1
    cfg = defaultConfig();
end
validateConfig(cfg);
ensureDirectories(cfg);

% Exactly the two combinations requested:
% (1) symmetric + well-separated spectrum;
% (3) nonsymmetric + clustered (poorly separated) spectrum.
combinations = {
    'well_separated', 'symmetric';
    'clustered',      'nonsymmetric'
};

cases = emptyCasesTable();
eigenvalues = emptyEigenvaluesTable();
references = emptyReferenceTable();
caseCounter = 0;

% Experiment 1: basic method check, n = 10, one test per combination.
for j = 1:size(combinations, 1)
    caseCounter = caseCounter + 1;
    [cases, eigenvalues, references] = appendCase(cases, eigenvalues, references, ...
        'check', cfg.fixedDimension, combinations{j,1}, combinations{j,2}, ...
        0, caseCounter, cfg);
end

% Experiment 2: influence of dimension, n = 2,...,20.
% All other experimental parameters are held fixed (zero perturbation).
for n = cfg.dimensionRange
    for j = 1:size(combinations, 1)
        caseCounter = caseCounter + 1;
        [cases, eigenvalues, references] = appendCase(cases, eigenvalues, references, ...
            'dimension', n, combinations{j,1}, combinations{j,2}, ...
            0, caseCounter, cfg);
    end
end

% Experiment 3: influence of perturbation, fixed n = 10.
% One realization per perturbation level and combination; no repeated trials.
for p = cfg.perturbationLevels
    for j = 1:size(combinations, 1)
        caseCounter = caseCounter + 1;
        [cases, eigenvalues, references] = appendCase(cases, eigenvalues, references, ...
            'perturbation', cfg.fixedDimension, combinations{j,1}, combinations{j,2}, ...
            p, caseCounter, cfg);
    end
end

writetable(cases, cfg.files.cases);
writetable(eigenvalues, cfg.files.eigenvalues);
writetable(references, cfg.files.referenceInitial);
writetable(references, cfg.files.reference);

fprintf('Generated %d test cases.\n', height(cases));
fprintf('Cases:      %s\n', cfg.files.cases);
fprintf('Eigenvalues:%s\n', cfg.files.eigenvalues);
fprintf('References: %s\n', cfg.files.reference);
end

function [cases, eigenvaluesTable, referenceTable] = appendCase( ...
    cases, eigenvaluesTable, referenceTable, experiment, n, spectrumType, matrixType, p, index, cfg)

seed = cfg.baseSeed + index;
caseId = sprintf('%s_%s_%s_n%02d_p%03d', experiment, matrixType, spectrumType, n, round(100*p));
lambda = generateSpectrum(spectrumType, n, seed, cfg);

newCase = table(string(caseId), n, string(spectrumType), string(matrixType), ...
    p, 1, seed, minGap(lambda), ...
    'VariableNames', cases.Properties.VariableNames);
cases = [cases; newCase];

newEigenvalues = table(repmat(string(caseId), n, 1), (1:n)', lambda(:), ...
    'VariableNames', eigenvaluesTable.Properties.VariableNames);
eigenvaluesTable = [eigenvaluesTable; newEigenvalues];

% MATLAB poly() returns descending powers; C expects ascending powers.
coefficientsAscending = fliplr(poly(lambda));
newReferences = table(repmat(string(caseId), n+1, 1), (0:n)', coefficientsAscending(:), ...
    'VariableNames', referenceTable.Properties.VariableNames);
referenceTable = [referenceTable; newReferences];
end

function lambda = generateSpectrum(spectrumType, n, seed, cfg)
% Use an independent deterministic random stream for every case.
stream = RandStream('mt19937ar', 'Seed', seed);

switch spectrumType
    case 'well_separated'
        % Random values in the fixed interval, with a controlled minimum gap.
        % Jittered random anchors avoid the growing spectral range of lambda_i = const*i.
        lo = cfg.eigenvalueRange(1);
        hi = cfg.eigenvalueRange(2);
        margin = 0.25 * (hi - lo);
        anchors = linspace(lo + margin, hi - margin, n);
        if n > 1
            spacing = anchors(2) - anchors(1);
            jitter = 0.20 * spacing;
            lambda = anchors + (2*rand(stream, 1, n)-1) * jitter;
        else
            lambda = anchors;
        end
        lambda = sort(lambda(:));

    case 'clustered'
        % Distinct random eigenvalues in a narrow interval around clusterCenter.
        % This produces a poorly separated spectrum without repeated eigenvalues.
        lambda = cfg.clusterCenter + cfg.clusterHalfWidth * ...
            (2*rand(stream, n, 1)-1);
        lambda = sort(lambda(:));
        while any(diff(lambda) < 1e-10)
            lambda = cfg.clusterCenter + cfg.clusterHalfWidth * ...
                (2*rand(stream, n, 1)-1);
            lambda = sort(lambda(:));
        end

    otherwise
        error('GenerateTests:UnknownSpectrum', 'Unknown spectrum type: %s', spectrumType);
end
end

function gap = minGap(lambda)
if numel(lambda) < 2
    gap = NaN;
else
    gap = min(diff(sort(lambda(:))));
end
end

function t = emptyCasesTable()
t = table(strings(0,1), zeros(0,1), strings(0,1), strings(0,1), ...
    zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), ...
    'VariableNames', {'case_id','n','spectrum_type','matrix_type', ...
    'perturbation','trial','seed','min_eigenvalue_gap'});
end

function t = emptyEigenvaluesTable()
t = table(strings(0,1), zeros(0,1), zeros(0,1), ...
    'VariableNames', {'case_id','eigenvalue_index','eigenvalue'});
end

function t = emptyReferenceTable()
t = table(strings(0,1), zeros(0,1), zeros(0,1), ...
    'VariableNames', {'case_id','coefficient_index','coefficient'});
end

function ensureDirectories(cfg)
folders = {cfg.inputDir, cfg.intermediateDir, cfg.outputDir};
for k = 1:numel(folders)
    if ~exist(folders{k}, 'dir')
        mkdir(folders{k});
    end
end
end
