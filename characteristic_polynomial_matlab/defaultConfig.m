function cfg = defaultConfig()
%DEFAULTCONFIG Parameters and paths for characteristic-polynomial experiments.

cfg.projectRoot = fileparts(mfilename('fullpath'));
cfg.inputDir = fullfile(cfg.projectRoot, 'Data', 'Input');
cfg.intermediateDir = fullfile(cfg.projectRoot, 'Data', 'Intermediate');
cfg.outputDir = fullfile(cfg.projectRoot, 'Data', 'Output');

% Experiment design agreed with the instructor:
% 1) method check: two combinations, n = 10, no perturbation;
% 2) dimension study: n = 2:20, same two combinations, no perturbation;
% 3) perturbation study: n = 10, same two combinations, one run per level.
cfg.dimensionRange = 2:20;
cfg.fixedDimension = 10;
cfg.perturbationLevels = [0, 0.01, 0.02, 0.05, 0.10];

% Random spectra are generated inside this bounded interval.
cfg.eigenvalueRange = [-5, 5];
cfg.clusterCenter = 1.0;
cfg.clusterHalfWidth = 0.01;

% Randomness is reproducible. Each test receives its own seed.
cfg.baseSeed = 20261130;

% Numerical tolerances used while validating matrices and real coefficients.
cfg.structureTolerance = 1e-10;
cfg.realTolerance = 1e-8;

cfg.files.cases = fullfile(cfg.inputDir, 'cases.csv');
cfg.files.eigenvalues = fullfile(cfg.inputDir, 'eigenvalues.csv');
cfg.files.reference = fullfile(cfg.inputDir, 'reference_coefficients.csv');
cfg.files.referenceInitial = fullfile(cfg.inputDir, 'reference_coefficients_initial.csv');
cfg.files.matricesForReference = fullfile(cfg.intermediateDir, 'matrices_for_reference.csv');
cfg.files.results = fullfile(cfg.outputDir, 'results.csv');
end
