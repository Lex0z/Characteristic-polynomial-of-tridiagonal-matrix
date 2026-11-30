function validateConfig(cfg)
%VALIDATECONFIG Check experiment parameters before generating or processing data.

required = {'projectRoot','inputDir','intermediateDir','outputDir', ...
    'dimensionRange','fixedDimension','perturbationLevels','eigenvalueRange', ...
    'clusterCenter','clusterHalfWidth','baseSeed','structureTolerance', ...
    'realTolerance','files'};
for k = 1:numel(required)
    if ~isfield(cfg, required{k})
        error('Config:MissingField', 'Missing configuration field: %s', required{k});
    end
end

if isempty(cfg.dimensionRange) || any(cfg.dimensionRange < 2) || ...
        any(cfg.dimensionRange ~= floor(cfg.dimensionRange))
    error('Config:DimensionRange', 'dimensionRange must contain integer dimensions >= 2.');
end
if cfg.fixedDimension < 2 || cfg.fixedDimension ~= floor(cfg.fixedDimension)
    error('Config:FixedDimension', 'fixedDimension must be an integer >= 2.');
end
if isempty(cfg.perturbationLevels) || any(cfg.perturbationLevels < 0) || ...
        any(cfg.perturbationLevels > 1)
    error('Config:Perturbations', 'Perturbation levels must be fractions in [0, 1].');
end
if numel(cfg.eigenvalueRange) ~= 2 || cfg.eigenvalueRange(1) >= cfg.eigenvalueRange(2)
    error('Config:EigenvalueRange', 'eigenvalueRange must be [minimum, maximum].');
end
if cfg.clusterHalfWidth <= 0
    error('Config:ClusterWidth', 'clusterHalfWidth must be positive.');
end
end
