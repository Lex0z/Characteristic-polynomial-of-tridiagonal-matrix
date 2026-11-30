function main()
%MAIN Entry point for the MATLAB part of the project.
%
% First run: creates the experiment inputs.
% After C has produced results.csv: call plotResults(defaultConfig()).

cfg = defaultConfig();
validateConfig(cfg);

if ~isfile(cfg.files.cases) || ~isfile(cfg.files.eigenvalues) || ...
        ~isfile(cfg.files.reference)
    generateTests(cfg);
else
    fprintf('Input files already exist; they were not overwritten.\n');
    fprintf('To regenerate the experiment set explicitly, run:\n');
    fprintf('    generateTests(defaultConfig())\n');
end

if isfile(cfg.files.results)
    plotResults(cfg);
else
    fprintf('\nNext: run the C program in preparation mode.\n');
    fprintf('If C writes perturbed matrices, run calculateReferences(defaultConfig()).\n');
    fprintf('Then run C in calculation mode and call plotResults(defaultConfig()).\n');
end
end
