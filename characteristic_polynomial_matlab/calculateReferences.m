function calculateReferences(cfg)
%CALCULATEREFERENCES Recalculate references for matrices perturbed by the C program.
%
% C must write Data/Intermediate/matrices_for_reference.csv with columns:
% case_id,row,col,value. Every affected matrix must contain all n*n entries,
% including zeros. Unperturbed cases retain their eigenvalue-based reference.

if nargin < 1
    cfg = defaultConfig();
end
validateConfig(cfg);

if ~isfile(cfg.files.cases) || ~isfile(cfg.files.referenceInitial)
    error('References:MissingInputs', 'Run generateTests(cfg) before calculateReferences(cfg).');
end

cases = readtable(cfg.files.cases, 'TextType', 'string');
references = readtable(cfg.files.referenceInitial, 'TextType', 'string');
perturbedCases = cases(cases.perturbation > 0, :);

if ~isempty(perturbedCases)
    if ~isfile(cfg.files.matricesForReference)
        error('References:MissingMatrixDump', ...
            'C has not created matrices_for_reference.csv. Run C in preparation mode first.');
    end
    matrixDump = readtable(cfg.files.matricesForReference, 'TextType', 'string');
    requiredColumns = {'case_id','row','col','value'};
    assertColumns(matrixDump, requiredColumns, cfg.files.matricesForReference);
else
    matrixDump = table(strings(0,1), zeros(0,1), zeros(0,1), zeros(0,1), ...
        'VariableNames', {'case_id','row','col','value'});
end

for k = 1:height(perturbedCases)
    c = perturbedCases(k,:);
    id = c.case_id;
    n = c.n;
    rows = matrixDump(matrixDump.case_id == id, :);

    if height(rows) ~= n*n
        error('References:IncompleteMatrix', ...
            'Case %s: expected %d matrix entries, found %d.', id, n*n, height(rows));
    end
    if any(~isfinite(rows.value)) || any(rows.row < 1 | rows.row > n | ...
            rows.col < 1 | rows.col > n) || ...
            any(rows.row ~= floor(rows.row)) || any(rows.col ~= floor(rows.col))
        error('References:InvalidMatrixData', 'Case %s contains invalid matrix entries.', id);
    end
    linearIndices = sub2ind([n,n], rows.row, rows.col);
    if numel(unique(linearIndices)) ~= n*n
        error('References:DuplicateMatrixEntries', 'Case %s has duplicate matrix positions.', id);
    end

    A = zeros(n,n);
    A(linearIndices) = rows.value;
    validateTridiagonal(A, id, cfg.structureTolerance);
    validateMatrixType(A, c.matrix_type, id, cfg.structureTolerance);

    % The perturbed matrix generally has a different spectrum.
    % Its own eigenvalues must therefore define its reference polynomial.
    lambda = eig(A);
    coeff = poly(lambda);
    scale = max(1, max(abs(coeff)));
    if max(abs(imag(coeff))) > cfg.realTolerance * scale
        error('References:ComplexCoefficients', ...
            'Case %s produced significantly complex polynomial coefficients.', id);
    end
    coeff = real(coeff);
    coeffAscending = fliplr(coeff);

    references(references.case_id == id, :) = [];
    newRows = table(repmat(id, n+1, 1), (0:n)', coeffAscending(:), ...
        'VariableNames', references.Properties.VariableNames);
    references = [references; newRows];
end

% Stable order makes the CSV easy to inspect and parse from C.
references = sortrows(references, {'case_id','coefficient_index'});
writetable(references, cfg.files.reference);
fprintf('Reference coefficients updated for %d perturbed cases.\n', height(perturbedCases));
end

function validateTridiagonal(A, id, tolerance)
mask = abs((1:size(A,1))' - (1:size(A,2))) > 1;
scale = max(1, norm(A, 'fro'));
if any(abs(A(mask)) > tolerance * scale)
    error('References:NotTridiagonal', 'Case %s is not tridiagonal.', id);
end
end

function validateMatrixType(A, matrixType, id, tolerance)
scale = max(1, norm(A, 'fro'));
isSymmetric = norm(A-A.', 'fro') <= tolerance * scale;
if matrixType == "symmetric" && ~isSymmetric
    error('References:ExpectedSymmetric', 'Case %s is marked symmetric but is not symmetric.', id);
elseif matrixType == "nonsymmetric" && isSymmetric
    error('References:ExpectedNonsymmetric', ...
        'Case %s is marked nonsymmetric but the matrix is symmetric.', id);
end
end

function assertColumns(t, names, filename)
for k = 1:numel(names)
    if ~ismember(names{k}, t.Properties.VariableNames)
        error('References:MissingColumn', 'File %s is missing column %s.', filename, names{k});
    end
end
end
