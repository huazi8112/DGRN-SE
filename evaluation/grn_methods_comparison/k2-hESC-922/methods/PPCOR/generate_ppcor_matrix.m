function W = generate_ppcor_matrix(varargin)
%GENERATE_PPCOR_MATRIX Build the PPCOR confidence matrix read by evaluate_grn_performance.m.
%
%   Reproduces ppcor-adjacency_matrix-<dataset>-k<K>.xlsx: an n-by-n sheet of
%   |partial correlation| values with no header and a zero diagonal, whose
%   rows and columns follow the gene order of `name` in
%   prewavelet-k<K>-<dataset>.mat.
%
%   W = generate_ppcor_matrix('K', 5)
%       Computes the partial correlations in MATLAB from Rec_time.
%
%   W = generate_ppcor_matrix('K', 5, 'EdgeList', 'outFile.txt')
%       Maps an existing ppcor edge list (Gene1 / Gene2 / corVal, as written
%       by run_ppcor.R) onto that same gene order instead.
%
%   W = generate_ppcor_matrix('K', 5, 'ExportExpressionCsv', 'expr-k5.csv')
%       Also writes the expression matrix in the CSV layout run_ppcor.R expects.
%
%   W = generate_ppcor_matrix('K', 5, 'ExpressionSource', 'raw')
%       Uses raw scRNA-seq counts from ExpressionCsv (92 genes x 758 cells).
%       This is the recommended reproducible PPCOR baseline.
%
%   Name-value pairs:
%       'K'                   cluster index in the file names        (default 5)
%       'Dataset'             dataset tag in the file names          (default 'hESC')
%       'MatFile'             prewavelet mat to read                 (default derived from K)
%       'ExpressionSource'    'Rec_time' or 'raw'                    (default 'Rec_time')
%       'ExpressionCsv'       raw expression CSV when Source='raw'   (auto-detected)
%       'EdgeList'            ppcor edge list; '' computes in MATLAB (default '')
%       'Shrinkage'           ridge lambda in [0,1) mixed into the
%                             correlation matrix before inversion    (default 0)
%       'Output'              xlsx to write, '' to skip              (default derived from K)
%       'ExportExpressionCsv' CSV for run_ppcor.R, '' to skip        (default '')
%
%   The expression matrix of one wavelet-smoothed cluster is rank deficient
%   (~92 genes over 500 smoothed points, cond(C) ~ 1e18), so the unregularised
%   inverse is dominated by round-off: inputs differing beyond ~8 significant
%   digits, or a different inversion routine, yield an unrelated matrix. The
%   function reports rcond; pass 'Shrinkage' > 0 for a stable variant.

p = inputParser;
addParameter(p, 'K', 5, @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'Dataset', 'hESC', @(x) ischar(x) || isstring(x));
addParameter(p, 'MatFile', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'ExpressionSource', 'Rec_time', @(x) ismember(lower(char(x)), {'rec_time', 'raw'}));
addParameter(p, 'ExpressionCsv', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'EdgeList', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'Shrinkage', 0, @(x) isnumeric(x) && isscalar(x) && x >= 0 && x < 1);
addParameter(p, 'Output', '<default>', @(x) ischar(x) || isstring(x));
addParameter(p, 'ExportExpressionCsv', '', @(x) ischar(x) || isstring(x));
parse(p, varargin{:});
opt = p.Results;

K = opt.K;
dataset = char(opt.Dataset);
here = fileparts(mfilename('fullpath'));

matFile = char(opt.MatFile);
if isempty(matFile)
    matFile = fullfile(here, '..', '..', 'datasets', sprintf('prewavelet-k%d-%s.mat', K, dataset));
end
if ~exist(matFile, 'file')
    error('generate_ppcor_matrix:MissingMat', 'Prewavelet file not found: %s', matFile);
end

outFile = char(opt.Output);
if strcmp(outFile, '<default>')
    if strcmpi(char(opt.ExpressionSource), 'raw')
        outFile = fullfile(here, sprintf('ppcor-adjacency_matrix-%s-k%d-reproducible.xlsx', dataset, K));
    else
        outFile = fullfile(here, sprintf('ppcor-adjacency_matrix-%s-k%d-recomputed.xlsx', dataset, K));
    end
end

S = load(matFile, 'name');
gene_names = S.name;
if ~iscell(gene_names)
    gene_names = cellstr(gene_names);
end
gene_names = cellfun(@(g) strtrim(char(g)), gene_names(:), 'UniformOutput', false);
n = numel(gene_names);
fprintf('Genes: %d (from %s)\n', n, matFile);

edgeList = char(opt.EdgeList);
if isempty(edgeList)
    expr = load_expression_matrix(opt, matFile, gene_names, here);
    if ~isempty(char(opt.ExportExpressionCsv))
        export_expression_csv(char(opt.ExportExpressionCsv), expr, gene_names);
    end
    W = partial_correlation(expr, n, opt.Shrinkage);
else
    W = matrix_from_edge_list(edgeList, gene_names);
end
W(1:n+1:end) = 0;

report_matrix(W);
compare_with_reference(W, fullfile(here, sprintf('ppcor-adjacency_matrix-%s-k%d.xlsx', dataset, K)));

if ~isempty(outFile)
    if exist(outFile, 'file')
        delete(outFile);
    end
    writematrix(W, outFile);
    fprintf('Wrote %s\n', outFile);
    fprintf(['Rename it to ppcor-adjacency_matrix-%s-k%d.xlsx for ' ...
             'evaluate_grn_performance.m (METHOD_TYPE = ''PPCOR'').\n'], dataset, K);
end
end

% -------------------------------------------------------------------------
function X = load_expression_matrix(opt, matFile, gene_names, here)
source = lower(char(opt.ExpressionSource));
switch source
    case 'rec_time'
        S = load(matFile, 'Rec_time');
        X = S.Rec_time;
        fprintf('Expression source: Rec_time from %s\n', matFile);
    case 'raw'
        csvFile = char(opt.ExpressionCsv);
        if isempty(csvFile)
            repoRoot = fullfile(here, '..', '..', '..', '..', '..');
            candidates = {
                fullfile(repoRoot, '0.Data_pipeline', '500_ChIP-seq_hESC-ExpressionData.csv')
                fullfile(repoRoot, '1.Data preprocessing', '500_ChIP-seq_hESC-ExpressionData.csv')
                fullfile(here, '..', '..', 'datasets', '500_ChIP-seq_hESC-ExpressionData.csv')
            };
            csvFile = pick_first_existing(candidates);
        end
        if ~exist(csvFile, 'file')
            error('generate_ppcor_matrix:MissingCsv', 'Raw expression CSV not found.');
        end
        T = readtable(csvFile, 'ReadVariableNames', true);
        rowNames = string(T{:, 1});
        T = T(:, 2:end);
        exprTable = array2table(T{:, :}, 'RowNames', cellstr(rowNames), ...
            'VariableNames', T.Properties.VariableNames);
        [found, loc] = ismember(gene_names, exprTable.Properties.RowNames);
        if ~all(found)
            missing = gene_names(~found);
            error('generate_ppcor_matrix:GeneMismatch', ...
                '%d genes missing from %s (e.g. %s).', nnz(~found), csvFile, missing{1});
        end
        X = table2array(exprTable(loc, :));
        fprintf('Expression source: raw CSV %s (%d genes x %d cells)\n', ...
            csvFile, size(X, 1), size(X, 2));
    otherwise
        error('generate_ppcor_matrix:BadSource', 'Unknown ExpressionSource: %s', source);
end
end

% -------------------------------------------------------------------------
function pathOut = pick_first_existing(candidates)
pathOut = '';
for i = 1:numel(candidates)
    if exist(candidates{i}, 'file')
        pathOut = candidates{i};
        return;
    end
end
end

% -------------------------------------------------------------------------
function W = partial_correlation(X, n, lambda)
% |partial correlation| of every gene pair, conditioned on all other genes.
if size(X, 1) ~= n
    error('generate_ppcor_matrix:SizeMismatch', ...
        'Expression matrix has %d rows but %d gene names were loaded.', size(X, 1), n);
end
fprintf('Computing partial correlations from a %d x %d expression matrix\n', size(X, 1), size(X, 2));

C = corrcoef(X');
if lambda > 0
    C = (1 - lambda) * C + lambda * eye(n);
    fprintf('Applied ridge shrinkage lambda = %.3g\n', lambda);
end

rc = rcond(C);
fprintf('rcond(correlation matrix) = %.3e\n', rc);
if rc < 1e-12
    warning('generate_ppcor_matrix:IllConditioned', ...
        ['The correlation matrix is numerically singular (rcond = %.1e). The ' ...
         'partial correlations below are dominated by round-off and will not ' ...
         'reproduce across machines. Use ''Shrinkage'' > 0 for a stable variant.'], rc);
end

P = pinv(C);
d = sqrt(abs(diag(P)));
W = abs(-P ./ (d * d'));
end

% -------------------------------------------------------------------------
function W = matrix_from_edge_list(edgeFile, gene_names)
% Map a Gene1 / Gene2 / corVal edge list onto the prewavelet gene order.
if ~exist(edgeFile, 'file')
    error('generate_ppcor_matrix:MissingEdgeList', 'Edge list not found: %s', edgeFile);
end
fprintf('Reading edge list %s\n', edgeFile);

opts = detectImportOptions(edgeFile, 'FileType', 'text', 'Delimiter', {'\t', ','});
T = readtable(edgeFile, opts);
if width(T) < 3
    error('generate_ppcor_matrix:BadEdgeList', ...
        'Expected at least three columns (Gene1, Gene2, corVal) in %s.', edgeFile);
end

src = string(T{:, 1});
dst = string(T{:, 2});
val = abs(T{:, 3});

n = numel(gene_names);
W = zeros(n);
index = containers.Map(lower(gene_names), num2cell(1:n));
unmatched = 0;
selfLoops = 0;
for i = 1:numel(src)
    a = lower(strtrim(char(src(i))));
    b = lower(strtrim(char(dst(i))));
    if ~isKey(index, a) || ~isKey(index, b)
        unmatched = unmatched + 1;
        continue;
    end
    ia = index(a);
    ib = index(b);
    if ia == ib
        selfLoops = selfLoops + 1;
        continue;
    end
    if ~isnan(val(i))
        W(ia, ib) = val(i);
    end
end
fprintf('Mapped %d rows (%d unmatched, %d self loops skipped)\n', ...
    numel(src), unmatched, selfLoops);
% No symmetrisation: ppcor emits both directions, and the committed matrix
% keeps the two triangles as they came out of the inversion.
end

% -------------------------------------------------------------------------
function export_expression_csv(csvFile, X, gene_names)
T = array2table(X, 'RowNames', gene_names, ...
    'VariableNames', arrayfun(@(i) sprintf('C%d', i), 1:size(X, 2), 'UniformOutput', false));
writetable(T, csvFile, 'WriteRowNames', true);
fprintf('Wrote expression CSV for run_ppcor.R: %s\n', csvFile);
end

% -------------------------------------------------------------------------
function report_matrix(W)
n = size(W, 1);
off = W(~eye(n));
fprintf('--- matrix summary ---\n');
fprintf('size            : %d x %d\n', n, n);
fprintf('non-zero off-diag: %d of %d\n', nnz(off), numel(off));
fprintf('range           : [%.6g, %.6g]\n', min(off), max(off));
fprintf('median          : %.6g\n', median(off));
fprintf('max asymmetry   : %.3e\n', max(max(abs(W - W'))));
end

% -------------------------------------------------------------------------
function compare_with_reference(W, referenceFile)
if ~exist(referenceFile, 'file')
    return;
end
R = readmatrix(referenceFile);
if ~isequal(size(R), size(W))
    fprintf('Reference %s has size %d x %d, skipping comparison.\n', ...
        referenceFile, size(R, 1), size(R, 2));
    return;
end
mask = ~eye(size(W, 1));
fprintf('--- comparison with %s ---\n', referenceFile);
fprintf('max abs difference : %.6g\n', max(abs(W(mask) - R(mask))));
fprintf('Pearson r          : %.4f\n', corr_scalar(W(mask), R(mask)));
end

% -------------------------------------------------------------------------
function r = corr_scalar(a, b)
a = a(:) - mean(a(:));
b = b(:) - mean(b(:));
r = (a' * b) / (norm(a) * norm(b));
end
