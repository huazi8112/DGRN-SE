% reproduce_ppcor_k1.m
% 复现 ppcor-confidence_weights-hESC-k1.xlsx
% 关键：在全部 910 个基因上计算 partialcorr，再提取 k1 的 34×34 子矩阵。

clear; clc;

script_dir = fileparts(mfilename('fullpath'));
repo_root = fileparts(fileparts(fileparts(fileparts(script_dir))));

prewavelet_file = fullfile(repo_root, ...
    '4.Identify sensitive genes and gene combinations', ...
    '4.1.Initial network entropy index calculation', 'prewavelet-k1-hESC.mat');
expr_file = fullfile(repo_root, '0.Data_pipeline', '500_ChIP-seq_hESC-ExpressionData.csv');
ref_xlsx = fullfile(script_dir, 'ppcor-confidence_weights-hESC-k1.xlsx');
out_xlsx = fullfile(script_dir, 'ppcor-confidence_weights-hESC-k1_repro.xlsx');

S = load(prewavelet_file, 'name');
genes_k1 = cellfun(@char, cellstr(S.name), 'UniformOutput', false);

T = readtable(expr_file);
all_genes = cellstr(string(T{:, 1}));
X_all = double(T{:, 2:width(T)});

[~, loc] = intersect(genes_k1, all_genes, 'stable');
fprintf('Matched k1 genes: %d / %d\n', numel(loc), numel(genes_k1));
fprintf('Full expression: %d genes x %d samples\n', size(X_all, 1), size(X_all, 2));

fprintf('Computing partialcorr on all genes (may take several minutes)...\n');
R = partialcorr(X_all');
W_full = abs(R);
W_full = symmetrize(W_full);
W_repro = W_full(loc, loc);

W_ref = readmatrix(ref_xlsx);
max_diff = max(abs(W_repro(:) - W_ref(:)));
mean_diff = mean(abs(W_repro(:) - W_ref(:)));

fprintf('\n=== Comparison vs reference xlsx ===\n');
fprintf('max_diff  = %.6e\n', max_diff);
fprintf('mean_diff = %.6e\n', mean_diff);

writematrix(W_repro, out_xlsx);
fprintf('Saved: %s\n', out_xlsx);

if max_diff < 1e-10
    fprintf('Exact match.\n');
else
    fprintf('Not an exact match.\n');
end

function S = symmetrize(R)
    S = (R + R') / 2;
    S(1:size(S, 1) + 1:end) = 0;
end
