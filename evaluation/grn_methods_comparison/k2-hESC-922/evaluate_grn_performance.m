function [auroc, auprc, epr, aupr_ratio, auroc_ci, auprc_ci] = calculate_grn_performance(maprho_cell, gene_names, seed, use_fixed_seeds, cluster_tag, cell_line)
% CALCULATE_GRN_PERFORMANCE Calculate gene regulatory network performance metrics (3-fold cross-validation)
%   maprho_cell - cell of matrices or single matrix (if single matrix, will be replicated 3 times)
%   gene_names  - gene name cell array (n x 1)
%   seed        - optional random seed (integer) for reproducibility
%   use_fixed_seeds - optional whether to use fixed seeds for train/test generation (default true)
%   cluster_tag - cluster id in file names, e.g. 'k2', 'k3' (default 'k2')
%   cell_line   - cell line tag, e.g. 'hESC' or 'mESC' (default 'hESC')
%
% Returns: auroc, auprc, epr, aupr_ratio, auroc_ci, auprc_ci

% ---------------- Data generation control switch ----------------
% Set to true: Use fixed seeds for train/test set generation (recommended)
USE_FIXED_SEEDS = true;
if nargin < 4 || isempty(use_fixed_seeds)
    USE_FIXED_SEEDS = true;  % Default: use fixed seeds for data generation
else
    USE_FIXED_SEEDS = use_fixed_seeds;
end
if nargin < 5 || isempty(cluster_tag)
    cluster_tag = 'k2';
end
if nargin < 6 || isempty(cell_line)
    cell_line = 'hESC';
end

% ---------------- Seed processing ----------------
if nargin < 3 || isempty(seed)
    seed = randi([1,2^31-1]);
end
rng(seed);

% ---------------- Normalize maprho_cell input ----------------
if ~isempty(maprho_cell) && ~iscell(maprho_cell) && isnumeric(maprho_cell)
    tmp = maprho_cell;
    maprho_cell = {tmp, tmp, tmp};
end

if isempty(maprho_cell)
    error('maprho_cell not provided, cannot perform calculation.');
end

% Read validation relationships (CSV) to build ground truth
csv_dir = 'datasets';
if strcmp(cell_line, 'GM-318')
    csv_files = {'500_ChIP-seq_mHSC-GM-network.csv'};
else
    csv_files = {sprintf('500_ChIP-seq_%s-network.csv', cell_line)};
end

gene1_list_all = {};
gene2_list_all = {};
for i = 1:length(csv_files)
    csv_file = fullfile(csv_dir, csv_files{i});
    try
        T = readtable(csv_file);
        if all(ismember({'Gene1', 'Gene2'}, T.Properties.VariableNames))
            gene1_list_all = [gene1_list_all; T.Gene1];
            gene2_list_all = [gene2_list_all; T.Gene2];
        else
            T = readtable(csv_file, 'ReadVariableNames', false);
            gene1_list_all = [gene1_list_all; T.Var1];
            gene2_list_all = [gene2_list_all; T.Var2];
        end
    catch
        warning('Unable to read %s, skipped', csv_file);
    end
end
gene1_list_all = cellfun(@num2str, gene1_list_all, 'UniformOutput', false);
gene2_list_all = cellfun(@num2str, gene2_list_all, 'UniformOutput', false);
gene_names_str = cellfun(@num2str, gene_names, 'UniformOutput', false);

n_genes = numel(gene_names_str);
true_adjacency_mat = zeros(n_genes);
valid_pairs_idx = [];

fprintf('Building ground truth adjacency matrix...\n');
for t = 1:length(gene1_list_all)
    idx1 = find(strcmpi(gene_names_str, gene1_list_all{t}));
    if isempty(idx1), continue; end
    idx2 = find(strcmpi(gene_names_str, gene2_list_all{t}));
    if isempty(idx2), continue; end
    if idx1 == idx2, continue; end
    true_adjacency_mat(idx1, idx2) = 1;
    true_adjacency_mat(idx2, idx1) = 1;
    if idx1 < idx2
        valid_pairs_idx = [valid_pairs_idx; idx1, idx2];
    else
        valid_pairs_idx = [valid_pairs_idx; idx2, idx1];
    end
end
valid_pairs_idx = unique(valid_pairs_idx, 'rows');
true_adjacency_mat(1:n_genes+1:end) = 0; % Clear diagonal

% ---------------- Select negative samples: directly from all unlabeled pairs ----------------
[ii, jj] = find(triu(ones(n_genes),1));  % Get all unlabeled pairs
all_pairs = [ii, jj];
is_pos = ismember(all_pairs, valid_pairs_idx, 'rows');
neg_candidate_pairs = all_pairs(~is_pos, :);  % Select non-positive pairs as negative samples

% ---------------- Ensure negative candidate count matches positive total (overall balance) ----------------
n_pos_edges = size(valid_pairs_idx, 1);
if n_pos_edges > 0
    n_neg_candidates = size(neg_candidate_pairs, 1);
    if n_neg_candidates >= n_pos_edges
        idx_sel = randperm(n_neg_candidates, n_pos_edges);
        neg_candidate_pairs = neg_candidate_pairs(idx_sel, :);
    else
        warning('Negative candidate count (%d) less than positive count (%d), using sampling with replacement.', n_neg_candidates, n_pos_edges);
        idx_sel = randsample(n_neg_candidates, n_pos_edges, true);
        neg_candidate_pairs = neg_candidate_pairs(idx_sel, :);
    end
else
    % If no positive samples, keep neg_candidate_pairs (warning will follow)
    n_pos_edges = 0;
end

% 3-fold cross-validation (by edges)
rng_state = rng;

n_neg_edges = size(neg_candidate_pairs, 1);

if n_pos_edges == 0
    warning('No positive samples (valid_pairs_idx is empty). Please check ground truth data.');
end
if n_neg_edges == 0
    warning('No negative sample candidates (neg_candidate_pairs is empty). Please check ground truth data.');
end

pos_shuffle_idx = randperm(max(1,n_pos_edges));
neg_shuffle_idx = randperm(max(1,n_neg_edges));
n_folds = 3;
pos_fold_size = max(1, floor(n_pos_edges / n_folds));
neg_fold_size = max(1, floor(n_neg_edges / n_folds));

all_test_scores = [];
all_test_labels = [];
all_train_labels_mats = cell(n_folds,1);
all_test_pairs = cell(n_folds,1);

for fold = 1:n_folds
    pos_start_idx = (fold-1)*pos_fold_size + 1;
    pos_end_idx = min(fold*pos_fold_size, n_pos_edges);
    neg_start_idx = (fold-1)*neg_fold_size + 1;
    neg_end_idx = min(fold*neg_fold_size, n_neg_edges);
    
    if n_pos_edges > 0
        test_pos_idx = pos_shuffle_idx(pos_start_idx:pos_end_idx);
        test_pos_pairs = valid_pairs_idx(test_pos_idx, :);
    else
        test_pos_pairs = zeros(0,2);
        test_pos_idx = [];
    end
    if n_neg_edges > 0
        test_neg_idx = neg_shuffle_idx(neg_start_idx:neg_end_idx);
        test_neg_pairs = neg_candidate_pairs(test_neg_idx, :);
    else
        test_neg_pairs = zeros(0,2);
        test_neg_idx = [];
    end
    
    train_pos_idx = setdiff(1:n_pos_edges, test_pos_idx);
    train_pos_pairs = valid_pairs_idx(train_pos_idx, :);
    train_neg_idx = setdiff(1:n_neg_edges, test_neg_idx);
    train_neg_pairs = neg_candidate_pairs(train_neg_idx, :);
    
    % Internal rebalancing within training set (downsample the larger group)
    n_train_pos = size(train_pos_pairs,1);
    n_train_neg = size(train_neg_pairs,1);
    if n_train_pos > 0 && n_train_neg > 0
        if n_train_pos > n_train_neg
            sel = randperm(n_train_pos, n_train_neg);
            train_pos_pairs = train_pos_pairs(sel, :);
        elseif n_train_neg > n_train_pos
            sel = randperm(n_train_neg, n_train_pos);
            train_neg_pairs = train_neg_pairs(sel, :);
        end
    end
    
    % Build train_labels_mat
    train_labels_mat = zeros(n_genes);
    for k = 1:size(train_pos_pairs,1)
        a = train_pos_pairs(k,1); b = train_pos_pairs(k,2);
        train_labels_mat(a,b) = 1; train_labels_mat(b,a) = 1;
    end
    for k = 1:size(train_neg_pairs,1)
        a = train_neg_pairs(k,1); b = train_neg_pairs(k,2);
        train_labels_mat(a,b) = -1; train_labels_mat(b,a) = -1;
    end
    all_train_labels_mats{fold} = train_labels_mat;
    
    all_test_pairs{fold} = [test_pos_pairs; test_neg_pairs];
    
    % Prepare test vectors
    n_test_pos = size(test_pos_pairs,1);
    n_test_neg = size(test_neg_pairs,1);
    test_labels_vec = [ones(n_test_pos,1); zeros(n_test_neg,1)];
    
    if iscell(maprho_cell)
        temp_cell = maprho_cell{min(fold, numel(maprho_cell))};
        if iscell(temp_cell)
            % Handle double-nested cell structure
            maprho = temp_cell{fold};
        else
            maprho = temp_cell;
        end
    else
        maprho = maprho_cell;
    end
    maprho = double(maprho);
    
    test_scores_vec = zeros(length(test_labels_vec),1);
    for k = 1:n_test_pos
        a = test_pos_pairs(k,1); b = test_pos_pairs(k,2);
        if a <= size(maprho,1) && b <= size(maprho,2) && a>0 && b>0
            test_scores_vec(k) = maprho(a,b);
        else
            test_scores_vec(k) = 0;
        end
    end
    for k = 1:n_test_neg
        a = test_neg_pairs(k,1); b = test_neg_pairs(k,2);
        if a <= size(maprho,1) && b <= size(maprho,2) && a>0 && b>0
            test_scores_vec(n_test_pos + k) = maprho(a,b);
        else
            test_scores_vec(n_test_pos + k) = 0;
        end
    end
    
    all_test_scores = [all_test_scores; test_scores_vec];
    all_test_labels = [all_test_labels; test_labels_vec];
end

% Save all fold training and test label matrices (with seed)
try
    if USE_FIXED_SEEDS
        % Fixed seed mode: save to datasets folder (with preprocessed data)
        save(sprintf('datasets/train_labels-%s-%s-seed-%d.mat', cluster_tag, cell_line, seed), 'all_train_labels_mats', 'gene_names', '-v7.3');
        save(sprintf('datasets/test_data-%s-%s-seed-%d.mat', cluster_tag, cell_line, seed), 'all_test_pairs', 'all_test_scores', 'all_test_labels', 'gene_names', 'seed', '-v7.3');
    else
        % Random seed mode: save to results/temp_data folder, unified output data management
        if ~exist('results', 'dir')
            mkdir('results');
        end
        if ~exist('results/temp_data', 'dir')
            mkdir('results/temp_data');
        end
        save(sprintf('results/temp_data/train_labels-%s-%s-seed-%d.mat', cluster_tag, cell_line, seed), 'all_train_labels_mats', 'gene_names', '-v7.3');
        save(sprintf('results/temp_data/test_data-%s-%s-seed-%d.mat', cluster_tag, cell_line, seed), 'all_test_pairs', 'all_test_scores', 'all_test_labels', 'gene_names', 'seed', '-v7.3');
    end
catch ME
    warning(ME.identifier, 'Failed to save train_labels or test_data: %s', ME.message);
end

% Calculate overall performance metrics
[auroc, auprc, epr, aupr_ratio, auroc_ci, auprc_ci] = calculate_performance_metrics(all_test_scores, all_test_labels, 1);

% Plotting function removed (reviewer version)

% Display top predictions & precision@k
[sorted_scores, sort_idx] = sort(all_test_scores, 'descend');
sorted_labels = all_test_labels(sort_idx);
fprintf('\nTop predicted relationships:\n');
fprintf('Rank\tScore\tIsTrue\n');
for i = 1:min(20, length(all_test_scores))
    fprintf('%d\t%.4f\t%d\n', i, sorted_scores(i), sorted_labels(i));
end
k_values = [10,20,50,100];
fprintf('\nPrecision@k:\n');
for k = k_values
    if k <= length(sorted_labels)
        precision_at_k = sum(sorted_labels(1:k)) / k;
        fprintf('P@%d: %.4f\n', k, precision_at_k);
    end
end

end


%% ---------------- Helper functions ----------------
function [auroc, auprc, epr, aupr_ratio, auroc_ci, auprc_ci] = calculate_performance_metrics(scores, labels, positive_class)
binary_labels = double(labels == positive_class);
prior_val = mean(binary_labels);

% AUROC
[~,~,~,auroc] = perfcurve(binary_labels, scores, 1);

% AUPRC
[precision, recall] = calculate_pr_curve(scores, binary_labels);
auprc = trapz(recall, precision);

% EPR at recall 0.1
[~, idx] = min(abs(recall - 0.1));
if ~isempty(idx) && idx <= length(precision)
    epr = precision(idx);
else
    epr = NaN;
end

% AUPR ratio
if prior_val > 0
    aupr_ratio = auprc / prior_val;
else
    aupr_ratio = NaN;
end

% bootstrap CI
n_bootstraps = 1000;
n_samples = length(scores);
auroc_boot = nan(n_bootstraps,1);
auprc_boot = nan(n_bootstraps,1);
for b = 1:n_bootstraps
    idxb = randsample(n_samples, n_samples, true);
    s_boot = scores(idxb); l_boot = binary_labels(idxb);
    try
        [~,~,~,auroc_boot(b)] = perfcurve(l_boot, s_boot, 1);
        [p_boot, r_boot] = calculate_pr_curve(s_boot, l_boot);
        auprc_boot(b) = trapz(r_boot, p_boot);
    catch
        auroc_boot(b) = NaN; auprc_boot(b) = NaN;
    end
end
auroc_ci = prctile(auroc_boot, [2.5, 97.5]);
auprc_ci = prctile(auprc_boot, [2.5, 97.5]);

end

function [precision, recall] = calculate_pr_curve(scores, labels)
[~, sort_idx] = sort(scores, 'descend');
sorted_labels = labels(sort_idx);
n_positives = sum(labels);
n_total = length(labels);

precision = zeros(n_total + 2, 1);
recall = zeros(n_total + 2, 1);
precision(1) = 1; recall(1) = 0;

tp_cumulative = 0; fp_cumulative = 0;
for i = 1:n_total
    if sorted_labels(i) == 1
        tp_cumulative = tp_cumulative + 1;
    else
        fp_cumulative = fp_cumulative + 1;
    end
    precision(i+1) = tp_cumulative / (tp_cumulative + fp_cumulative);
    if n_positives > 0
        recall(i+1) = tp_cumulative / n_positives;
    else
        recall(i+1) = 0;
    end
end

precision(end) = n_positives / max(1,n_total);
recall(end) = 1;

[recall, unique_idx] = unique(recall);
precision = precision(unique_idx);
if recall(1) > 0
    recall = [0; recall];
    precision = [1; precision];
end
if recall(end) < 1
    recall = [recall; 1];
    precision = [precision; n_positives/n_total];
end
end

function plot_performance_curves(scores, labels, positive_class)
binary_labels = double(labels == positive_class);
prior_val = mean(binary_labels);

figure('Position', [100,100,1200,500]);
subplot(1,2,1);
[X_roc, Y_roc, ~, auroc] = perfcurve(binary_labels, scores, 1);
plot(X_roc, Y_roc, 'b-', 'LineWidth', 2); hold on;
plot([0,1],[0,1], 'r--', 'LineWidth', 1);
xlabel('False Positive Rate'); ylabel('True Positive Rate');
title(sprintf('ROC Curve (AUROC = %.4f)', auroc)); grid on; axis equal;

subplot(1,2,2);
[precision, recall] = calculate_pr_curve(scores, binary_labels);
auprc = trapz(recall, precision);
plot(recall, precision, 'b-', 'LineWidth', 2); hold on;
plot([0,1], [prior_val, prior_val], 'r--', 'LineWidth', 1);
[~, idx] = min(abs(recall - 0.1));
if ~isempty(idx) && idx <= length(precision)
    plot(recall(idx), precision(idx), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
    text(recall(idx)+0.02, precision(idx)-0.05, sprintf('EPR=%.2f', precision(idx)));
end
xlabel('Recall'); ylabel('Precision'); title(sprintf('PR Curve (AUPRC = %.4f)', auprc)); grid on;
end

%% ---------------- Multiple Run Wrapper Tools ----------------
function run_multiple_runs(maprho_cell, gene_names, n_runs, out_prefix, use_fixed_seeds, cluster_tag)
% run_multiple_runs(maprho_cell, gene_names, n_runs, out_prefix, use_fixed_seeds, cluster_tag)
if nargin < 3 || isempty(n_runs), n_runs = 10; end
if nargin < 4 || isempty(out_prefix), out_prefix = 'grn'; end
if nargin < 5 || isempty(use_fixed_seeds), use_fixed_seeds = true; end
if nargin < 6 || isempty(cluster_tag), cluster_tag = 'k2'; end

results = nan(n_runs, 4); % AUROC, AUPRC, EPR, AUPR_ratio
seeds = zeros(n_runs,1);
auroc_ci_all = nan(n_runs,2);
auprc_ci_all = nan(n_runs,2);

for r = 1:n_runs
    seeds(r) = randi([1,2^31-1]);
    try
        [auroc, auprc, epr, aupr_ratio, auroc_ci, auprc_ci] = calculate_grn_performance(maprho_cell, gene_names, seeds(r), use_fixed_seeds, cluster_tag);
    catch ME
        warning('Run %d failed (seed=%d): %s', r, seeds(r), ME.message);
        auroc = NaN; auprc = NaN; epr = NaN; aupr_ratio = NaN;
        auroc_ci = [NaN NaN]; auprc_ci = [NaN NaN];
    end
    results(r,:) = [auroc, auprc, epr, aupr_ratio];
    auroc_ci_all(r,:) = auroc_ci;
    auprc_ci_all(r,:) = auprc_ci;
    fprintf('Run %d seed=%d -> AUROC=%.4f AUPRC=%.4f\n', r, seeds(r), auroc, auprc);
end

mean_vals = mean(results, 'omitnan');
std_vals = std(results, 0, 'omitnan');

% Create results folder for method evaluation results, avoid polluting root directory
if ~exist('results', 'dir')
    mkdir('results');
end

save(sprintf('results/%s_runs.mat', out_prefix), 'seeds', 'results', 'auroc_ci_all', 'auprc_ci_all', 'mean_vals', 'std_vals');

T = table((1:n_runs)', seeds, results(:,1), results(:,2), results(:,3), results(:,4), ...
    'VariableNames', {'run','seed','AUROC','AUPRC','EPR','AUPR_ratio'});
writetable(T, sprintf('results/%s_runs.csv', out_prefix));

fprintf('\n=== Summary over %d runs ===\n', n_runs);
fprintf('AUROC mean=%.4f  std=%.4f\n', mean_vals(1), std_vals(1));
fprintf('AUPRC mean=%.4f  std=%.4f\n', mean_vals(2), std_vals(2));
fprintf('EPR   mean=%.4f  std=%.4f\n', mean_vals(3), std_vals(3));
fprintf('AUPR-ratio mean=%.4f std=%.4f\n', mean_vals(4), std_vals(4));
fprintf('Saved summary to %s_runs.mat and %s_runs.csv\n', out_prefix, out_prefix);
end

%% ---------------- Multiple Run Function with Specified Seeds ----------------
function run_multiple_runs_with_seeds(maprho_cell, gene_names, seeds, out_prefix, use_fixed_seeds, cluster_tag, cell_line)
% run_multiple_runs_with_seeds(maprho_cell, gene_names, seeds, out_prefix, use_fixed_seeds, cluster_tag, cell_line)
% Run multiple evaluations using specified seed array, ensuring seed-data correspondence
if nargin < 4 || isempty(out_prefix), out_prefix = 'grn'; end
if nargin < 5 || isempty(use_fixed_seeds), use_fixed_seeds = true; end
if nargin < 6 || isempty(cluster_tag), cluster_tag = 'k2'; end
if nargin < 7 || isempty(cell_line), cell_line = 'hESC'; end

n_runs = length(seeds);
results = nan(n_runs, 4); % AUROC, AUPRC, EPR, AUPR_ratio
auroc_ci_all = nan(n_runs,2);
auprc_ci_all = nan(n_runs,2);

for r = 1:n_runs
    current_seed = seeds(r);
    % Simplified run title
    fprintf('Run %d/%d (seed: %d)\n', r, n_runs, current_seed);
    
    try
        % Use corresponding maprho_cell data and seed
        if iscell(maprho_cell) && r <= length(maprho_cell)
            current_maprho = maprho_cell{r};
        else
            current_maprho = maprho_cell;
        end
        
        [auroc, auprc, epr, aupr_ratio, auroc_ci, auprc_ci] = calculate_grn_performance(current_maprho, gene_names, current_seed, use_fixed_seeds, cluster_tag, cell_line);
    catch ME
        warning('Run %d failed (seed=%d): %s', r, current_seed, ME.message);
        auroc = NaN; auprc = NaN; epr = NaN; aupr_ratio = NaN;
        auroc_ci = [NaN NaN]; auprc_ci = [NaN NaN];
    end
    results(r,:) = [auroc, auprc, epr, aupr_ratio];
    auroc_ci_all(r,:) = auroc_ci;
    auprc_ci_all(r,:) = auprc_ci;
    % Streamlined result output, showing only key metrics
    fprintf('  AUROC=%.4f, AUPRC=%.4f, EPR=%.4f, AUPR-ratio=%.4f\n', auroc, auprc, epr, aupr_ratio);
end

mean_vals = mean(results, 'omitnan');
std_vals = std(results, 0, 'omitnan');

% Create results folder for method evaluation results, avoid polluting root directory
if ~exist('results', 'dir')
    mkdir('results');
end

save(sprintf('results/%s_runs.mat', out_prefix), 'seeds', 'results', 'auroc_ci_all', 'auprc_ci_all', 'mean_vals', 'std_vals');

T = table((1:n_runs)', seeds, results(:,1), results(:,2), results(:,3), results(:,4), ...
    'VariableNames', {'run','seed','AUROC','AUPRC','EPR','AUPR_ratio'});
writetable(T, sprintf('results/%s_runs.csv', out_prefix));

% Concise summary output
fprintf('\n=== Performance Summary (n=%d) ===\n', n_runs);
fprintf('AUROC:     %.4f ± %.4f\n', mean_vals(1), std_vals(1));
fprintf('AUPRC:     %.4f ± %.4f\n', mean_vals(2), std_vals(2));
fprintf('EPR:       %.4f ± %.4f\n', mean_vals(3), std_vals(3));
fprintf('AUPR-ratio: %.4f ± %.4f\n', mean_vals(4), std_vals(4));
end

%% Sample usage (commented to prevent auto-run)
% Usage in MATLAB command line:
% 1) Load gene names
if exist('RUN_MESC_K1_K6', 'var')
    saveRunMesc = RUN_MESC_K1_K6;
else
    saveRunMesc = false;
end
if exist('RUN_GM_K2_K7', 'var')
    saveRunGm = RUN_GM_K2_K7;
else
    saveRunGm = false;
end
if exist('RUN_GM_K1', 'var')
    saveRunGmK1 = RUN_GM_K1;
else
    saveRunGmK1 = false;
end
if exist('RUN_HESC_K7', 'var')
    saveRunHescK7 = RUN_HESC_K7;
else
    saveRunHescK7 = false;
end
clear RUN_MESC_K1_K6 RUN_GM_K2_K7 RUN_GM_K1 RUN_HESC_K7
RUN_MESC_K1_K6 = saveRunMesc;
RUN_GM_K2_K7 = saveRunGm;
RUN_GM_K1 = saveRunGmK1;
RUN_HESC_K7 = saveRunHescK7;
clear saveRunMesc saveRunGm saveRunGmK1 saveRunHescK7

% ==================== Gene Regulatory Network Evaluation System Description ====================
% System design principles:
% 1. Data generation phase: Use fixed/random seeds to generate training/test set samples
% 2. Method training phase: Four GRN methods generate results based on unified fixed seed training sets
% 3. Performance evaluation phase: All methods compared fairly on the same data foundation
%
% USE_FIXED_SEEDS parameter function:
% - true:  Use fixed seeds to generate training/test sets (recommended for formal evaluation)
% - false: Generate random training/test set samples (for data preparation)
%
% Note: Data in methods/ folder all based on fixed seed training sets, ensuring evaluation consistency
% ==================================================================

% ==================== File Organization Structure Description ====================
% methods/           - Store various GRN method result data (based on fixed seed training sets)
% datasets/          - Store all basic data files
%   ├── prewavelet-*.mat        - Preprocessed gene data
%   ├── *.csv                   - ground truth network data
%   ├── test_data-*.mat         - Fixed seed test sets
%   └── train_labels-*.mat      - Fixed seed training labels
% results/           - Unified storage for all output results
%   ├── *.csv/*.mat  - Method performance evaluation result files
%   └── temp_data/   - Temporary training/test set splits for random seed mode
% ===========================================================

% Define file directories
output_dir = 'methods';

% ==================== Data Generation Control Switch ====================
% Control training/test set data generation method:
% true:  Fixed seed data generation
%        - Use predefined seeds to ensure reproducible training/test set splits
%        - Training/test set splits saved to datasets/ folder
%        - Suitable for formal experiments and paper publication (recommended)
% false: Random seed data generation  
%        - Generate new random seeds each run
%        - Training/test set splits saved to current directory
%        - Suitable for generating different training/test set samples
% Note: All method evaluations are based on training set data generated from fixed seeds
USE_FIXED_SEEDS = true;
N_RANDOM_RUNS = 10;
output_dir = 'methods';
METHOD_TYPE_LIST = {'GCN', 'DEEPSEM', 'PPCOR', 'PIDC'};

if RUN_HESC_K7
    CLUSTER_LIST = {'k7'};
    CELL_LINE = 'hESC';
elseif RUN_GM_K1
    CLUSTER_LIST = {'k1'};
    CELL_LINE = 'GM-318';
elseif RUN_GM_K2_K7
    CLUSTER_LIST = arrayfun(@(x) sprintf('k%d', x), 2:7, 'UniformOutput', false);
    CELL_LINE = 'GM-318';
elseif RUN_MESC_K1_K6
    CLUSTER_LIST = arrayfun(@(x) sprintf('k%d', x), 1:6, 'UniformOutput', false);
    CELL_LINE = 'mESC';
else
    CLUSTER_LIST = {'k8'};
    CELL_LINE = 'hESC';
end

for cluster_idx = 1:numel(CLUSTER_LIST)
DATASET_TAG = CLUSTER_LIST{cluster_idx};

seed_file = fullfile('results', sprintf('%s_%s_seeds.txt', CELL_LINE, DATASET_TAG));
if isfile(seed_file)
    virtual_seeds = cellfun(@str2double, strtrim(splitlines(fileread(seed_file))));
else
    virtual_seeds = [1212153040, 1102357680, 983260668, 701838053, 1912642286, ...
                     1477396153, 1953925699, 1861835860, 210883051, 215962348];
end

load(sprintf('datasets/prewavelet-%s-%s.mat', DATASET_TAG, CELL_LINE), 'name', 'maprho');
gene_names = name;

for method_idx = 1:length(METHOD_TYPE_LIST)
METHOD_TYPE = METHOD_TYPE_LIST{method_idx};

if strcmp(METHOD_TYPE, 'GCN')
    mat_files = dir(fullfile(output_dir, 'GCN', sprintf('gcn-confidence_weights-%s-%s-seed-*.mat', CELL_LINE, DATASET_TAG)));
    if isempty(mat_files)
        mat_files = dir(fullfile(output_dir, 'GCN', sprintf('train_labels-%s-%s-seed-*_avg_scores.mat', DATASET_TAG, CELL_LINE)));
    end
elseif strcmp(METHOD_TYPE, 'DEEPSEM')
    mat_files = dir(fullfile(output_dir, 'DEEPSEM', sprintf('deepsem_results_train_labels-%s-%s-seed-*.mat', DATASET_TAG, CELL_LINE)));
else
    mat_files = cell(length(virtual_seeds), 1);
    for i = 1:length(virtual_seeds)
        if strcmp(METHOD_TYPE, 'PIDC')
            mat_files{i} = sprintf('virtual_pidc-adjacency_matrix-%s-%s-seed-%d.mat', CELL_LINE, DATASET_TAG, virtual_seeds(i));
        else
            mat_files{i} = sprintf('virtual_ppcor-adjacency_matrix-%s-%s-seed-%d.mat', CELL_LINE, DATASET_TAG, virtual_seeds(i));
        end
    end
end

% Ensure sorting by filename
if ~iscell(mat_files)
    mat_files = sort({mat_files.name});
end

% GCN/DEEPSEM directories may contain outputs from earlier seed searches.
% Evaluate only the seeds listed in results/{cell_line}_{cluster}_seeds.txt.
if strcmp(METHOD_TYPE, 'GCN') || strcmp(METHOD_TYPE, 'DEEPSEM')
    keep_mask = false(size(mat_files));
    for file_idx = 1:numel(mat_files)
        file_seed_str = regexp(mat_files{file_idx}, '(?<=seed-)\d+', 'match', 'once');
        if ~isempty(file_seed_str)
            keep_mask(file_idx) = ismember(str2double(file_seed_str), virtual_seeds);
        end
    end
    mat_files = mat_files(keep_mask);
end

if (strcmp(METHOD_TYPE, 'GCN') || strcmp(METHOD_TYPE, 'DEEPSEM')) && isempty(mat_files)
    fprintf('\n=== %s Method Evaluation (%s) ===\n', METHOD_TYPE, DATASET_TAG);
    fprintf('No result files found; skipping.\n');
    continue;
end

% Initialize maprho_cell
maprho_cell = cell(length(mat_files), 1);

% Initialize array to store seeds
extracted_seeds = zeros(length(mat_files), 1);

% Iterate through each file
for i = 1:length(mat_files)
    % Build file path based on method type
    if strcmp(METHOD_TYPE, 'GCN')
        mat_path = fullfile(output_dir, 'GCN', mat_files{i});
    elseif strcmp(METHOD_TYPE, 'DEEPSEM')
        mat_path = fullfile(output_dir, 'DEEPSEM', mat_files{i});
    else
        mat_path = mat_files{i};
    end

    % Extract random seed from filename
    if strcmp(METHOD_TYPE, 'PPCOR') || strcmp(METHOD_TYPE, 'PIDC')
        extracted_seeds(i) = virtual_seeds(i);
    else
        [~, name, ~] = fileparts(mat_path);
        seed_str = regexp(name, '(?<=seed-)\d+', 'match');
        if isempty(seed_str)
            warning('Seed not found in filename: %s. Skipping...', name);
            continue;
        end
        seed = str2double(seed_str{1});
        
        if USE_FIXED_SEEDS
            extracted_seeds(i) = seed;
        else
            extracted_seeds(i) = randi([1,2^31-1]);
        end
    end
    
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % %%%%%%%%%%% Data loading method selection based on method type - Four methods support %%%%%%%%%%%
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if strcmp(METHOD_TYPE, 'GCN')
        data = load(mat_path);
        if isfield(data, 'fold1') && isfield(data, 'fold2') && isfield(data, 'fold3')
            maprho_cell{i} = {abs(data.fold1), abs(data.fold2), abs(data.fold3)};
        elseif isfield(data, 'output_avg_scores')
            scores = data.output_avg_scores;
            if iscell(scores) && numel(scores) == 3
                maprho_cell{i} = {abs(scores{1}), abs(scores{2}), abs(scores{3})};
            else
                warning('output_avg_scores format unexpected: %s', mat_path);
                maprho_cell{i} = {[], [], []};
            end
        else
            warning('GCN file missing fold1/fold2/fold3 or output_avg_scores: %s', mat_path);
            maprho_cell{i} = {[], [], []};
        end
    elseif strcmp(METHOD_TYPE, 'DEEPSEM')
        % DEEPSEM method will be handled uniformly later
    elseif strcmp(METHOD_TYPE, 'PPCOR')
        % PPCOR method will be handled uniformly later
    elseif strcmp(METHOD_TYPE, 'PIDC')
        % PIDC method will be handled uniformly later
    else
        error('Unknown METHOD_TYPE: %s. Please set to "GCN", "DEEPSEM", "PPCOR", or "PIDC"', METHOD_TYPE);
    end
end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%% Four GRN Methods Specialized Data Loading Module %%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% ========================== PPCOR Method Data Loading ==========================
% Partial Correlation method: Read adjacency matrix from Excel file
% Features: Method independent of seeds, all seeds use the same matrix
% =====================================================================
% Load ppcor data (executed only when PPCOR method is selected)
if strcmp(METHOD_TYPE, 'PPCOR')
    filename = sprintf('methods/PPCOR/ppcor-adjacency_matrix-%s-%s.xlsx', CELL_LINE, DATASET_TAG);
    if exist(filename, 'file')
        maprho = xlsread(filename);
        for i = 1:length(mat_files)
            maprho_cell{i} = {maprho, maprho, maprho};
        end
    else
        error('Ppcor file not found: %s', filename);
    end
end

% ========================== DEEPSEM Method Data Loading =========================
% Deep Semantic Embedding method: Process three matrices in maprho_cell
% Features: Requires symmetrization and diagonal removal, supports multi-seed files
% =====================================================================
% Load deepsem maprho (executed only when DEEPSEM method is selected)
if strcmp(METHOD_TYPE, 'DEEPSEM')
    results_dir = 'methods/DEEPSEM';
    for i = 1:length(mat_files)
        deepsem_file = fullfile(results_dir, mat_files{i});
        
        if exist(deepsem_file, 'file')
            deepsem_data = load(deepsem_file);
            
            if isfield(deepsem_data, 'maprho_cell') && iscell(deepsem_data.maprho_cell)
                processed_maprho = cell(3,1);
                for fold = 1:3
                    if fold <= length(deepsem_data.maprho_cell)
                        raw_matrix = deepsem_data.maprho_cell{fold};
                        symmetric_matrix = (raw_matrix + raw_matrix') / 2;
                        symmetric_matrix(1:size(symmetric_matrix,1)+1:end) = 0;
                        processed_maprho{fold} = symmetric_matrix;
                    else
                        warning('Fold %d not found in %s', fold, deepsem_file);
                        processed_maprho{fold} = [];
                    end
                end
                maprho_cell{i} = processed_maprho;
            else
                warning('maprho_cell not found in %s', deepsem_file);
                maprho_cell{i} = {[], [], []};
            end
        else
            warning('Deepsem results file not found: %s', deepsem_file);
            maprho_cell{i} = {[], [], []};
        end
    end
end

% ============================ PIDC Method Data Loading ============================
% Partial Information Decomposition method: Read weight_matrix
% Features: Method independent of seeds, all seeds use the same weight matrix
% ======================================================================
% Load PIDC maprho (executed only when PIDC method is selected)
if strcmp(METHOD_TYPE, 'PIDC')
    pidc_file = sprintf('methods/PIDC/weight_matrix-%s-%s.mat', DATASET_TAG, CELL_LINE);
    if exist(pidc_file, 'file')
        data = load(pidc_file, 'weight_matrix');
        for i = 1:length(mat_files)
            maprho_cell{i} = {data.weight_matrix, data.weight_matrix, data.weight_matrix};
        end
    else
        error('PIDC file not found: %s', pidc_file);
    end
end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Method Loading Complete %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Main program execution
fprintf('\n=== %s Method Evaluation (%s-%s, %d genes) ===\n', METHOD_TYPE, DATASET_TAG, CELL_LINE, numel(gene_names));
if USE_FIXED_SEEDS
    fprintf('Data Generation: Fixed seeds (reproducible training/test sets)\n');
    valid_indices = ~isnan(extracted_seeds);
    filtered_seeds = extracted_seeds(valid_indices);
    filtered_maprho_cell = maprho_cell(valid_indices);
    run_multiple_runs_with_seeds(filtered_maprho_cell, gene_names, filtered_seeds, sprintf('%s_%s_%s_fixed', CELL_LINE, DATASET_TAG, lower(METHOD_TYPE)), USE_FIXED_SEEDS, DATASET_TAG, CELL_LINE);
else
    fprintf('Data Generation: Random seeds (generate new training/test samples)\n');
    if isempty(mat_files)
        fprintf('No %s method result files found; using maprho from prewavelet-%s-%s.mat\n', DATASET_TAG, DATASET_TAG, CELL_LINE);
        maprho_cell = {maprho, maprho, maprho};
        run_multiple_runs(maprho_cell, gene_names, N_RANDOM_RUNS, sprintf('%s_%s_random', CELL_LINE, DATASET_TAG), true, DATASET_TAG);
    else
        run_multiple_runs_with_seeds(maprho_cell, gene_names, extracted_seeds, sprintf('%s_%s_%s_random', CELL_LINE, DATASET_TAG, lower(METHOD_TYPE)), USE_FIXED_SEEDS, DATASET_TAG, CELL_LINE);
    end
end

end % end of METHOD_TYPE_LIST loop
end % end of CLUSTER_LIST loop
