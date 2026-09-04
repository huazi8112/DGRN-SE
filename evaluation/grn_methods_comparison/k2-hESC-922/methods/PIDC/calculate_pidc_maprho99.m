% PIDC-calculate_maprho99.m
% Build the k2 PIDC weight matrix and save it under methods/PIDC/.
%
% Usage (from MATLAB):
%   cd('.../k2-hESC-922/methods')
%   run('PIDC-calculate_maprho99.m')

clear; clc;

script_dir = fileparts(mfilename('fullpath'));
% Support running from methods/ or methods/PIDC/
if exist(fullfile(script_dir, 'inferred_network-k2-hESC.txt'), 'file')
    pidc_dir = script_dir;
    methods_dir = fileparts(script_dir);
else
    methods_dir = script_dir;
    pidc_dir = fullfile(methods_dir, 'PIDC');
end
datasets_dir = fullfile(methods_dir, '..', 'datasets');
if ~exist(pidc_dir, 'dir'), mkdir(pidc_dir); end

K = 8;
dataset = 'hESC';
cfg_file = fullfile(methods_dir, 'train_config.mat');
if ~isfile(cfg_file)
    cfg_file = fullfile(methods_dir, 'mesc_train_config.mat');
end
if isfile(cfg_file)
    S = load(cfg_file);
    if isfield(S, 'K'), K = S.K; end
    if isfield(S, 'dataset'), dataset = S.dataset; end
    delete(cfg_file);
end
mat_file = fullfile(datasets_dir, sprintf('prewavelet-k%d-%s.mat', K, dataset));
tsv_file = fullfile(pidc_dir, sprintf('inferred_network-k%d-%s.txt', K, dataset));
out_file = fullfile(pidc_dir, sprintf('weight_matrix-k%d-%s.mat', K, dataset));

if ~exist(mat_file, 'file')
    error('Prewavelet file not found: %s', mat_file);
end
if ~exist(tsv_file, 'file')
    error('PIDC edge list not found: %s', tsv_file);
end

S = load(mat_file, 'name');
gene_names = S.name;
if ~iscell(gene_names)
    gene_names = cellstr(gene_names);
end
gene_names = cellfun(@(g) strtrim(char(g)), gene_names(:), 'UniformOutput', false);

fprintf('=== PIDC k%d-%s ===\n', K, dataset);
fprintf('Genes: %s (%d)\n', mat_file, numel(gene_names));
fprintf('Edges: %s\n', tsv_file);

weight_matrix = build_weight_matrix_from_tsv(tsv_file, gene_names, ...
    'has_header', false, 'verbose', true);

save(out_file, 'weight_matrix', 'gene_names', '-v7.3');
fprintf('Saved: %s\n', out_file);

%% -------------------------------------------------------------------------
function weight_matrix = build_weight_matrix_from_tsv(tsv_file, gene_names, varargin)
p = inputParser;
addParameter(p, 'handle_duplicates', 'sum', @(x) ismember(x, {'sum', 'max', 'min', 'average'}));
addParameter(p, 'verbose', true, @islogical);
addParameter(p, 'skip_self_loops', true, @islogical);
addParameter(p, 'symmetrize', true, @islogical);
addParameter(p, 'has_header', true, @islogical);
parse(p, varargin{:});

handle_duplicates = p.Results.handle_duplicates;
verbose = p.Results.verbose;
skip_self_loops = p.Results.skip_self_loops;
symmetrize = p.Results.symmetrize;
has_header = p.Results.has_header;

if verbose
    fprintf('Reading file: %s\n', tsv_file);
    if ~has_header
        fprintf('Assuming file has no header row.\n');
    end
end

try
    if has_header
        data = readtable(tsv_file, 'FileType', 'text', 'Delimiter', '\t');
    else
        data = readtable(tsv_file, 'FileType', 'text', 'Delimiter', '\t', 'ReadVariableNames', false);
        if width(data) == 2
            data.Properties.VariableNames = {'TF', 'Target'};
            data.EdgeWeight = ones(height(data), 1);
        elseif width(data) >= 3
            data.Properties.VariableNames = {'TF', 'Target', 'EdgeWeight'};
            data = data(:, 1:3);
        else
            error('File must have at least 2 columns');
        end
    end
    if verbose
        fprintf('File loaded successfully. Found %d rows.\n', height(data));
    end
catch ME
    error('Failed to read file: %s', ME.message);
end

if width(data) == 2
    data.Properties.VariableNames = {'TF', 'Target'};
    data.EdgeWeight = ones(height(data), 1);
elseif width(data) >= 3
    data = data(:, 1:3);
    if ~has_header
        data.Properties.VariableNames = {'TF', 'Target', 'EdgeWeight'};
    end
else
    error('File must have at least 2 columns');
end

if ~all(ismember({'TF', 'Target', 'EdgeWeight'}, data.Properties.VariableNames))
    error('File must contain columns: TF, Target, EdgeWeight (or equivalent)');
end

gene_names_str = cellfun(@num2str, gene_names, 'UniformOutput', false);
n_genes = length(gene_names_str);
if verbose
    fprintf('Building weight matrix for %d genes...\n', n_genes);
end

if any(duplicated_rows(data(:, {'TF', 'Target'})))
    if verbose
        fprintf('Duplicate TF-Target pairs found. Handling with method: %s\n', handle_duplicates);
    end
    weight_matrix = handle_duplicate_pairs(data, gene_names_str, handle_duplicates, verbose, skip_self_loops);
else
    if verbose
        fprintf('No duplicate TF-Target pairs found. Building matrix directly...\n');
    end
    weight_matrix = build_matrix_directly(data, gene_names_str, verbose, skip_self_loops);
end

if symmetrize
    if verbose
        fprintf('Making matrix symmetric by averaging upper and lower triangles...\n');
    end
    weight_matrix = (weight_matrix + weight_matrix') / 2;
end

if skip_self_loops
    weight_matrix = weight_matrix - diag(diag(weight_matrix));
end

if verbose
    display_matrix_stats(weight_matrix);
end
end

function weight_matrix = handle_duplicate_pairs(data, gene_names_str, method, verbose, skip_self_loops)
n_genes = length(gene_names_str);
weight_matrix = zeros(n_genes);
tf_target_map = containers.Map();
for i = 1:height(data)
    tf = num2str(data.TF{i});
    target = num2str(data.Target{i});
    if skip_self_loops && strcmp(tf, target), continue; end
    edge_weight = data.EdgeWeight(i);
    key = sprintf('%s->%s', tf, target);
    if isKey(tf_target_map, key)
        current = tf_target_map(key);
        switch method
            case 'sum', tf_target_map(key) = current + edge_weight;
            case 'max', tf_target_map(key) = max(current, edge_weight);
            case 'min', tf_target_map(key) = min(current, edge_weight);
            case 'average'
                if isstruct(current)
                    tf_target_map(key) = struct('sum', current.sum + edge_weight, 'count', current.count + 1);
                else
                    tf_target_map(key) = struct('sum', current + edge_weight, 'count', 2);
                end
        end
    else
        if strcmp(method, 'average')
            tf_target_map(key) = struct('sum', edge_weight, 'count', 1);
        else
            tf_target_map(key) = edge_weight;
        end
    end
end

keys = tf_target_map.keys;
valid_pairs = 0; skipped_pairs = 0;
for i = 1:length(keys)
    key = keys{i};
    parts = strsplit(key, '->');
    tf = parts{1}; target = parts{2};
    if skip_self_loops && strcmp(tf, target), continue; end
    tf_idx = find(strcmpi(gene_names_str, tf));
    target_idx = find(strcmpi(gene_names_str, target));
    if isempty(tf_idx) || isempty(target_idx)
        skipped_pairs = skipped_pairs + 1; continue;
    end
    if strcmp(method, 'average')
        value = tf_target_map(key);
        final_weight = value.sum / value.count;
    else
        final_weight = tf_target_map(key);
    end
    weight_matrix(tf_idx, target_idx) = final_weight;
    valid_pairs = valid_pairs + 1;
end
if verbose && skipped_pairs > 0
    fprintf('Skipped %d pairs (genes not found in gene_names)\n', skipped_pairs);
end
end

function weight_matrix = build_matrix_directly(data, gene_names_str, verbose, skip_self_loops)
n_genes = length(gene_names_str);
weight_matrix = zeros(n_genes);
valid_pairs = 0; skipped_pairs = 0;
for i = 1:height(data)
    tf = num2str(data.TF{i});
    target = num2str(data.Target{i});
    if skip_self_loops && strcmp(tf, target), continue; end
    edge_weight = data.EdgeWeight(i);
    tf_idx = find(strcmpi(gene_names_str, tf));
    target_idx = find(strcmpi(gene_names_str, target));
    if isempty(tf_idx) || isempty(target_idx)
        skipped_pairs = skipped_pairs + 1; continue;
    end
    weight_matrix(tf_idx, target_idx) = edge_weight;
    valid_pairs = valid_pairs + 1;
end
if verbose
    fprintf('Processed %d valid pairs, skipped %d pairs\n', valid_pairs, skipped_pairs);
end
end

function has_duplicates = duplicated_rows(data)
[~, unique_idx] = unique(data);
has_duplicates = height(data) ~= length(unique_idx);
end

function display_matrix_stats(weight_matrix)
fprintf('=== Weight Matrix Statistics ===\n');
fprintf('Matrix size: %d x %d\n', size(weight_matrix));
fprintf('Non-zero elements: %d (%.2f%%)\n', ...
    nnz(weight_matrix), 100 * nnz(weight_matrix) / numel(weight_matrix));
non_zero_weights = weight_matrix(weight_matrix ~= 0);
if ~isempty(non_zero_weights)
    fprintf('Weight range: [%.6f, %.6f], median=%.6f\n', ...
        min(non_zero_weights), max(non_zero_weights), median(non_zero_weights));
end
fprintf('================================\n');
end
