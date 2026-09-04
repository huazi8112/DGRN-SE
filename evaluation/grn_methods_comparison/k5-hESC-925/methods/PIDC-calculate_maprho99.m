function weight_matrix = build_weight_matrix_from_tsv(tsv_file, gene_names, varargin)
% BUILD_WEIGHT_MATRIX_FROM_TSV 从TSV/TXT文件构建基因权重矩阵
%
% 输入:
%   tsv_file - TSV/TXT文件路径
%   gene_names - 基因名称细胞数组 (n×1 cell)
%   varargin - 可选参数:
%       'handle_duplicates' - 处理重复项的方式: 'sum', 'max', 'min', 'average' (默认: 'sum')
%       'verbose' - 是否显示详细信息: true 或 false (默认: true)
%       'skip_self_loops' - 是否跳过自环: true 或 false (默认: true)
%       'symmetrize' - 是否使矩阵对称: true 或 false (默认: true)
%       'has_header' - 文件是否有列名: true 或 false (默认: true)
%
% 输出:
%   weight_matrix - 基因权重矩阵 (n×n double)

% 解析可选参数
p = inputParser;
addParameter(p, 'handle_duplicates', 'sum', @(x) ismember(x, {'sum', 'max', 'min', 'average'}));
addParameter(p, 'verbose', true, @islogical);
addParameter(p, 'skip_self_loops', true, @islogical);
addParameter(p, 'symmetrize', true, @islogical);
addParameter(p, 'has_header', true, @islogical); % 新增参数：是否有列名
parse(p, varargin{:});

handle_duplicates = p.Results.handle_duplicates;
verbose = p.Results.verbose;
skip_self_loops = p.Results.skip_self_loops;
symmetrize = p.Results.symmetrize;
has_header = p.Results.has_header; % 获取是否有列名

if verbose
    fprintf('Reading file: %s\n', tsv_file);
    if ~has_header
        fprintf('Assuming file has no header row.\n');
    end
end

% 读取文件
try
    if has_header
        data = readtable(tsv_file, 'FileType', 'text', 'Delimiter', '\t');
    else
        % 没有列名时，使用默认列名
        data = readtable(tsv_file, 'FileType', 'text', 'Delimiter', '\t', 'ReadVariableNames', false);
        
        % 根据列数设置列名
        if width(data) == 2
            data.Properties.VariableNames = {'TF', 'Target'};
            data.EdgeWeight = ones(height(data), 1); % 添加权重列，默认值为1
        elseif width(data) >= 3
            data.Properties.VariableNames = {'TF', 'Target', 'EdgeWeight'};
            data = data(:, 1:3); % 只保留前三列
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

% 检查列名 - 处理可能只有两列的情况（自环）
if width(data) == 2
    % 只有两列，假设是TF和Target，没有权重列
    if verbose
        fprintf('Only two columns found. Assuming self-loops with weight=1.\n');
    end
    data.Properties.VariableNames = {'TF', 'Target'};
    data.EdgeWeight = ones(height(data), 1);
elseif width(data) >= 3
    % 至少有三列，使用前三列
    data = data(:, 1:3);
    if ~has_header
        data.Properties.VariableNames = {'TF', 'Target', 'EdgeWeight'};
    end
else
    error('File must have at least 2 columns');
end

% 确保列名正确
if ~all(ismember({'TF', 'Target', 'EdgeWeight'}, data.Properties.VariableNames))
    error('File must contain columns: TF, Target, EdgeWeight (or equivalent)');
end

% 确保基因名称格式一致
gene_names_str = cellfun(@num2str, gene_names, 'UniformOutput', false);
n_genes = length(gene_names_str);

if verbose
    fprintf('Building weight matrix for %d genes...\n', n_genes);
end

% 初始化权重矩阵
weight_matrix = zeros(n_genes);

% 处理重复项的方法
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

% 使矩阵对称（上下三角求平均）
if symmetrize
    if verbose
        fprintf('Making matrix symmetric by averaging upper and lower triangles...\n');
    end
    weight_matrix = (weight_matrix + weight_matrix') / 2;
end

% 确保对角线为0（跳过自环）
if skip_self_loops
    weight_matrix = weight_matrix - diag(diag(weight_matrix));
end

if verbose
    % 显示矩阵统计信息
    display_matrix_stats(weight_matrix);
end
end

%% 辅助函数：处理重复的TF-Target对
function weight_matrix = handle_duplicate_pairs(data, gene_names_str, method, verbose, skip_self_loops)
n_genes = length(gene_names_str);
weight_matrix = zeros(n_genes);

% 使用containers.Map来存储和处理重复项
tf_target_map = containers.Map();

if verbose
    fprintf('Processing %d rows to handle duplicates...\n', height(data));
end

% 第一遍：收集所有TF-Target对的权重
for i = 1:height(data)
    tf = num2str(data.TF{i});
    target = num2str(data.Target{i});
    
    % 跳过自环（如果启用）
    if skip_self_loops && strcmp(tf, target)
        continue;
    end
    
    edge_weight = data.EdgeWeight(i);
    
    % 创建唯一的键
    key = sprintf('%s->%s', tf, target);
    
    if isKey(tf_target_map, key)
        % 根据处理方法更新权重
        current = tf_target_map(key);
        switch method
            case 'sum'
                tf_target_map(key) = current + edge_weight;
            case 'max'
                tf_target_map(key) = max(current, edge_weight);
            case 'min'
                tf_target_map(key) = min(current, edge_weight);
            case 'average'
                % 存储权重和计数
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

% 第二遍：填充权重矩阵
keys = tf_target_map.keys;
if verbose
    fprintf('Filling weight matrix with %d unique TF-Target pairs...\n', length(keys));
end

valid_pairs = 0;
skipped_pairs = 0;

for i = 1:length(keys)
    key = keys{i};
    parts = strsplit(key, '->');
    tf = parts{1};
    target = parts{2};
    
    % 跳过自环（如果启用）
    if skip_self_loops && strcmp(tf, target)
        continue;
    end
    
    % 查找基因索引
    tf_idx = find(strcmpi(gene_names_str, tf));
    target_idx = find(strcmpi(gene_names_str, target));
    
    if isempty(tf_idx) || isempty(target_idx)
        skipped_pairs = skipped_pairs + 1;
        continue;
    end
    
    % 获取最终权重值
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

%% 辅助函数：直接构建矩阵（无重复项）
function weight_matrix = build_matrix_directly(data, gene_names_str, verbose, skip_self_loops)
n_genes = length(gene_names_str);
weight_matrix = zeros(n_genes);

valid_pairs = 0;
skipped_pairs = 0;

for i = 1:height(data)
    tf = num2str(data.TF{i});
    target = num2str(data.Target{i});
    
    % 跳过自环（如果启用）
    if skip_self_loops && strcmp(tf, target)
        continue;
    end
    
    edge_weight = data.EdgeWeight(i);
    
    % 查找基因索引
    tf_idx = find(strcmpi(gene_names_str, tf));
    target_idx = find(strcmpi(gene_names_str, target));
    
    if isempty(tf_idx) || isempty(target_idx)
        skipped_pairs = skipped_pairs + 1;
        continue;
    end
    
    weight_matrix(tf_idx, target_idx) = edge_weight;
    valid_pairs = valid_pairs + 1;
end

if verbose
    fprintf('Processed %d valid pairs, skipped %d pairs\n', valid_pairs, skipped_pairs);
end
end

%% 辅助函数：检查是否有重复行
function has_duplicates = duplicated_rows(data)
[~, unique_idx] = unique(data);
has_duplicates = height(data) ~= length(unique_idx);
end

%% 辅助函数：显示矩阵统计信息
function display_matrix_stats(weight_matrix)
fprintf('=== Weight Matrix Statistics ===\n');
fprintf('Matrix size: %d x %d\n', size(weight_matrix));
fprintf('Total elements: %d\n', numel(weight_matrix));
fprintf('Non-zero elements: %d (%.2f%%)\n', ...
    nnz(weight_matrix), 100 * nnz(weight_matrix) / numel(weight_matrix));
fprintf('Diagonal elements (self-regulation): %d\n', nnz(diag(weight_matrix)));

% 非零元素的统计
non_zero_weights = weight_matrix(weight_matrix ~= 0);
if ~isempty(non_zero_weights)
    fprintf('Minimum weight: %.6f\n', min(non_zero_weights));
    fprintf('Maximum weight: %.6f\n', max(non_zero_weights));
    fprintf('Average weight: %.6f\n', mean(non_zero_weights));
    fprintf('Median weight: %.6f\n', median(non_zero_weights));
    fprintf('Standard deviation: %.6f\n', std(non_zero_weights));
end
fprintf('================================\n');
end
%% 辅助函数：可视化权重矩阵
function visualize_weight_matrix(weight_matrix, gene_names, varargin)
% VISUALIZE_WEIGHT_MATRIX 可视化权重矩阵
%
% 可选参数:
%   'title' - 图标题
%   'colormap' - 颜色图名称
%   'show_values' - 是否显示数值

p = inputParser;
addParameter(p, 'title', 'Gene Weight Matrix', @ischar);
addParameter(p, 'colormap', 'parula', @ischar);
addParameter(p, 'show_values', false, @islogical);
parse(p, varargin{:});

figure('Position', [100, 100, 800, 700]);

% 创建热图
imagesc(weight_matrix);
colormap(p.Results.colormap);
colorbar;
title(p.Results.title, 'FontSize', 14);
xlabel('Target Genes', 'FontSize', 12);
ylabel('Transcription Factors', 'FontSize', 12);

% 添加基因名称（如果数量不多）
if length(gene_names) <= 50
    xticks(1:length(gene_names));
    yticks(1:length(gene_names));
    xticklabels(gene_names);
    yticklabels(gene_names);
    xtickangle(45);
    ytickangle(45);
end

% 显示数值（如果矩阵不大）
if p.Results.show_values && numel(weight_matrix) <= 400
    [rows, cols] = size(weight_matrix);
    for i = 1:rows
        for j = 1:cols
            if weight_matrix(i, j) ~= 0
                text(j, i, sprintf('%.2f', weight_matrix(i, j)), ...
                    'HorizontalAlignment', 'center', ...
                    'FontSize', 8, ...
                    'Color', 'white');
            end
        end
    end
end

axis equal;
axis tight;
end



%% 使用示例
function example_usage()
% 示例如何使用这个函数

% 加载基因名称
load('prewavelet-k5-hESC.mat', 'name'); % 假设name.mat中包含gene_names变量

% 构建权重矩阵
% tsv_file = 'GRN_inference_result.tsv'; % 替换为您的文件路径
 gene_names = name;


% 方法1：默认方式（有列名）
% weight_matrix = build_weight_matrix_from_tsv(tsv_file, gene_names);

% 对于没有列名的文件()
weight_matrix = build_weight_matrix_from_tsv('inferred_network-K5-hESC.txt', gene_names, ...
    'has_header', false);


% 方法2：文件没有列名
% weight_matrix = build_weight_matrix_from_tsv(tsv_file, gene_names, ...
%     'has_header', false);

% 方法3：指定处理重复项的方式
% weight_matrix = build_weight_matrix_from_tsv(tsv_file, gene_names, ...
%     'handle_duplicates', 'average', 'verbose', true);

% 静默模式（不显示详细信息）
% weight_matrix = build_weight_matrix_from_tsv(tsv_file, gene_names, ...
%     'verbose', false);

% 保留自环且不使矩阵对称
% weight_matrix = build_weight_matrix_from_tsv(tsv_file, gene_names, ...
%     'skip_self_loops', false, ...
%     'symmetrize', false);

% 可视化权重矩阵
visualize_weight_matrix(weight_matrix, gene_names, ...
    'title', 'Gene Regulatory Network Weight Matrix', ...
    'colormap', 'hot', ...
    'show_values', false);


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 保存权重矩阵
save('weight_matrix-k5-hESC.mat', 'weight_matrix', 'gene_names', '-v7.3');
fprintf('Weight matrix saved to weight_matrix.mat\n');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% 显示一些额外的信息
fprintf('\n=== Additional Information ===\n');
fprintf('Number of self-regulations (diagonal): %d\n', nnz(diag(weight_matrix)));
fprintf('Number of regulatory edges: %d\n', nnz(weight_matrix) - nnz(diag(weight_matrix)));

% 找出权重最高的调控关系
[max_weight, max_idx] = max(weight_matrix(:));
[row, col] = ind2sub(size(weight_matrix), max_idx);
fprintf('Strongest regulatory relationship: %s -> %s (weight: %.4f)\n', ...
    gene_names{row}, gene_names{col}, max_weight);
end

% 运行示例（取消注释下一行来运行）
example_usage();




