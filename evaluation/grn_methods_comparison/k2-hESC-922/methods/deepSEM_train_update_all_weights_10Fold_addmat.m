% run_deepSEM_batch_singlefile.m
% 单文件版：对一个文件夹下的所有 .mat 掩码逐个运行 deepSEM 训练并保存结果
% - 支持 Excel 第一行/第一列为样本名/基因名
% - 将 all_train_labels_mats 中 -1 -> 1
% - 避免在 dlarray 上调用 nnz（预计算 n_sel）
% - 数据检查、可选填充 NaN、梯度裁剪、Adam、fix_valid 支持
% 直接运行此脚本即可开始批处理。

clear; clc; close all;

%% ========== 用户可配置部分 ==========
K = 8;
dataset = 'hESC';
script_dir = fileparts(mfilename('fullpath'));
cfg_file = fullfile(script_dir, 'train_config.mat');
if ~isfile(cfg_file)
    cfg_file = fullfile(script_dir, 'mesc_train_config.mat');
end
if isfile(cfg_file)
    S = load(cfg_file);
    if isfield(S, 'K'), K = S.K; end
    if isfield(S, 'dataset'), dataset = S.dataset; end
    delete(cfg_file);
end
repo_root = fileparts(fileparts(fileparts(fileparts(script_dir))));  % methods -> k2-hESC-922 -> grn_methods_comparison -> evaluation -> repo root
datasets_dir = fullfile(script_dir, '..', 'datasets');
if strcmpi(dataset, 'mESC')
    data_file = fullfile(repo_root, '3.Build a gene network', sprintf('mESC-k%d.xlsx', K));
elseif contains(dataset, 'GM')
    data_file = fullfile(repo_root, '3.Build a gene network', sprintf('%s-k%d.xlsx', dataset, K));
else
    data_file = fullfile(repo_root, '3.Build a gene network', sprintf('%d.xlsx', K));
end
mat_folder = datasets_dir;
out_folder = fullfile(script_dir, 'DEEPSEM');

ensure_expression_xlsx(K, dataset, datasets_dir, data_file);

% 训练超参（可调）
params.numRepeats = 5;      % 每折重复次数
params.epochs = 50;         % 快速训练（与原始设置一致）
params.lr = 1e-4;           % 学习率
params.lambda_mask = 1e-4;  % mask 内 L2 正则强度
params.gamma_all = 1e-6;    % 全局 L2 正则强度
params.fix_valid = false;
params.fix_valid_value = 1;
params.rng_base_seed = 2025;

% 稳定性/调试参数
params.init_scale = 0.001;
params.grad_clip_threshold = 1e3;
params.auto_fill_NaN = true;            % 若 Excel 含 NaN，设置 true 会自动填充
params.fill_NaN_with_column_mean = true;% 若 auto_fill_NaN true，使用列均值填充

% 其它
if ~exist(out_folder,'dir'), mkdir(out_folder); end

%% ========== 列出 k2 train_labels .mat 并批量运行 ==========
label_pattern = sprintf('train_labels-k%d-%s-seed-*.mat', K, dataset);
all_files = dir(fullfile(mat_folder, label_pattern));
if isempty(all_files)
    error('No k%d train_labels .mat files found in %s', K, mat_folder);
end

% 只保留 10 个目标 seed，并规范输出文件名
seed_file = fullfile(script_dir, '..', 'results', sprintf('%s_k%d_seeds.txt', dataset, K));
if isfile(seed_file)
    txt = strtrim(splitlines(fileread(seed_file)));
    target_seeds = cellfun(@str2double, txt);
else
    target_seeds = [1212153040, 1102357680, 983260668, 701838053, 1912642286, ...
                    1477396153, 1953925699, 1861835860, 210883051, 215962348];
end
files = struct('name', {}, 'seed', {}, 'out_name', {});
for i = 1:numel(all_files)
    seed_match = regexp(all_files(i).name, '(?<=seed-)\d+', 'match', 'once');
    if isempty(seed_match), continue; end
    seed_val = str2double(seed_match);
    if ~ismember(seed_val, target_seeds), continue; end
    idx = numel(files) + 1;
    files(idx).name = all_files(i).name; %#ok<SAGROW>
    files(idx).seed = seed_val;
    files(idx).out_name = sprintf('deepsem_results_train_labels-k%d-%s-seed-%d.mat', K, dataset, seed_val);
end
if isempty(files)
    error('No matching k%d train_labels files for target seeds in %s', K, mat_folder);
end
[~, ord] = sort([files.seed]);
files = files(ord);

fprintf('Found %d k%d train_labels files in %s\n', numel(files), K, mat_folder);
fprintf('Expression data: %s\n', data_file);
fprintf('Results will be saved to %s\n\n', out_folder);

% 遍历每个 mat 文件
for k = 1:numel(files)
    mat_path = fullfile(mat_folder, files(k).name);
    out_mat = fullfile(out_folder, files(k).out_name);
    fprintf('=== Processing (%d/%d): %s ===\n', k, numel(files), files(k).name);
    try
        % 调用主处理（在本文件中定义）
        [maprho_cell, W_all, history_all, gene_names, sample_names, train_masks, valid_pairs] = deepSEM_train_for_mat_singlefile(data_file, mat_path, out_mat, params);
        fprintf('Saved: %s\n\n', out_mat);
    catch ME
        fprintf('Error processing %s: %s\n\n', files(k).name, ME.message);
        % continue 下一个文件
    end
end

fprintf('Batch finished. Check results in %s\n', out_folder);

%% ========== 从 prewavelet 导出 DeepSEM 表达矩阵 Excel ==========
function ensure_expression_xlsx(K, dataset, datasets_dir, data_file)
    if isfile(data_file)
        return;
    end
    mat_file = fullfile(datasets_dir, sprintf('prewavelet-k%d-%s.mat', K, dataset));
    if ~isfile(mat_file)
        error('Expression Excel not found (%s) and prewavelet file missing: %s', data_file, mat_file);
    end
    S = load(mat_file, 'Rec_time', 'name');
    X = S.Rec_time;
    gene_names = S.name;
    if ~iscell(gene_names)
        gene_names = cellstr(gene_names);
    end
    gene_names = cellfun(@(g) strtrim(char(g)), gene_names(:), 'UniformOutput', false);
    sample_names = arrayfun(@num2str, 1:size(X, 2), 'UniformOutput', false);
    out_dir = fileparts(data_file);
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end
    T = array2table(X, 'RowNames', gene_names, 'VariableNames', sample_names);
    writetable(T, data_file, 'WriteRowNames', true);
    fprintf('Created expression Excel from %s -> %s (%d genes x %d samples)\n', ...
        mat_file, data_file, size(X, 1), size(X, 2));
end

%% ========== 本文件内函数：对单个 mat 运行训练并保存结果 ==========
function [maprho_cell, W_all, history_all, gene_names, sample_names, train_masks, valid_pairs] = deepSEM_train_for_mat_singlefile(data_file, mat_labels_file, output_mat, params)
    % 读取 Excel（支持首行/首列标签）、读取 mat 掩码、训练并保存结果
    % 返回训练产物并保存 output_mat

    % --------- 读取表达数据（readcell, 处理标签） ----------
    if ~isfile(data_file)
        error('Expression file not found: %s', data_file);
    end
    raw = readcell(data_file);
    [Rraw, Craw] = size(raw);
    if Rraw < 2 || Craw < 2, error('Excel file too small or unexpected format.'); end

    % 样本名
    sample_names_raw = raw(1, 2:Craw);
    sample_names = cell(1, numel(sample_names_raw));
    for ii = 1:numel(sample_names_raw)
        v = sample_names_raw{ii};
        if ismissing(v), sample_names{ii} = sprintf('s%d',ii);
        elseif isnumeric(v), sample_names{ii} = num2str(v);
        else sample_names{ii} = char(v); end
    end

    % 基因名
    gene_names_raw = raw(2:Rraw, 1);
    gene_names = cell(size(gene_names_raw));
    for ii = 1:numel(gene_names_raw)
        v = gene_names_raw{ii};
        if ismissing(v), gene_names{ii} = sprintf('g%d',ii);
        elseif isnumeric(v), gene_names{ii} = num2str(v);
        else gene_names{ii} = char(v); end
    end

    % 数值区
    data_cells = raw(2:Rraw, 2:Craw);
    G = size(data_cells,1);
    S = size(data_cells,2);
    X = nan(G,S);
    for i = 1:G
        for j = 1:S
            v = data_cells{i,j};
            if isempty(v)
                X(i,j) = NaN;
            elseif isnumeric(v)
                X(i,j) = double(v);
            else
                tmp = str2double(v);
                if ~isnan(tmp)
                    X(i,j) = tmp;
                else
                    try
                        s = strtrim(char(v));
                        X(i,j) = str2double(s);
                    catch
                        X(i,j) = NaN;
                    end
                end
            end
        end
    end

    fprintf('Expression X shape: G=%d, S=%d\n', size(X,1), size(X,2));

    % 检查并填充 NaN/Inf（根据 params）
    if any(isnan(X(:))) || any(isinf(X(:)))
        if params.auto_fill_NaN
            fprintf('Warning: X contains NaN/Inf. Auto-filling.\n');
            if params.fill_NaN_with_column_mean
                for j = 1:size(X,2)
                    col = X(:,j);
                    nan_idx = isnan(col) | isinf(col);
                    if all(nan_idx), col(:)=0;
                    else col(nan_idx) = mean(col(~nan_idx)); end
                    X(:,j) = col;
                end
            else
                X(isnan(X) | isinf(X)) = 0;
            end
        else
            error('Input X contains NaN/Inf. Set params.auto_fill_NaN=true or clean Excel.');
        end
    end

    % --------- 读取 mat labels 并处理 -1->1 ----------
    if ~isfile(mat_labels_file)
        error('Mat labels file not found: %s', mat_labels_file);
    end
    vars = load(mat_labels_file);
    if isfield(vars, 'all_train_labels_mats')
        all_train_labels_mats = vars.all_train_labels_mats;
    else
        cand = {'all_train_labels_mats','all_train_labels','train_labels','all_train_labels'};
        found=false;
        for t=1:numel(cand)
            if isfield(vars,cand{t}), all_train_labels_mats = vars.(cand{t}); found=true; break; end
        end
        if ~found, error('No suitable train labels variable found in %s', mat_labels_file); end
    end

    % -1 -> 1 替换（兼容 numeric / cell）
    if isnumeric(all_train_labels_mats)
        try, all_train_labels_mats(all_train_labels_mats == -1) = 1; catch; end
    elseif iscell(all_train_labels_mats)
        for ii=1:numel(all_train_labels_mats)
            try
                tmp = double(all_train_labels_mats{ii});
                tmp(tmp == -1) = 1;
                all_train_labels_mats{ii} = tmp;
            catch
                warning('Could not convert mask %d for -1->1 replacement.', ii);
            end
        end
    else
        try, all_train_labels_mats(all_train_labels_mats == -1) = 1; catch; end
    end

    % 确保为 cell（若为 3D 数组也会转换）
    if ~iscell(all_train_labels_mats)
        if isnumeric(all_train_labels_mats) && ndims(all_train_labels_mats) >= 3
            sz = size(all_train_labels_mats);
            if sz(1) == 3 && sz(2) == sz(3)
                tmp = cell(3,1);
                for i = 1:3, tmp{i} = double(squeeze(all_train_labels_mats(i,:,:))); end
                all_train_labels_mats = tmp;
            else
                tmp = cell(sz(3),1);
                for i = 1:sz(3), tmp{i} = double(all_train_labels_mats(:,:,i)); end
                all_train_labels_mats = tmp;
            end
        else
            tmp = cell(3,1);
            for i = 1:3, tmp{i} = double(all_train_labels_mats); end
            all_train_labels_mats = tmp;
        end
    end
    if numel(all_train_labels_mats) < 3
        first = all_train_labels_mats{1};
        for i = numel(all_train_labels_mats)+1:3, all_train_labels_mats{i} = first; end
    end

    % 转成 logical masks，调整尺寸如需
    train_masks = cell(3,1);
    for k = 1:3
        mask_k = double(all_train_labels_mats{k});
        if ~isequal(size(mask_k), [G, G])
            M = zeros(G,G); rr = min(size(mask_k,1),G); cc = min(size(mask_k,2),G);
            M(1:rr,1:cc) = mask_k(1:rr,1:cc); mask_k = M;
        end
        train_masks{k} = logical(mask_k ~= 0);
        fprintf('Loaded mask %d: total masked edges = %d\n', k, nnz(train_masks{k}));
    end

    % validated edges 可选读取
    valid_pairs = [];
    if isfield(vars,'validated_edges'), valid_pairs = vars.validated_edges;
    elseif isfield(vars,'valid_pairs'), valid_pairs = vars.valid_pairs; end
    if ~isempty(valid_pairs), fprintf('Found validated edges: %d\n', size(valid_pairs,1)); end

    % --------- 主训练循环（fold 1..3） ----------
    numRepeats = params.numRepeats;
    maprho_cell = cell(3,1); W_all = cell(3,1); history_all = cell(3,1);

    for fold = 1:3
        fprintf('\n=== Fold %d / 3 ===\n', fold);
        train_mask = train_masks{fold};

        % 若 fix_valid，要从 train_mask 中移除 validated edges（不训练）
        if params.fix_valid && ~isempty(valid_pairs)
            for r = 1:size(valid_pairs,1)
                i = valid_pairs(r,1); j = valid_pairs(r,2);
                if i>=1 && i<=G && j>=1 && j<=G, train_mask(i,j) = false; end
            end
        end

        % 预计算 row_mask，计算 n_sel（scalar）
        mask_mat_local = double(train_mask);
        row_mask_vec = any(mask_mat_local, 2);
        n_supervised_rows = sum(row_mask_vec);
        fprintf(' Fold %d: supervised target rows = %d / %d\n', fold, n_supervised_rows, G);
        n_sel = n_supervised_rows * size(X,2); % 被监督元素数目

        W_all{fold} = cell(numRepeats,1);
        history_all{fold} = cell(numRepeats,1);

        for rep = 1:numRepeats
            seed = params.rng_base_seed + fold*1000 + rep;
            rng(seed);
            fprintf(' Fold %d - Rep %d: seed=%d\n', fold, rep, seed);

            [W_learned, history] = internal_train_single(X, train_mask, valid_pairs, params.epochs, params.lr, params.lambda_mask, params.gamma_all, params.fix_valid, params.fix_valid_value, seed, params.init_scale, params.grad_clip_threshold, row_mask_vec, n_sel);
            W_all{fold}{rep} = W_learned;
            history_all{fold}{rep} = history;
        end

        W_stack = cat(3, W_all{fold}{:});
        W_mean = mean(W_stack, 3);
        maprho_cell{fold} = abs(W_mean);
        fprintf(' Fold %d done. mean W computed.\n', fold);
    end

    % 保存（包含 train_masks 和 valid_pairs）
    save(output_mat, 'maprho_cell', 'W_all', 'history_all', 'gene_names', 'sample_names', 'train_masks', 'valid_pairs', '-v7.3');
    fprintf('Saved results to %s\n', output_mat);
end

%% ======= 内部训练函数（与之前实现一致） =======
function [W_num, history] = internal_train_single(X, train_mask, valid_pairs, epochs, lr, lambda_mask, gamma_all, fix_valid, fix_valid_value, seed, init_scale, grad_clip_threshold, row_mask_vec, n_sel)
    rng(seed);
    [G,S] = size(X);

    % 初始化 W
    W_num = init_scale * randn(G,G);

    % 若 fix_valid，初始化这些边为固定值
    if fix_valid && ~isempty(valid_pairs)
        for kk = 1:size(valid_pairs,1)
            i = valid_pairs(kk,1); j = valid_pairs(kk,2);
            if i>=1 && i<=G && j>=1 && j<=G, W_num(i,j) = fix_valid_value; end
        end
    end

    m = zeros(G,G);
    v = zeros(G,G);
    beta1 = 0.9; beta2 = 0.999; eps = 1e-8;
    t_adam = 0;
    history = zeros(epochs,1);

    % dlarray 版本
    Xdl = dlarray(X);
    mask_dl = dlarray(double(train_mask));
    row_mask_dl_pre = dlarray(double(row_mask_vec));

    for epoch = 1:epochs
        t_adam = t_adam + 1;
        Wdl = dlarray(W_num);

        try
            [loss, gradWdl] = dlfeval(@(W)local_modelLoss_masked(W, mask_dl, Xdl, row_mask_dl_pre, lambda_mask, gamma_all, n_sel), Wdl);
        catch ME
            warning('dlfeval error at epoch %d: %s', epoch, ME.message);
            rethrow(ME);
        end

        gradW = gather(extractdata(gradWdl));

        if any(isnan(gradW(:))) || any(isinf(gradW(:)))
            warning('gradW contains NaN/Inf at epoch %d. Stopping.', epoch);
            break;
        end

        % 梯度裁剪
        grad_norm = norm(gradW(:));
        if grad_norm > grad_clip_threshold
            gradW = gradW * (grad_clip_threshold / grad_norm);
        end

        % 若 fix_valid，把对应梯度置零
        if fix_valid && ~isempty(valid_pairs)
            for kk = 1:size(valid_pairs,1)
                i = valid_pairs(kk,1); j = valid_pairs(kk,2);
                if i>=1 && i<=G && j>=1 && j<=G, gradW(i,j) = 0; end
            end
        end

        % Adam update
        m = beta1 .* m + (1 - beta1) .* gradW;
        v = beta2 .* v + (1 - beta2) .* (gradW.^2);
        m_hat = m ./ (1 - beta1^t_adam);
        v_hat = v ./ (1 - beta2^t_adam);
        W_num = W_num - lr .* (m_hat ./ (sqrt(v_hat) + eps));

        % restore fixed values to avoid drift
        if fix_valid && ~isempty(valid_pairs)
            for kk = 1:size(valid_pairs,1)
                i = valid_pairs(kk,1); j = valid_pairs(kk,2);
                if i>=1 && i<=G && j>=1 && j<=G, W_num(i,j) = fix_valid_value; end
            end
        end

        if any(isnan(W_num(:))) || any(isinf(W_num(:)))
            warning('W_num became NaN/Inf at epoch %d. Stopping.', epoch);
            break;
        end

        history(epoch) = gather(extractdata(loss));
        if mod(epoch, max(1,ceil(epochs/8)))==0 || epoch==1
            fprintf('  epoch %d/%d  loss=%.6e  grad_norm=%.6e\n', epoch, epochs, history(epoch), grad_norm);
        end
    end
end

%% ======= 本地 loss（在 dlfeval 中调用） =======
function [loss, gradW] = local_modelLoss_masked(Wdl_local, mask_dl_local, Xdl_local, row_mask_dl_local, lambda_local, gamma_all, n_sel_local)
    W_full = Wdl_local;
    Z = W_full * Xdl_local;
    Xhat = max(Z, 0);

    S = size(Xdl_local, 2);
    row_mask_mat = repmat(row_mask_dl_local, 1, S);

    if n_sel_local == 0
        recon = dlarray(0.0);
    else
        tmp = ((Xhat - Xdl_local) .* row_mask_mat).^2;
        recon = 0.5 * sum(tmp, 'all') / double(n_sel_local);
    end

    reg_mask = 0.5 * lambda_local * sum((Wdl_local .* mask_dl_local).^2, 'all');
    reg_all  = 0.5 * gamma_all  * sum((Wdl_local).^2, 'all');

    loss = recon + reg_mask + reg_all;
    gradW = dlgradient(loss, Wdl_local);
end
