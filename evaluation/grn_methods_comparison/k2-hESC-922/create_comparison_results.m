% 创建四种方法的性能对比Excel表格
% 汇总GCN, DEEPSEM, PPCOR, PIDC四种方法的平均性能指标

%% 自动从结果文件中读取四种方法的性能数据
fprintf('正在从结果文件中读取四种方法的性能数据...\n');

% 定义方法名称和对应的结果文件
methods = {'GCN', 'DEEPSEM', 'PPCOR', 'PIDC'};
result_files = {
    'results/hESC_k1_gcn_fixed_runs.mat',
    'results/hESC_k1_deepsem_fixed_runs.mat', 
    'results/hESC_k1_ppcor_fixed_runs.mat',
    'results/hESC_k1_pidc_fixed_runs.mat'
};

% 初始化结果数组
auroc_means = zeros(4,1);
auprc_means = zeros(4,1);
epr_means = zeros(4,1);
aupr_ratio_means = zeros(4,1);
auroc_stds = zeros(4,1);
auprc_stds = zeros(4,1);
epr_stds = zeros(4,1);
aupr_ratio_stds = zeros(4,1);

% 读取每种方法的结果
for i = 1:length(methods)
    method_name = methods{i};
    result_file = result_files{i};
    
    if exist(result_file, 'file')
        fprintf('正在读取 %s 方法结果: %s\n', method_name, result_file);
        data = load(result_file);
        
        if isfield(data, 'mean_vals') && isfield(data, 'std_vals')
            % mean_vals 和 std_vals 格式: [AUROC, AUPRC, EPR, AUPR_ratio]
            auroc_means(i) = data.mean_vals(1);
            auprc_means(i) = data.mean_vals(2);
            epr_means(i) = data.mean_vals(3);
            aupr_ratio_means(i) = data.mean_vals(4);
            
            auroc_stds(i) = data.std_vals(1);
            auprc_stds(i) = data.std_vals(2);
            epr_stds(i) = data.std_vals(3);
            aupr_ratio_stds(i) = data.std_vals(4);
            
            fprintf('  AUROC: %.4f ± %.4f\n', auroc_means(i), auroc_stds(i));
            fprintf('  AUPRC: %.4f ± %.4f\n', auprc_means(i), auprc_stds(i));
            fprintf('  EPR: %.4f ± %.4f\n', epr_means(i), epr_stds(i));
            fprintf('  AUPR-ratio: %.4f ± %.4f\n', aupr_ratio_means(i), aupr_ratio_stds(i));
        else
            warning('结果文件 %s 中缺少 mean_vals 或 std_vals 变量', result_file);
        end
    else
        warning('结果文件不存在: %s', result_file);
    end
    fprintf('\n');
end

% 为了保持向后兼容，创建单独的变量名
gcn_auroc_mean = auroc_means(1);
gcn_auprc_mean = auprc_means(1);
gcn_epr_mean = epr_means(1);
gcn_aupr_ratio_mean = aupr_ratio_means(1);

deepsem_auroc_mean = auroc_means(2);
deepsem_auprc_mean = auprc_means(2);
deepsem_epr_mean = epr_means(2);
deepsem_aupr_ratio_mean = aupr_ratio_means(2);

ppcor_auroc_mean = auroc_means(3);
ppcor_auprc_mean = auprc_means(3);
ppcor_epr_mean = epr_means(3);
ppcor_aupr_ratio_mean = aupr_ratio_means(3);

pidc_auroc_mean = auroc_means(4);
pidc_auprc_mean = auprc_means(4);
pidc_epr_mean = epr_means(4);
pidc_aupr_ratio_mean = aupr_ratio_means(4);

%% 创建对比表格
methods_names = {'GCN'; 'DEEPSEM'; 'PPCOR'; 'PIDC'};
auroc_values = [gcn_auroc_mean; deepsem_auroc_mean; ppcor_auroc_mean; pidc_auroc_mean];
auprc_values = [gcn_auprc_mean; deepsem_auprc_mean; ppcor_auprc_mean; pidc_auprc_mean];
epr_values = [gcn_epr_mean; deepsem_epr_mean; ppcor_epr_mean; pidc_epr_mean];
aupr_ratio_values = [gcn_aupr_ratio_mean; deepsem_aupr_ratio_mean; ppcor_aupr_ratio_mean; pidc_aupr_ratio_mean];

% 添加标准差信息
auroc_stds_values = auroc_stds;
auprc_stds_values = auprc_stds;
epr_stds_values = epr_stds;
aupr_ratio_stds_values = aupr_ratio_stds;

% 创建包含均值和标准差的表格
comparison_table = table(methods_names, auroc_values, auroc_stds_values, auprc_values, auprc_stds_values, ...
    epr_values, epr_stds_values, aupr_ratio_values, aupr_ratio_stds_values, ...
    'VariableNames', {'Method', 'AUROC_Mean', 'AUROC_Std', 'AUPRC_Mean', 'AUPRC_Std', ...
    'EPR_Mean', 'EPR_Std', 'AUPR_Ratio_Mean', 'AUPR_Ratio_Std'});

% 显示表格
fprintf('\n=== 四种方法性能对比结果（k5数据集）===\n');
disp(comparison_table);

% 保存为Excel文件
excel_filename = 'hESC_k5_methods_comparison.xlsx';
writetable(comparison_table, excel_filename, 'Sheet', 'Performance_Comparison');

fprintf('\n结果已保存到Excel文件: %s\n', excel_filename);

%% 创建更详细的汇总表格（包含均值±标准差格式）
summary_data = cell(4, 5);
for i = 1:4
    summary_data{i, 1} = methods_names{i};
    summary_data{i, 2} = sprintf('%.4f ± %.4f', auroc_values(i), auroc_stds_values(i));
    summary_data{i, 3} = sprintf('%.4f ± %.4f', auprc_values(i), auprc_stds_values(i));
    summary_data{i, 4} = sprintf('%.4f ± %.4f', epr_values(i), epr_stds_values(i));
    summary_data{i, 5} = sprintf('%.4f ± %.4f', aupr_ratio_values(i), aupr_ratio_stds_values(i));
end

summary_table = cell2table(summary_data, ...
    'VariableNames', {'Method', 'AUROC_Mean_Std', 'AUPRC_Mean_Std', 'EPR_Mean_Std', 'AUPR_Ratio_Mean_Std'});

% 保存汇总表格到Excel
writetable(summary_table, excel_filename, 'Sheet', 'Summary_with_Std');

%% 添加性能排序信息
fprintf('\n=== 性能排序（从高到低）===\n');

% AUROC排序
[~, auroc_rank] = sort(auroc_values, 'descend');
fprintf('AUROC排序:\n');
for i = 1:length(auroc_rank)
    fprintf('  %d. %s: %.4f\n', i, methods{auroc_rank(i)}, auroc_values(auroc_rank(i)));
end

% AUPRC排序
[~, auprc_rank] = sort(auprc_values, 'descend');
fprintf('\nAUPRC排序:\n');
for i = 1:length(auprc_rank)
    fprintf('  %d. %s: %.4f\n', i, methods{auprc_rank(i)}, auprc_values(auprc_rank(i)));
end

% EPR排序
[~, epr_rank] = sort(epr_values, 'descend');
fprintf('\nEPR排序:\n');
for i = 1:length(epr_rank)
    fprintf('  %d. %s: %.4f\n', i, methods{epr_rank(i)}, epr_values(epr_rank(i)));
end

% AUPR-ratio排序
[~, aupr_ratio_rank] = sort(aupr_ratio_values, 'descend');
fprintf('\nAUPR-ratio排序:\n');
for i = 1:length(aupr_ratio_rank)
    fprintf('  %d. %s: %.4f\n', i, methods{aupr_ratio_rank(i)}, aupr_ratio_values(aupr_ratio_rank(i)));
end

%% 创建包含排序信息的详细表格
ranking_info = cell(4,4);
for i = 1:4
    ranking_info{find(auroc_rank == i), 1} = i;
    ranking_info{find(auprc_rank == i), 2} = i;
    ranking_info{find(epr_rank == i), 3} = i;
    ranking_info{find(aupr_ratio_rank == i), 4} = i;
end

% 确保变量维度一致
methods_column = methods_names;  % 使用已定义的methods_names而不是methods
auroc_rank_vals = cell2mat(ranking_info(:,1));
auprc_rank_vals = cell2mat(ranking_info(:,2));
epr_rank_vals = cell2mat(ranking_info(:,3));
aupr_ratio_rank_vals = cell2mat(ranking_info(:,4));

detailed_table = table(methods_column, auroc_values, auroc_rank_vals, ...
    auprc_values, auprc_rank_vals, ...
    epr_values, epr_rank_vals, ...
    aupr_ratio_values, aupr_ratio_rank_vals, ...
    'VariableNames', {'Method', 'AUROC_Mean', 'AUROC_Rank', 'AUPRC_Mean', 'AUPRC_Rank', ...
    'EPR_Mean', 'EPR_Rank', 'AUPR_Ratio_Mean', 'AUPR_Ratio_Rank'});

% 保存详细表格到Excel
try
    writetable(detailed_table, excel_filename, 'Sheet', 'Detailed_Comparison');
    fprintf('\n详细对比结果（包含排序）已保存到Excel文件的"Detailed_Comparison"工作表\n');
catch ME
    warning('ComparisonResults:DetailedTableError', '保存详细表格时出错: %s', ME.message);
    fprintf('\n主要对比结果已成功保存到Excel文件\n');
end