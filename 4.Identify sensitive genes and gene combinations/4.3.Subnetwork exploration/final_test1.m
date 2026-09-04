function final_test1()
clear; clc;

% Batch sensitive-gene screening for noGAE prior thresholds 0.4-0.8.
% For each prior, automatically search h_threshold in
% find(mean(H_point_value,2) < h_threshold) so that:
%   1) final connected gene count is in [3, 6];
%   2) gene count is as small as possible;
%   3) for the chosen count, use the smallest valid h_threshold.

prior_thresholds = 0.4:0.1:0.8;
min_genes = 3;
max_genes = 6;

summary_rows = cell(numel(prior_thresholds), 1);
all_results = cell(numel(prior_thresholds), 1);
count_sequence = zeros(numel(prior_thresholds), 1);

for idx = 1:numel(prior_thresholds)
    prior_thr = prior_thresholds(idx);
    prior_tag = sprintf('%.1f', prior_thr);

    add_file = sprintf('adduwaveletk1-500-(all)-hESC-noGAE-%s.mat', prior_tag);
    pre_file = sprintf('prewavelet-k1-hESC-noGAE-%s.mat', prior_tag);
    if ~isfile(add_file) || ~isfile(pre_file)
        error('Missing input files for prior threshold %s', prior_tag);
    end

    S_add = load(add_file, 'H_point_value');
    S_pre = load(pre_file, 'name', 'maprho', 'Rec_time');

    H_point_value = S_add.H_point_value;
    gene_names = S_pre.name;
    maprho = S_pre.maprho;
    Rec_time = S_pre.Rec_time;

    gene_opts = build_gene_options( ...
        H_point_value, gene_names, maprho, Rec_time, min_genes, max_genes);

    if isempty(gene_opts)
        error('No valid H threshold for prior %s with gene count in [%d, %d].', ...
            prior_tag, min_genes, max_genes);
    end

    choice = select_min_gene_count(gene_opts);
    count_sequence(idx) = choice.gene_count;

    result = struct();
    result.prior_threshold = prior_thr;
    result.h_threshold = choice.h_threshold;
    result.gene_count = choice.gene_count;
    result.new_point = choice.new_point;
    result.new_name = choice.new_name;
    result.new_maprho = choice.new_maprho;
    result.new_Rectime = choice.new_Rectime;
    result.H_point_value = H_point_value;

    out_mat = sprintf('sensitive_genes_noGAE-%s.mat', prior_tag);
    save(out_mat, '-struct', 'result', '-v7.3');
    all_results{idx} = result;

    gene_list = strjoin(cellstr(result.new_name), '; ');
    summary_rows{idx} = table(prior_thr, choice.h_threshold, choice.gene_count, string(gene_list), ...
        'VariableNames', {'prior_threshold', 'h_threshold', 'gene_count', 'new_name'});

    fprintf('prior=%s | h_threshold=%.6g | genes=%d | %s\n', ...
        prior_tag, choice.h_threshold, choice.gene_count, gene_list);
end

summary_table = vertcat(summary_rows{:});
writetable(summary_table, 'sensitive_genes_noGAE_summary.csv');
save('sensitive_genes_noGAE_all.mat', 'all_results', 'summary_table', 'count_sequence', '-v7.3');

fprintf('\nCount sequence across priors: %s\n', mat2str(count_sequence'));
fprintf('Saved per-threshold mats: sensitive_genes_noGAE-0.4.mat ... 0.8.mat\n');
fprintf('Saved summary: sensitive_genes_noGAE_summary.csv\n');
fprintf('Saved combined: sensitive_genes_noGAE_all.mat\n');
end

function choice = select_min_gene_count(gene_opts)
    counts = double([gene_opts.gene_count]);
    thresholds = [gene_opts.h_threshold];
    [~, order] = sortrows([counts(:), thresholds(:)], [1, 2]);
    choice = gene_opts(order(1));
end
