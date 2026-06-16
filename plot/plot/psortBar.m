load final_result1_wavelet-500-(0.45)-hESC-merge.mat;

% Get row indices meeting criteria
valid_rows = mean(C_plot_record, 2) < 0.01;
p = C_plot_record(valid_rows, :);
C = C_record(valid_rows, :);  % Get corresponding C_record rows

% Auto-generate combination labels
label = cell(size(C, 1), 1);  % Initialize label array
for i = 1:size(C, 1)
    % Extract first 5 columns and filter positive values
    comb_indices = C(i, 1:5);
    comb_indices = comb_indices(comb_indices > 0);
    
    % Remove duplicates, sort and get gene names
    [unique_indices, ~] = unique(comb_indices, 'stable');
    sorted_indices = sort(unique_indices);
    gene_comb = new_name(sorted_indices);
    
    % Generate hyphen-separated label
    label{i} = strjoin(gene_comb, '-');
end

% Ensure labels are row vector
label = label';

% Plot bar chart
BarHPlot(mean(p, 2)', 1:length(label), label, 'pbar1');
%%
load final_result_wavelet-(3e-9)-mESC-merge.mat
p2 = C_plot_record(mean(C_plot_record,2)<0.01,:);
label2 = {'Dab2','Gm28439','Rhox5-Dab2','Dab2-Gm28439','Rhox5-Dab2-Gm28439'};
% label2 = {'PCLAF','F630028O10RIK','FCGR2B-PCLAF','PCLAF-F630028O10RIK','FCGR2B-PCLAF-F630028O10RIK'};
BarHPlot(mean(p2,2)',1:length(label2),label2,'pbar2')