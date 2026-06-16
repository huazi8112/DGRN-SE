clear all

% Read data table
data = readtable('500_ChIP-seq_hESC-ExpressionData.csv', 'Delimiter', ',');

% Extract gene names (assuming first column contains gene names)
gene_names = data{:, 1};
point = gene_names;

% Extract numeric data columns
numeric_data = data(:, vartype('numeric'));
data_array = table2array(numeric_data);
result = data_array;

% Data preprocessing
data_r = p_data(result);

% Filter low-expression genes (mean <= 1)
index_0 = mean(data_r, 2) <= 1;
data_r(index_0, :) = [];
point(index_0) = [];

% Remove ERCC genes
index_ercc = startsWith(point, 'ERCC');
data_r(index_ercc, :) = [];
point(index_ercc) = [];

% Detect stable intervals
time = detectStableInterval(data_r);
[m, n] = size(data_r);
window_size = 5;
processed_result = data_r;

% Process unstable intervals
if time(1) == 0
    data_temp = p_data(data_r(:, 1:4));
    processed_result(:, 1:4)=data_temp;
end

for k = 2:size(time,2)
    col1 = k * 2 -1;  
    col2 = col1 + 3;
    if time(k) == 0
        data_temp = p_data(data_r(:, col1-2:col2));
        processed_result(:, col1:col2)=data_temp(:,3:end);
    end
end

% Log transform
processed_result = 10 * log(1 + processed_result);

% Interpolate data (5x)
processed_resultnew = zeros(size(processed_result, 1), size(processed_result, 2)*5);
for i = 1:size(processed_result, 1)
    current_row = processed_result(i, :);
    original_x = 1:size(processed_result, 2);
    target_x = linspace(1, size(processed_result, 2), size(processed_result, 2)*5);
    temp = interp1(original_x, current_row, target_x, 'linear');
    processed_resultnew(i, :) = temp;
end

% Randomly select 500 columns
t_data = processed_resultnew;
selectedColumns = sort(randperm(size(processed_result, 2)*5, 500));
t_data = t_data(:, selectedColumns);

% Save results
save t_wavelet-hESC-ori.mat t_data point

% Prepare Excel output
num_cols = size(t_data, 2);
output_data = cell(size(t_data, 1) + 1, num_cols + 1);
output_data{1, 1} = '';
output_data(1, 2:end) = num2cell(1:num_cols);
output_data(2:end, 1) = point;
output_data(2:end, 2:end) = num2cell(t_data);

% Write to Excel
%writecell(output_data, 'processed_data_numeric_labels_wavelet-hESC.xlsx');