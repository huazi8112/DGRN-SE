% Ablation 1 (v2): remove the GAE step AND the prior-network fusion.
%
% Same as ../getpre.m, except the adjacency matrix ("maprho" in the saved
% .mat) comes from GCNtest_no_GAE.py's pure correlation-only matrix
% (hESC-averaged_final_adj-k1-noGAE-noPrior-<threshold>.xlsx) instead of
% the GAE-trained hESC-averaged_final_adj-k1.xlsx.
%
% Sweeps the same 5 correlation thresholds as GCNtest_no_GAE.py and writes
% one prewavelet-k1-hESC-noGAE-<threshold>.mat per threshold (flat files,
% no subfolders).

clear all

load('../t_wavelet-hESC.mat');       % Load t_data, point
load('../kmeans_wavelet-hESC.mat');  % Load clusterIndices

k = 1;
thresholds = {'0.4', '0.5', '0.6', '0.7', '0.8'};

% Append clusterIndices as new column to t_data
new_data = [t_data, clusterIndices];

% Extract rows where last column equals k
rows_with_1 = new_data(new_data(:, end) == k, :);
t_data_k = rows_with_1(:, 1:size(rows_with_1, 2) - 1);

% Find indices where last column equals k
indices_with_1 = find(new_data(:, end) == k);
name = point(indices_with_1, :);
Rec_time = t_data_k;

for idx = 1:length(thresholds)
    t = thresholds{idx};
    filename = sprintf('hESC-averaged_final_adj-k1-noGAE-noPrior-%s.xlsx', t);

    [maprho, ~, ~] = xlsread(filename);

    outname = sprintf('prewavelet-k1-hESC-noGAE-%s.mat', t);
    save(outname, 'Rec_time', 'maprho', 'name');
    fprintf('Saved %s (n=%d genes, edges=%d)\n', outname, size(Rec_time, 1), sum(maprho(:)));
end
