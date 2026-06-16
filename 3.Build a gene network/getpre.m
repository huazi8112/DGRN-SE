clear all
load('t_wavelet-hESC.mat');  % Load tnew.mat file
load('kmeans_wavelet-hESC.mat');  % Load kmeansnew.mat file

% Cluster k
k=1;

% Append clusterIndices as new column to t_data
new_data = [t_data, clusterIndices];

% Extract rows where last column equals k
rows_with_1 = new_data(new_data(:, end) == k, :);
t_data=rows_with_1(:,1:size(rows_with_1,2)-1);

% Read Excel file
filename = 'hESC-averaged_final_adj-k1.xlsx';
[maprho, ~, ~] = xlsread(filename);

% Find indices where last column equals k
indices_with_1 = find(new_data(:, end) == k);

% Get corresponding gene names
name = point(indices_with_1, :);
Rec_time=t_data;
save prewavelet-k1-hESC Rec_time maprho name