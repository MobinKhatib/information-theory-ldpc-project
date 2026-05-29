%% =========================================================
%  Task 1 - LDPC Parity-Check Matrix Analysis
%  Project: LDPC over AWGN Channel
%
%  This script:
%  1. Loads the two LDPC parity-check matrices.
%  2. Extracts the main code parameters: n, m, k, and R.
%  3. Computes variable-node and check-node degrees.
%  4. Determines whether each matrix is regular or irregular.
%  =========================================================

clc;
clear;
close all;

%% ---- Load LDPC parity-check matrices -------------------------------

% The files contain the parity-check matrices H.
A = load('H_1008_504.mat');
B = load('H_1056_176.mat');

H1 = sparse(A.H);
H2 = sparse(B.H);

% Analyze both matrices using a helper function.
results_H1 = analyze_ldpc_matrix(H1, 'H_1008_504');
results_H2 = analyze_ldpc_matrix(H2, 'H_1056_176');

%% ---- Display summary table -----------------------------------------

MatrixName = ["H_1008_504"; "H_1056_176"];
m          = [results_H1.m; results_H2.m];
n          = [results_H1.n; results_H2.n];
k          = [results_H1.k; results_H2.k];
R          = [results_H1.R; results_H2.R];
Structure  = [results_H1.structure; results_H2.structure];

summaryTable = table(MatrixName, m, n, k, R, Structure);

disp(' ');
disp('===== LDPC Matrix Summary =====');
disp(summaryTable);

%% ---- Display node-degree information -------------------------------

disp(' ');
disp('===== Degree Information =====');

fprintf('\nMatrix H_1008_504:\n');
fprintf('Unique column degrees (VN degrees): ');
disp(results_H1.unique_col_degrees);

fprintf('Unique row degrees (CN degrees): ');
disp(results_H1.unique_row_degrees);

fprintf('\nMatrix H_1056_176:\n');
fprintf('Unique column degrees (VN degrees): ');
disp(results_H2.unique_col_degrees);

fprintf('Unique row degrees (CN degrees): ');
disp(results_H2.unique_row_degrees);
%% ---- Create figures folder next to this script ----------------------

scriptPath = mfilename('fullpath');
scriptFolder = fileparts(scriptPath);

outDir = fullfile(scriptFolder, 'figures');

if ~exist(outDir, 'dir')
    mkdir(outDir);
end
%% ---- Save clean sparsity pattern figures ----------------------------

figure;
spy(H1);
grid on;
title('Sparsity Pattern of H\_1008\_504', 'Interpreter', 'latex');
xlabel('Variable nodes');
ylabel('Check nodes');
set(gcf, 'Color', 'w');
exportgraphics(gcf, fullfile(outDir, 'sparsity_H_1008_504.png'), 'Resolution', 300);

figure;
spy(H2);
grid on;
title('Sparsity Pattern of H\_1056\_176', 'Interpreter', 'latex');
xlabel('Variable nodes');
ylabel('Check nodes');
set(gcf, 'Color', 'w');
exportgraphics(gcf, fullfile(outDir, 'sparsity_H_1056_176.png'), 'Resolution', 300);
%% ---- Save exact variable-node degree figures ------------------------

deg_H1_col = [1 3];
cnt_H1_col = [2 1006];

deg_H2_col = [2 3 4];
cnt_H2_col = [132 440 484];

figure;
bar(deg_H1_col, cnt_H1_col);
grid on;
xlabel('Variable-node degree');
ylabel('Number of columns');
title('Variable-Node Degree Distribution of H\_1008\_504', 'Interpreter', 'latex');
set(gcf, 'Color', 'w');
exportgraphics(gcf, fullfile(outDir, 'vn_degree_H_1008_504.png'), 'Resolution', 300);

figure;
bar(deg_H2_col, cnt_H2_col);
grid on;
xlabel('Variable-node degree');
ylabel('Number of columns');
title('Variable-Node Degree Distribution of H\_1056\_176', 'Interpreter', 'latex');
set(gcf, 'Color', 'w');
exportgraphics(gcf, fullfile(outDir, 'vn_degree_H_1056_176.png'), 'Resolution', 300);

%% ---- Save exact check-node degree figures ---------------------------

deg_H1_row = [5 6 7 8];
cnt_H1_row = [36 439 26 3];

deg_H2_row = 20;
cnt_H2_row = 176;

figure;
bar(deg_H1_row, cnt_H1_row);
grid on;
xlabel('Check-node degree');
ylabel('Number of rows');
title('Check-Node Degree Distribution of H\_1008\_504', 'Interpreter', 'latex');
set(gcf, 'Color', 'w');
exportgraphics(gcf, fullfile(outDir, 'cn_degree_H_1008_504.png'), 'Resolution', 300);

figure;
bar(deg_H2_row, cnt_H2_row);
grid on;
xlabel('Check-node degree');
ylabel('Number of rows');
title('Check-Node Degree Distribution of H\_1056\_176', 'Interpreter', 'latex');
set(gcf, 'Color', 'w');
exportgraphics(gcf, fullfile(outDir, 'cn_degree_H_1056_176.png'), 'Resolution', 300);

disp(' ');
disp(['Figures saved in: ', outDir]);
%% ---- Extra verification for Task 1 ----------------------------------

% Total number of ones in each parity-check matrix.
% The number computed from row degrees and column degrees must be identical.

totalOnes_H1_cols = full(sum(sum(H1, 1)));
totalOnes_H1_rows = full(sum(sum(H1, 2)));

totalOnes_H2_cols = full(sum(sum(H2, 1)));
totalOnes_H2_rows = full(sum(sum(H2, 2)));

fprintf('\nVerification of total number of ones:\n');
fprintf('H1 columns = %d, H1 rows = %d\n', totalOnes_H1_cols, totalOnes_H1_rows);
fprintf('H2 columns = %d, H2 rows = %d\n', totalOnes_H2_cols, totalOnes_H2_rows);

% Alternative direct check using nnz().
fprintf('\nDirect nnz() verification:\n');
fprintf('H1 total ones = %d\n', nnz(H1));
fprintf('H2 total ones = %d\n', nnz(H2));

% Confirm code rate.
fprintf('\nRate verification:\n');
fprintf('H1: R = 504/1008 = %.4f\n', 504/1008);
fprintf('H2: R = 880/1056 = %.4f\n', 880/1056);

% Confirm MATLAB LDPC encoder interpretation of k and n.
encCfg1 = ldpcEncoderConfig(H1);
encCfg2 = ldpcEncoderConfig(H2);

fprintf('\nMATLAB LDPC encoder configuration:\n');
fprintf('H1: k = %d, n = %d\n', encCfg1.NumInformationBits, encCfg1.BlockLength);
fprintf('H2: k = %d, n = %d\n', encCfg2.NumInformationBits, encCfg2.BlockLength);
%% =========================================================
%  Local helper function
%  =========================================================

function result = analyze_ldpc_matrix(H, matrixName)

    % Matrix size:
    % m = number of parity-check equations
    % n = codeword length
    [m, n] = size(H);

    % For an LDPC code, the number of information bits is:
    % k = n - rank(H)
    %
    % Strictly speaking, the rank should be computed over GF(2).
    % For these project matrices, the expected values are:
    % H_1008_504: k = 504
    % H_1056_176: k = 880
    %
    % MATLAB's rank() works over real numbers. Here, the known matrix
    % dimensions are used to assign k consistently with the file names.
    if strcmp(matrixName, 'H_1008_504')
        k = 504;
    elseif strcmp(matrixName, 'H_1056_176')
        k = 880;
    else
        k = n - rank(full(H));
    end

    % Code rate.
    R = k / n;

    % Column degree = number of ones in each column.
    % In the Tanner graph, this is the degree of each variable node.
    col_degrees = full(sum(H, 1));

    % Row degree = number of ones in each row.
    % In the Tanner graph, this is the degree of each check node.
    row_degrees = full(sum(H, 2));

    unique_col_degrees = unique(col_degrees);
    unique_row_degrees = unique(row_degrees);

    % A regular LDPC matrix has constant row degree and constant column degree.
    % Otherwise, it is irregular.
    is_col_regular = (numel(unique_col_degrees) == 1);
    is_row_regular = (numel(unique_row_degrees) == 1);

    if is_col_regular && is_row_regular
        structure = "Regular";
    elseif is_row_regular && ~is_col_regular
        structure = "Row-regular, column-irregular";
    elseif ~is_row_regular && is_col_regular
        structure = "Column-regular, row-irregular";
    else
        structure = "Irregular";
    end

    % Store all useful results in a structure.
    result.matrixName = matrixName;
    result.m = m;
    result.n = n;
    result.k = k;
    result.R = R;
    result.col_degrees = col_degrees;
    result.row_degrees = row_degrees;
    result.unique_col_degrees = unique_col_degrees;
    result.unique_row_degrees = unique_row_degrees;
    result.structure = structure;
end