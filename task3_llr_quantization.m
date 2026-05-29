%% =========================================================
%  Task 3 - LLR Quantization and Saturation
%
%  This script builds on Task 2.
%
%  From Task 2, we use:
%  1. 16-QAM transmission over AWGN.
%  2. Soft demodulation to compute LLRs.
%  3. Min-sum LDPC decoding.
%  4. BER as the performance metric.
%
%  New in Task 3:
%  1. The input LLRs are quantized using a finite number of bits.
%  2. For 5-bit LLRs, different saturation levels are tested.
%  3. A smaller number of bits is also tested to see the performance loss.
%
%  Important idea:
%  If Lsat is too small, large reliable LLRs are clipped too much.
%  If Lsat is too large, the quantization step becomes too coarse.
%  Therefore, an intermediate Lsat usually gives the best performance.
%  =========================================================

clc;
clear;
close all;

rng(11);

%% ---- Project folder and output folders ------------------------------

scriptPath = mfilename('fullpath');
scriptFolder = fileparts(scriptPath);

if isempty(scriptFolder)
    scriptFolder = pwd;
end

figDir = fullfile(scriptFolder, 'figures');
resDir = fullfile(scriptFolder, 'results');

if ~exist(figDir, 'dir')
    mkdir(figDir);
end

if ~exist(resDir, 'dir')
    mkdir(resDir);
end

%% ---- Load LDPC matrices ---------------------------------------------

A = load(fullfile(scriptFolder, 'H_1008_504.mat'));
B = load(fullfile(scriptFolder, 'H_1056_176.mat'));

H1 = sparse(A.H);
H2 = sparse(B.H);

%% ---- Simulation parameters ------------------------------------------

M = 16;
bitsPerSymbol = log2(M);

maxIter = 50;
alpha = 1.0;

% First run quick mode to check that everything works.
% For final report, change this to 'report'.
runMode = 'report';

switch lower(runMode)
    case 'quick'
        maxFrames = 60;
        targetErrors = 80;

    case 'report'
        maxFrames = 300;
        targetErrors = 200;

    otherwise
        error('Unknown runMode. Use quick or report.');
end

fprintf('\n===== Task 3 Simulation Settings =====\n');
fprintf('Mode              : %s\n', runMode);
fprintf('Modulation        : %d-QAM\n', M);
fprintf('Max iterations    : %d\n', maxIter);
fprintf('Max frames/SNR    : %d\n', maxFrames);
fprintf('Target errors/SNR : %d\n', targetErrors);

%% =========================================================
%  Part A - 5-bit LLRs with different saturation levels
%  =========================================================

% These Eb/N0 values are selected close to the waterfall regions found in Task 2.
EbN0_H1 = 4.5;     % H_1008_504, rate 1/2
EbN0_H2 = 7.0;     % H_1056_176, rate 5/6

llrBits = 5;

% LLR saturation levels to test.
LsatValues = [1 2 3 4 6 8 10 12];

berSat_H1 = zeros(size(LsatValues));
berSat_H2 = zeros(size(LsatValues));
errSat_H1 = zeros(size(LsatValues));
errSat_H2 = zeros(size(LsatValues));
bitsSat_H1 = zeros(size(LsatValues));
bitsSat_H2 = zeros(size(LsatValues));

fprintf('\n===== Part A: 5-bit LLR saturation sweep =====\n');

for i = 1:length(LsatValues)

    Lsat = LsatValues(i);

    [berSat_H1(i), errSat_H1(i), bitsSat_H1(i)] = simulate_ldpc_quantized_single_snr( ...
        H1, EbN0_H1, M, bitsPerSymbol, maxFrames, targetErrors, ...
        maxIter, alpha, llrBits, Lsat, 'H_1008_504');

    [berSat_H2(i), errSat_H2(i), bitsSat_H2(i)] = simulate_ldpc_quantized_single_snr( ...
        H2, EbN0_H2, M, bitsPerSymbol, maxFrames, targetErrors, ...
        maxIter, alpha, llrBits, Lsat, 'H_1056_176');
end

% Save saturation sweep results.
SatTable = table( ...
    LsatValues(:), ...
    berSat_H1(:), errSat_H1(:), bitsSat_H1(:), ...
    berSat_H2(:), errSat_H2(:), bitsSat_H2(:), ...
    'VariableNames', { ...
    'Lsat', ...
    'BER_H_1008_504', 'Errors_H_1008_504', 'Bits_H_1008_504', ...
    'BER_H_1056_176', 'Errors_H_1056_176', 'Bits_H_1056_176'});

disp(' ');
disp('===== 5-bit Saturation Sweep Results =====');
disp(SatTable);

writetable(SatTable, fullfile(resDir, 'task3_saturation_5bit_results.csv'));

% Plot BER versus Lsat.
berSat_H1_plot = replace_zero_ber(berSat_H1, bitsSat_H1);
berSat_H2_plot = replace_zero_ber(berSat_H2, bitsSat_H2);

figure;
semilogy(LsatValues, berSat_H1_plot, 'b-o', 'LineWidth', 2, ...
    'DisplayName', sprintf('H\\_1008\\_504 at E_b/N_0 = %.1f dB', EbN0_H1));
hold on;
semilogy(LsatValues, berSat_H2_plot, 'r-^', 'LineWidth', 2, ...
    'DisplayName', sprintf('H\\_1056\\_176 at E_b/N_0 = %.1f dB', EbN0_H2));
grid on;
xlabel('LLR saturation level L_{sat}');
ylabel('Bit Error Rate (BER)');
title('Effect of 5-bit LLR Saturation Level');
legend('Location', 'best');
set(gcf, 'Color', 'w');

exportgraphics(gcf, fullfile(figDir, 'task3_5bit_saturation_sweep.png'), 'Resolution', 300);

%% =========================================================
%  Part B - Effect of reducing the number of LLR bits
%  =========================================================

% We use the best-performing matrix from Task 2: H_1008_504.
H = H1;
matrixName = 'H_1008_504';

EbN0_range = 3:0.5:6.5;

% Inf means unquantized LLRs.
bitDepths = [Inf 5 4 3];

% Use an intermediate saturation level.
% This is usually a good compromise between clipping and quantization noise.
Lsat_fixed = 6;

berBits = zeros(length(bitDepths), length(EbN0_range));
errBits = zeros(length(bitDepths), length(EbN0_range));
totalBits = zeros(length(bitDepths), length(EbN0_range));

fprintf('\n===== Part B: Effect of LLR bit depth on H_1008_504 =====\n');

for b = 1:length(bitDepths)

    Bbits = bitDepths(b);

    for s = 1:length(EbN0_range)

        EbN0 = EbN0_range(s);

        [berBits(b,s), errBits(b,s), totalBits(b,s)] = simulate_ldpc_quantized_single_snr( ...
            H, EbN0, M, bitsPerSymbol, maxFrames, targetErrors, ...
            maxIter, alpha, Bbits, Lsat_fixed, matrixName);
    end
end

% Save bit-depth comparison results.
BitDepthTable = table(EbN0_range(:), ...
    berBits(1,:).', berBits(2,:).', berBits(3,:).', berBits(4,:).', ...
    'VariableNames', { ...
    'EbN0_dB', ...
    'BER_Unquantized', ...
    'BER_5bit', ...
    'BER_4bit', ...
    'BER_3bit'});

disp(' ');
disp('===== Bit-Depth Comparison Results for H_1008_504 =====');
disp(BitDepthTable);

writetable(BitDepthTable, fullfile(resDir, 'task3_bit_depth_results_H_1008_504.csv'));

% Plot BER curves for different LLR bit depths.
figure;
labels = {'Unquantized LLR', '5-bit LLR', '4-bit LLR', '3-bit LLR'};
markers = {'k--s', 'b-o', 'm-d', 'r-^'};

for b = 1:length(bitDepths)
    berPlot = replace_zero_ber(berBits(b,:), totalBits(b,:));
    semilogy(EbN0_range, berPlot, markers{b}, 'LineWidth', 2, ...
        'DisplayName', labels{b});
    hold on;
end

grid on;
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('Effect of LLR Bit Depth on H\_1008\_504');
legend('Location', 'southwest');
ylim([1e-6 1]);
set(gcf, 'Color', 'w');

exportgraphics(gcf, fullfile(figDir, 'task3_bit_depth_H_1008_504.png'), 'Resolution', 300);

%% ---- Save MATLAB results --------------------------------------------

save(fullfile(resDir, 'task3_results.mat'), ...
    'LsatValues', 'berSat_H1', 'berSat_H2', ...
    'EbN0_H1', 'EbN0_H2', ...
    'EbN0_range', 'bitDepths', 'berBits', ...
    'maxIter', 'alpha', 'runMode');

fprintf('\nFigures saved in: %s\n', figDir);
fprintf('Results saved in: %s\n', resDir);

%% =========================================================
%  Local helper functions
%  =========================================================

function [ber, bitErrors, totalBits] = simulate_ldpc_quantized_single_snr( ...
    H, EbN0_dB, M, bitsPerSymbol, maxFrames, targetErrors, ...
    maxIter, alpha, llrBits, Lsat, matrixName)

    encCfg = ldpcEncoderConfig(H);

    n = encCfg.BlockLength;
    k = encCfg.NumInformationBits;
    R = k / n;

    decoderData = prepare_min_sum_decoder(H);

    EsN0_dB = EbN0_dB + 10*log10(bitsPerSymbol * R);
    noiseVar = 10^(-EsN0_dB / 10);

    currentErrors = 0;
    currentBits = 0;
    currentFrames = 0;

    while currentFrames < maxFrames && currentErrors < targetErrors

        % Generate random information bits.
        msgBits = randi([0 1], k, 1);

        % LDPC encoding.
        codeword = ldpcEncode(logical(msgBits), encCfg);
        codeword = double(codeword(:));

        % 16-QAM modulation.
        bitGroups = reshape(codeword, bitsPerSymbol, []).';
        symbolIndex = bi2de(bitGroups, 'left-msb');

        txSymbols = qammod(symbolIndex, M, ...
            'UnitAveragePower', true);

        % AWGN channel.
        rxSymbols = awgn(txSymbols, EsN0_dB, 'measured');

        % Soft LLR demodulation.
        llr = qamdemod(rxSymbols, M, ...
            'OutputType', 'llr', ...
            'UnitAveragePower', true, ...
            'NoiseVariance', noiseVar);

        llr = llr(:);

        % Quantize LLRs before LDPC decoding.
        if ~isinf(llrBits)
            llr = quantize_llr(llr, llrBits, Lsat);
        end

        % Min-sum decoding.
        decodedCodeword = min_sum_decode(llr, decoderData, maxIter, alpha);

        % MATLAB LDPC encoding is systematic for these matrices.
        decodedInfoBits = decodedCodeword(1:k);

        % Count errors.
        currentErrors = currentErrors + sum(decodedInfoBits ~= msgBits);
        currentBits = currentBits + k;
        currentFrames = currentFrames + 1;
    end

    bitErrors = currentErrors;
    totalBits = currentBits;
    ber = bitErrors / totalBits;

    if isinf(llrBits)
        bitText = 'unquantized';
    else
        bitText = sprintf('%d-bit, Lsat=%.1f', llrBits, Lsat);
    end

    fprintf('%s | Eb/N0 = %.1f dB | %s | BER = %.3e | Errors = %d | Frames = %d\n', ...
        matrixName, EbN0_dB, bitText, ber, bitErrors, currentFrames);
end

function qLLR = quantize_llr(llr, B, Lsat)

    % Symmetric signed quantizer.
    %
    % B bits means the integer range is approximately:
    % -Qmax, ..., 0, ..., +Qmax
    %
    % Example:
    % B = 5 gives Qmax = 15, so the LLR is represented
    % by integer values from -15 to +15.

    Qmax = 2^(B-1) - 1;

    % Saturate the LLRs into [-Lsat, +Lsat].
    llrClipped = min(max(llr, -Lsat), Lsat);

    % Convert clipped LLRs to quantized integer levels.
    qInt = round((llrClipped / Lsat) * Qmax);

    % Convert back to real-valued LLRs for the min-sum decoder.
    qLLR = (qInt / Qmax) * Lsat;
end

function decoderData = prepare_min_sum_decoder(H)

    H = sparse(logical(H));
    [m, n] = size(H);

    [checkIndex, variableIndex] = find(H);
    numEdges = numel(checkIndex);

    checkEdges = accumarray(checkIndex, (1:numEdges).', [m 1], @(x){x});
    variableEdges = accumarray(variableIndex, (1:numEdges).', [n 1], @(x){x});

    decoderData.H = H;
    decoderData.m = m;
    decoderData.n = n;
    decoderData.checkIndex = checkIndex;
    decoderData.variableIndex = variableIndex;
    decoderData.checkEdges = checkEdges;
    decoderData.variableEdges = variableEdges;
    decoderData.numEdges = numEdges;
end

function decodedBits = min_sum_decode(llr, decoderData, maxIter, alpha)

    H = decoderData.H;
    n = decoderData.n;
    m = decoderData.m;

    checkEdges = decoderData.checkEdges;
    variableEdges = decoderData.variableEdges;
    variableIndex = decoderData.variableIndex;

    numEdges = decoderData.numEdges;

    llr = llr(:);

    % Initialize variable-to-check messages with channel LLRs.
    q = llr(variableIndex);

    % Check-to-variable messages.
    r = zeros(numEdges, 1);

    decodedBits = false(n, 1);

    for iter = 1:maxIter

        %% ---- Check-node update --------------------------------------

        for c = 1:m

            edges = checkEdges{c};
            qValues = q(edges);

            signs = ones(size(qValues));
            signs(qValues < 0) = -1;

            absValues = abs(qValues);

            totalSign = prod(signs);

            [min1, idxMin1] = min(absValues);

            absTemp = absValues;
            absTemp(idxMin1) = inf;
            min2 = min(absTemp);

            minExcept = min1 * ones(size(absValues));
            minExcept(idxMin1) = min2;

            r(edges) = alpha * (totalSign .* signs) .* minExcept;
        end

        %% ---- Variable-node update -----------------------------------

        appLLR = llr + accumarray(variableIndex, r, [n 1], @sum, 0);

        % Positive LLR means bit 0 is more likely.
        decodedBits = appLLR < 0;

        % Early stopping if all parity checks are satisfied.
        syndrome = mod(H * double(decodedBits), 2);

        if ~any(syndrome)
            return;
        end

        %% ---- Variable-to-check update -------------------------------

        for v = 1:n
            edges = variableEdges{v};
            q(edges) = appLLR(v) - r(edges);
        end
    end
end

function berPlot = replace_zero_ber(ber, totalBits)

    berPlot = ber;

    for i = 1:length(ber)
        if berPlot(i) == 0
            berPlot(i) = 0.5 / totalBits(i);
        end
    end
end