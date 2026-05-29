%% =========================================================
%  Task 2 - BER vs Eb/N0 using Min-Sum LDPC Decoding
%  Project: LDPC over AWGN Channel
%
%  This script:
%  1. Loads the two LDPC parity-check matrices.
%  2. Simulates uncoded 16-QAM over AWGN.
%  3. Simulates LDPC-coded 16-QAM over AWGN using min-sum decoding.
%  4. Plots BER vs Eb/N0.
%  5. Estimates coding gain with respect to uncoded 16-QAM.
%
%  Note:
%  Task 2 uses random binary data, not the image/audio file.
%  Multimedia transmission is done later in Task 4.
%  =========================================================
%% =========================================================
%  Task 2 - BER vs Eb/N0 using Min-Sum LDPC Decoding
%
%  This script builds on Task 1.
%
%  From Task 1, we use:
%
%  1. The two provided parity-check matrices:
%       H_1008_504.mat
%       H_1056_176.mat
%
%  2. The code parameters extracted from each matrix:
%       H_1008_504 : n = 1008, k = 504, R = 1/2
%       H_1056_176 : n = 1056, k = 880, R = 5/6
%
%  3. The code rates R are used to convert Eb/N0 to Es/N0:
%
%       Es/N0 = Eb/N0 + 10log10(R * log2(M))
%
%     where M = 16 for 16-QAM modulation.
%
%  4. The structural result from Task 1 helps interpret performance:
%       - H_1008_504 has lower rate and more redundancy,
%         so it is expected to give better BER performance.
%       - H_1056_176 has higher rate and less redundancy,
%         so it is expected to have weaker error correction
%         but better spectral efficiency.
%
%  Task 1 figures are not used directly in this simulation.
%  They are only used in the report to describe the matrix structure.
%
%  In Task 2, we simulate:
%       - Uncoded 16-QAM over AWGN
%       - LDPC-coded 16-QAM using H_1008_504
%       - LDPC-coded 16-QAM using H_1056_176
%
%  The performance metric is BER versus Eb/N0.
%  =========================================================
clc;
clear;
close all;

rng(7);    % Fixed seed for repeatable results

%% ---- Project folder and output folder -------------------------------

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

%% ---- Load LDPC parity-check matrices --------------------------------

A = load(fullfile(scriptFolder, 'H_1008_504.mat'));
B = load(fullfile(scriptFolder, 'H_1056_176.mat'));

H1 = sparse(A.H);
H2 = sparse(B.H);

%% ---- Simulation parameters ------------------------------------------

M = 16;                         % 16-QAM modulation
bitsPerSymbol = log2(M);        % 4 bits per 16-QAM symbol

EbN0_dB = 0:1:14;               % Eb/N0 range in dB
maxIter = 50;                   % Number of min-sum iterations
alpha = 1.0;                    % alpha = 1 gives plain min-sum
%runMode = 'report';

% Use quick mode first to check that the code works.
% Later, change runMode to 'final' for smoother BER curves.
runMode = 'report';

switch lower(runMode)
    case 'quick'
        maxFrames = 40;              % LDPC frames per SNR point
        targetErrors = 80;           % Stop early if enough errors are found
        uncodedNumBits = 2e5;        % Number of uncoded bits per SNR point

    case 'report'
        maxFrames = 300;
        targetErrors = 200;
        uncodedNumBits = 1e6;

    case 'final'
        maxFrames = 1000;
        targetErrors = 500;
        uncodedNumBits = 2e6;

    otherwise
        error('Unknown runMode. Use quick or final.');
end

fprintf('\n===== Task 2 Simulation Settings =====\n');
fprintf('Mode              : %s\n', runMode);
fprintf('Modulation        : %d-QAM\n', M);
fprintf('Eb/N0 range       : %s dB\n', mat2str(EbN0_dB));
fprintf('Max iterations    : %d\n', maxIter);
fprintf('Min-sum alpha     : %.2f\n', alpha);
fprintf('Max frames/SNR    : %d\n', maxFrames);
fprintf('Target errors/SNR : %d\n', targetErrors);

%% ---- Simulate uncoded 16-QAM ----------------------------------------

fprintf('\n===== Simulating uncoded 16-QAM =====\n');

[ber_uncoded, err_uncoded, bits_uncoded] = simulate_uncoded_16qam( ...
    EbN0_dB, M, bitsPerSymbol, uncodedNumBits);

%% ---- Simulate LDPC-coded 16-QAM: H_1008_504 --------------------------

fprintf('\n===== Simulating LDPC H_1008_504 =====\n');

[ber_H1, err_H1, bits_H1, frames_H1] = simulate_ldpc_min_sum( ...
    H1, 'H_1008_504', EbN0_dB, M, bitsPerSymbol, ...
    maxFrames, targetErrors, maxIter, alpha);

%% ---- Simulate LDPC-coded 16-QAM: H_1056_176 --------------------------

fprintf('\n===== Simulating LDPC H_1056_176 =====\n');

[ber_H2, err_H2, bits_H2, frames_H2] = simulate_ldpc_min_sum( ...
    H2, 'H_1056_176', EbN0_dB, M, bitsPerSymbol, ...
    maxFrames, targetErrors, maxIter, alpha);

%% ---- Create result table --------------------------------------------

BER_Table = table( ...
    EbN0_dB(:), ...
    ber_uncoded(:), ...
    ber_H1(:), ...
    ber_H2(:), ...
    err_uncoded(:), ...
    err_H1(:), ...
    err_H2(:), ...
    bits_uncoded(:), ...
    bits_H1(:), ...
    bits_H2(:), ...
    frames_H1(:), ...
    frames_H2(:), ...
    'VariableNames', { ...
    'EbN0_dB', ...
    'BER_Uncoded_16QAM', ...
    'BER_H_1008_504', ...
    'BER_H_1056_176', ...
    'Errors_Uncoded', ...
    'Errors_H_1008_504', ...
    'Errors_H_1056_176', ...
    'Bits_Uncoded', ...
    'Bits_H_1008_504', ...
    'Bits_H_1056_176', ...
    'Frames_H_1008_504', ...
    'Frames_H_1056_176'});

disp(' ');
disp('===== BER Results =====');
disp(BER_Table);

writetable(BER_Table, fullfile(resDir, 'task2_BER_results.csv'));

%% ---- Estimate coding gain -------------------------------------------

% The coding gain is the horizontal SNR distance between the uncoded
% curve and the coded curve at a chosen target BER.
%
% For quick simulations, 1e-3 is more reliable.
% For final simulations, you can also try 1e-4 or 1e-5.
targetBER = 1e-3;

snr_uncoded_at_target = interpolate_snr_at_ber(EbN0_dB, ber_uncoded, targetBER);
snr_H1_at_target      = interpolate_snr_at_ber(EbN0_dB, ber_H1, targetBER);
snr_H2_at_target      = interpolate_snr_at_ber(EbN0_dB, ber_H2, targetBER);

codingGain_H1 = snr_uncoded_at_target - snr_H1_at_target;
codingGain_H2 = snr_uncoded_at_target - snr_H2_at_target;

fprintf('\n===== Coding Gain Estimate =====\n');
fprintf('Target BER = %.1e\n', targetBER);

if ~isnan(codingGain_H1)
    fprintf('H_1008_504 coding gain = %.2f dB\n', codingGain_H1);
else
    fprintf('H_1008_504 coding gain could not be estimated at this target BER.\n');
end

if ~isnan(codingGain_H2)
    fprintf('H_1056_176 coding gain = %.2f dB\n', codingGain_H2);
else
    fprintf('H_1056_176 coding gain could not be estimated at this target BER.\n');
end

%% ---- Plot BER curves -------------------------------------------------

% If no error is observed at a given SNR, BER is numerically zero.
% To show the point on a logarithmic plot, replace zero by half an error.
ber_uncoded_plot = replace_zero_ber(ber_uncoded, bits_uncoded);
ber_H1_plot      = replace_zero_ber(ber_H1, bits_H1);
ber_H2_plot      = replace_zero_ber(ber_H2, bits_H2);

figure;
semilogy(EbN0_dB, ber_uncoded_plot, 'k--s', 'LineWidth', 2, ...
    'DisplayName', 'Uncoded 16-QAM');
hold on;

semilogy(EbN0_dB, ber_H1_plot, 'b-o', 'LineWidth', 2, ...
    'DisplayName', 'LDPC H\_1008\_504, R=1/2');

semilogy(EbN0_dB, ber_H2_plot, 'r-^', 'LineWidth', 2, ...
    'DisplayName', 'LDPC H\_1056\_176, R=5/6');

grid on;
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('BER Performance of LDPC-coded 16-QAM over AWGN');
legend('Location', 'southwest');
ylim([1e-6 1]);
set(gcf, 'Color', 'w');

exportgraphics(gcf, fullfile(figDir, 'ber_task2_min_sum.png'), 'Resolution', 300);

%% ---- Save MATLAB results --------------------------------------------

save(fullfile(resDir, 'task2_results.mat'), ...
    'EbN0_dB', ...
    'ber_uncoded', 'ber_H1', 'ber_H2', ...
    'err_uncoded', 'err_H1', 'err_H2', ...
    'bits_uncoded', 'bits_H1', 'bits_H2', ...
    'frames_H1', 'frames_H2', ...
    'codingGain_H1', 'codingGain_H2', ...
    'targetBER', 'maxIter', 'alpha', 'runMode');

fprintf('\nFigures saved in: %s\n', figDir);
fprintf('Results saved in: %s\n', resDir);

%% =========================================================
%  Local helper functions
%  =========================================================

function [ber, bitErrors, totalBits] = simulate_uncoded_16qam( ...
    EbN0_dB, M, bitsPerSymbol, numBits)

    % Make the number of bits divisible by the number of bits per symbol.
    numBits = ceil(numBits / bitsPerSymbol) * bitsPerSymbol;

    ber = zeros(size(EbN0_dB));
    bitErrors = zeros(size(EbN0_dB));
    totalBits = numBits * ones(size(EbN0_dB));

    for s = 1:length(EbN0_dB)

        % Generate random information bits.
        txBits = randi([0 1], numBits, 1);

        % Convert bits to 16-QAM symbols.
        bitGroups = reshape(txBits, bitsPerSymbol, []).';
        symbolIndex = bi2de(bitGroups, 'left-msb');

        txSymbols = qammod(symbolIndex, M, ...
            'UnitAveragePower', true);

        % For uncoded transmission, R = 1.
        EsN0_dB = EbN0_dB(s) + 10*log10(bitsPerSymbol);

        % AWGN channel.
        rxSymbols = awgn(txSymbols, EsN0_dB, 'measured');

        % Hard-decision 16-QAM demodulation.
        rxBits = qamdemod(rxSymbols, M, ...
            'OutputType', 'bit', ...
            'UnitAveragePower', true);

        rxBits = rxBits(:);

        % BER computation.
        bitErrors(s) = sum(txBits ~= rxBits);
        ber(s) = bitErrors(s) / numBits;

        fprintf('Uncoded | Eb/N0 = %2d dB | BER = %.3e | Errors = %d\n', ...
            EbN0_dB(s), ber(s), bitErrors(s));
    end
end

function [ber, bitErrors, totalBits, frameCount] = simulate_ldpc_min_sum( ...
    H, matrixName, EbN0_dB, M, bitsPerSymbol, ...
    maxFrames, targetErrors, maxIter, alpha)

    % Prepare LDPC encoder.
    encCfg = ldpcEncoderConfig(H);

    n = encCfg.BlockLength;
    k = encCfg.NumInformationBits;
    R = k / n;

    % Precompute Tanner graph edge lists for the custom min-sum decoder.
    decoderData = prepare_min_sum_decoder(H);

    ber = zeros(size(EbN0_dB));
    bitErrors = zeros(size(EbN0_dB));
    totalBits = zeros(size(EbN0_dB));
    frameCount = zeros(size(EbN0_dB));

    fprintf('%s: n = %d, k = %d, R = %.4f\n', matrixName, n, k, R);

    for s = 1:length(EbN0_dB)

        currentErrors = 0;
        currentBits = 0;
        currentFrames = 0;

        % Convert Eb/N0 to Es/N0.
        % For coded transmission:
        % Es/N0 = Eb/N0 + 10log10(bitsPerSymbol * R)
        EsN0_dB = EbN0_dB(s) + 10*log10(bitsPerSymbol * R);
        noiseVar = 10^(-EsN0_dB / 10);

        while currentFrames < maxFrames && currentErrors < targetErrors

            % Generate one k-bit information block.
            msgBits = randi([0 1], k, 1);

            % LDPC encoding produces an n-bit codeword.
            codeword = ldpcEncode(logical(msgBits), encCfg);
            codeword = double(codeword(:));

            % MATLAB LDPC encoding is systematic for these matrices:
            % the first k codeword bits are the information bits.
            if currentFrames == 0 && s == 1
                if any(codeword(1:k) ~= msgBits)
                    warning('The codeword does not appear systematic. Check information-bit positions.');
                end
            end

            % 16-QAM modulation.
            bitGroups = reshape(codeword, bitsPerSymbol, []).';
            symbolIndex = bi2de(bitGroups, 'left-msb');

            txSymbols = qammod(symbolIndex, M, ...
                'UnitAveragePower', true);

            % AWGN channel.
            rxSymbols = awgn(txSymbols, EsN0_dB, 'measured');

            % Soft demodulation: compute LLRs for the LDPC decoder.
            llr = qamdemod(rxSymbols, M, ...
                'OutputType', 'llr', ...
                'UnitAveragePower', true, ...
                'NoiseVariance', noiseVar);

            llr = llr(:);

            % Min-sum LDPC decoding.
            decodedCodeword = min_sum_decode(llr, decoderData, maxIter, alpha);

            % Extract information bits from systematic codeword.
            decodedInfoBits = decodedCodeword(1:k);

            % Count bit errors on information bits.
            currentErrors = currentErrors + sum(decodedInfoBits ~= msgBits);
            currentBits = currentBits + k;
            currentFrames = currentFrames + 1;
        end

        bitErrors(s) = currentErrors;
        totalBits(s) = currentBits;
        frameCount(s) = currentFrames;
        ber(s) = currentErrors / currentBits;

        fprintf('%s | Eb/N0 = %2d dB | BER = %.3e | Errors = %d | Frames = %d\n', ...
            matrixName, EbN0_dB(s), ber(s), currentErrors, currentFrames);
    end
end

function decoderData = prepare_min_sum_decoder(H)

    H = sparse(logical(H));
    [m, n] = size(H);

    % Each non-zero element of H is an edge in the Tanner graph.
    [checkIndex, variableIndex] = find(H);
    numEdges = numel(checkIndex);

    % Store the edge indices connected to each check node.
    checkEdges = accumarray(checkIndex, (1:numEdges).', [m 1], @(x){x});

    % Store the edge indices connected to each variable node.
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

    % Variable-to-check messages are initialized with channel LLRs.
    q = llr(variableIndex);

    % Check-to-variable messages.
    r = zeros(numEdges, 1);

    decodedBits = false(n, 1);

    for iter = 1:maxIter

        %% ---- Check-node update --------------------------------------

        for c = 1:m

            edges = checkEdges{c};
            qValues = q(edges);

            % Sign and magnitude of incoming messages.
            signs = ones(size(qValues));
            signs(qValues < 0) = -1;

            absValues = abs(qValues);

            % Product of all signs connected to this check node.
            totalSign = prod(signs);

            % First and second minimum magnitudes.
            [min1, idxMin1] = min(absValues);

            absTemp = absValues;
            absTemp(idxMin1) = inf;
            min2 = min(absTemp);

            % If the smallest magnitude is on a certain edge, that edge
            % must use the second-smallest magnitude. All other edges use
            % the smallest magnitude.
            minExcept = min1 * ones(size(absValues));
            minExcept(idxMin1) = min2;

            % Min-sum check-node message.
            r(edges) = alpha * (totalSign .* signs) .* minExcept;
        end

        %% ---- Variable-node update and hard decision -----------------

        % A posteriori LLR:
        % channel LLR + sum of incoming check-node messages.
        appLLR = llr + accumarray(variableIndex, r, [n 1], @sum, 0);

        % Positive LLR means bit 0 is more likely.
        % Negative LLR means bit 1 is more likely.
        decodedBits = appLLR < 0;

        % Early stopping if all parity checks are satisfied.
        syndrome = mod(H * double(decodedBits), 2);

        if ~any(syndrome)
            return;
        end

        %% ---- Prepare next variable-to-check messages ----------------

        for v = 1:n
            edges = variableEdges{v};

            % Extrinsic information:
            % remove the message coming from the destination check node.
            q(edges) = appLLR(v) - r(edges);
        end
    end
end

function berPlot = replace_zero_ber(ber, totalBits)

    berPlot = ber;

    for i = 1:length(ber)
        if berPlot(i) == 0
            % Display zero-error points as half an error for log-scale plots.
            berPlot(i) = 0.5 / totalBits(i);
        end
    end
end

function snrAtTarget = interpolate_snr_at_ber(EbN0_dB, ber, targetBER)

    valid = ber > 0;

    if sum(valid) < 2
        snrAtTarget = NaN;
        return;
    end

    x = log10(ber(valid));
    y = EbN0_dB(valid);

    % Interpolation requires sorted x-values.
    [xSorted, order] = sort(x);
    ySorted = y(order);

    [xUnique, uniqueIndex] = unique(xSorted, 'stable');
    yUnique = ySorted(uniqueIndex);

    targetX = log10(targetBER);

    if targetX < min(xUnique) || targetX > max(xUnique)
        snrAtTarget = NaN;
    else
        snrAtTarget = interp1(xUnique, yUnique, targetX, 'linear');
    end
end