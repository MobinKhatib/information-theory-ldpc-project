%% =========================================================
%  Task 4 - Audio Transmission using LDPC-coded 16-QAM
%
%  This script builds on Tasks 1, 2, and 3.
%
%  From Task 1:
%       We use the LDPC matrix parameters.
%       H_1008_504 has R = 1/2 and gives stronger protection.
%
%  From Task 2:
%       H_1008_504 was selected as the best matrix in terms of BER.
%       We use 16-QAM over an AWGN channel and min-sum decoding.
%
%  From Task 3:
%       We know that LLR quality matters.
%       For the final multimedia comparison, unquantized LLRs are used
%       because they provide the best decoding performance.
%
%  Goal:
%       Compare audio reconstruction with:
%       1. LDPC-coded 16-QAM transmission
%       2. Uncoded 16-QAM transmission
%
%  Output:
%       recovered_audio_ldpc.wav
%       recovered_audio_uncoded.wav
%       task4_audio_waveform_comparison.png
%       task4_received_constellation.png
%  =========================================================

clc;
clear;
close all;

rng(21);

%% ---- Project folder and output folders ------------------------------

scriptPath = mfilename('fullpath');
scriptFolder = fileparts(scriptPath);

if isempty(scriptFolder)
    scriptFolder = pwd;
end

figDir = fullfile(scriptFolder, 'figures');
resDir = fullfile(scriptFolder, 'results');
audioDir = fullfile(scriptFolder, 'audio_outputs');

if ~exist(figDir, 'dir')
    mkdir(figDir);
end

if ~exist(resDir, 'dir')
    mkdir(resDir);
end

if ~exist(audioDir, 'dir')
    mkdir(audioDir);
end

%% ---- Load best LDPC matrix ------------------------------------------

% From Task 2, H_1008_504 showed the best BER performance.
A = load(fullfile(scriptFolder, 'H_1008_504.mat'));
H = sparse(A.H);

encCfg = ldpcEncoderConfig(H);
decCfg = ldpcDecoderConfig(H);

n = encCfg.BlockLength;
k = encCfg.NumInformationBits;
R = k / n;

fprintf('\n===== Selected LDPC Configuration =====\n');
fprintf('Matrix: H_1008_504\n');
fprintf('n = %d, k = %d, R = %.4f\n', n, k, R);

%% ---- Transmission parameters ----------------------------------------

M = 16;
bitsPerSymbol = log2(M);

% A value around 6 dB gives a meaningful comparison:
% LDPC reconstruction is very good, while uncoded audio is still corrupted.
EbN0_dB = 6.0;

maxIter = 50;

fprintf('\n===== Task 4 Transmission Settings =====\n');
fprintf('Modulation        : %d-QAM\n', M);
fprintf('Eb/N0             : %.1f dB\n', EbN0_dB);
fprintf('Max iterations    : %d\n', maxIter);

%% ---- Load audio file -------------------------------------------------

[audio, Fs] = audioread(fullfile(scriptFolder, 'audio_sample.wav'));

% To keep the simulation time reasonable, use the first part of the audio.
% Set audioDurationToUse = Inf to use the whole audio file.
audioDurationToUse = Inf;     % seconds

if isfinite(audioDurationToUse)
    numSamplesUse = min(size(audio, 1), round(audioDurationToUse * Fs));
    audio = audio(1:numSamplesUse, :);
end

% Clip to valid range and convert to 16-bit signed integers.
audio = max(min(audio, 1), -1);
audio_int = int16(round(audio * 32767));

fprintf('\n===== Audio Information =====\n');
fprintf('Sampling frequency : %d Hz\n', Fs);
fprintf('Audio samples      : %d\n', size(audio, 1));
fprintf('Audio channels     : %d\n', size(audio, 2));
fprintf('Audio duration     : %.3f s\n', size(audio, 1) / Fs);

% Save the original segment used in the simulation.
audiowrite(fullfile(audioDir, 'original_audio_used.wav'), audio, Fs);

%% ---- Convert audio to bitstream -------------------------------------

% The helper function preserves the correct bit order:
% each 16-bit audio sample becomes 16 consecutive bits.
bitstream = int16_audio_to_bits(audio_int);

originalBitLength = length(bitstream);

fprintf('Audio bitstream length: %d bits\n', originalBitLength);

%% =========================================================
%  LDPC-coded transmission path
%  =========================================================

fprintf('\n===== LDPC-coded transmission =====\n');

% Pad bitstream to a multiple of k information bits.
numBlocks = ceil(originalBitLength / k);
padLength = numBlocks * k - originalBitLength;

bitsPadded = [bitstream; zeros(padLength, 1)];

% Each column is one LDPC information block.
msgBlocks = reshape(bitsPadded, k, numBlocks);

fprintf('Number of LDPC blocks: %d\n', numBlocks);

% LDPC encoding.
codedBlocks = false(n, numBlocks);

for i = 1:numBlocks
    codedBlocks(:, i) = ldpcEncode(logical(msgBlocks(:, i)), encCfg);
end

codedStream = double(codedBlocks(:));

% Pad coded stream to a multiple of 4 bits for 16-QAM.
qamPadCoded = mod(-length(codedStream), bitsPerSymbol);
codedStreamQAM = [codedStream; zeros(qamPadCoded, 1)];

% 16-QAM modulation.
codedGroups = reshape(codedStreamQAM, bitsPerSymbol, []).';
codedSymbolIndex = bi2de(codedGroups, 'left-msb');

txSymbolsCoded = qammod(codedSymbolIndex, M, ...
    'UnitAveragePower', true);

% Convert Eb/N0 to Es/N0 for coded transmission.
EsN0_coded_dB = EbN0_dB + 10*log10(bitsPerSymbol * R);
noiseVarCoded = 10^(-EsN0_coded_dB / 10);

% AWGN channel.
rxSymbolsCoded = awgn(txSymbolsCoded, EsN0_coded_dB, 'measured');

% Soft demodulation to LLRs.
llr = qamdemod(rxSymbolsCoded, M, ...
    'OutputType', 'llr', ...
    'UnitAveragePower', true, ...
    'NoiseVariance', noiseVarCoded);

llr = llr(:);

% Remove QAM padding LLRs.
llr = llr(1 : n * numBlocks);

% Reshape LLRs into LDPC blocks.
llrBlocks = reshape(llr, n, numBlocks);

% LDPC min-sum decoding.
decodedBlocks = false(k, numBlocks);

for i = 1:numBlocks
decodedBlocks(:, i) = ldpcDecode(llrBlocks(:, i), decCfg, maxIter, ...
    'OutputFormat', 'info', ...
    'DecisionType', 'hard', ...
    'MinSumScalingFactor', 1.0, ...
    'Termination', 'early');
end
% Remove LDPC padding.
recoveredBitsLDPC = decodedBlocks(:);
recoveredBitsLDPC = recoveredBitsLDPC(1:originalBitLength);

% BER of LDPC path.
errorsLDPC = sum(recoveredBitsLDPC ~= bitstream);
berLDPC = errorsLDPC / originalBitLength;

fprintf('LDPC BER = %.3e | Errors = %d\n', berLDPC, errorsLDPC);

% Convert recovered bits back to audio.
recoveredAudioIntLDPC = bits_to_int16_audio(recoveredBitsLDPC, numel(audio_int));
recoveredAudioLDPC = double(recoveredAudioIntLDPC) / 32767;
recoveredAudioLDPC = reshape(recoveredAudioLDPC, size(audio));
recoveredAudioLDPC = max(min(recoveredAudioLDPC, 1), -1);

audiowrite(fullfile(audioDir, 'recovered_audio_ldpc.wav'), recoveredAudioLDPC, Fs);

%% =========================================================
%  Uncoded transmission path
%  =========================================================

fprintf('\n===== Uncoded transmission =====\n');

% Pad original bitstream to a multiple of 4 bits for 16-QAM.
qamPadUncoded = mod(-length(bitstream), bitsPerSymbol);
bitsUncodedQAM = [bitstream; zeros(qamPadUncoded, 1)];

% 16-QAM modulation.
uncodedGroups = reshape(bitsUncodedQAM, bitsPerSymbol, []).';
uncodedSymbolIndex = bi2de(uncodedGroups, 'left-msb');

txSymbolsUncoded = qammod(uncodedSymbolIndex, M, ...
    'UnitAveragePower', true);

% Convert Eb/N0 to Es/N0 for uncoded transmission.
% Here the code rate is R = 1.
EsN0_uncoded_dB = EbN0_dB + 10*log10(bitsPerSymbol);

% AWGN channel.
rxSymbolsUncoded = awgn(txSymbolsUncoded, EsN0_uncoded_dB, 'measured');

% Hard-decision demodulation.
rxBitsUncoded = qamdemod(rxSymbolsUncoded, M, ...
    'OutputType', 'bit', ...
    'UnitAveragePower', true);

rxBitsUncoded = rxBitsUncoded(:);

% Remove QAM padding.
rxBitsUncoded = rxBitsUncoded(1:originalBitLength);

% BER of uncoded path.
errorsUncoded = sum(rxBitsUncoded ~= bitstream);
berUncoded = errorsUncoded / originalBitLength;

fprintf('Uncoded BER = %.3e | Errors = %d\n', berUncoded, errorsUncoded);

% Convert recovered uncoded bits back to audio.
recoveredAudioIntUncoded = bits_to_int16_audio(rxBitsUncoded, numel(audio_int));
recoveredAudioUncoded = double(recoveredAudioIntUncoded) / 32767;
recoveredAudioUncoded = reshape(recoveredAudioUncoded, size(audio));
recoveredAudioUncoded = max(min(recoveredAudioUncoded, 1), -1);

audiowrite(fullfile(audioDir, 'recovered_audio_uncoded.wav'), recoveredAudioUncoded, Fs);

%% ---- Audio quality metrics ------------------------------------------

mseLDPC = mean((audio(:) - recoveredAudioLDPC(:)).^2);
mseUncoded = mean((audio(:) - recoveredAudioUncoded(:)).^2);

snrAudioLDPC = compute_audio_snr(audio, recoveredAudioLDPC);
snrAudioUncoded = compute_audio_snr(audio, recoveredAudioUncoded);

fprintf('\n===== Audio Quality Metrics =====\n');
fprintf('LDPC    : BER = %.3e | MSE = %.3e | Audio SNR = %.2f dB\n', ...
    berLDPC, mseLDPC, snrAudioLDPC);
fprintf('Uncoded : BER = %.3e | MSE = %.3e | Audio SNR = %.2f dB\n', ...
    berUncoded, mseUncoded, snrAudioUncoded);

%% ---- Plot received constellation ------------------------------------

figure;
scatter(real(rxSymbolsCoded(1:min(5000,end))), ...
        imag(rxSymbolsCoded(1:min(5000,end))), ...
        8, 'filled');
grid on;
axis square;
xlabel('In-phase');
ylabel('Quadrature');
title(sprintf('Received 16-QAM Constellation, LDPC Path, E_b/N_0 = %.1f dB', EbN0_dB));
set(gcf, 'Color', 'w');

exportgraphics(gcf, fullfile(figDir, 'task4_received_constellation.png'), 'Resolution', 300);

%% ---- Plot audio waveform comparison ---------------------------------

plotLength = min(5000, size(audio, 1));
timeAxis = (0:plotLength-1) / Fs * 1000;    % milliseconds

figure;

subplot(3,1,1);
plot(timeAxis, audio(1:plotLength, 1));
grid on;
ylim([-1 1]);
ylabel('Amplitude');
title('Original Audio');

subplot(3,1,2);
plot(timeAxis, recoveredAudioLDPC(1:plotLength, 1));
grid on;
ylim([-1 1]);
ylabel('Amplitude');
title(sprintf('LDPC-coded Recovered Audio, BER = %.2e', berLDPC));

subplot(3,1,3);
plot(timeAxis, recoveredAudioUncoded(1:plotLength, 1));
grid on;
ylim([-1 1]);
xlabel('Time (ms)');
ylabel('Amplitude');
title(sprintf('Uncoded Recovered Audio, BER = %.2e', berUncoded));

sgtitle(sprintf('Audio Transmission Comparison at E_b/N_0 = %.1f dB', EbN0_dB));

set(gcf, 'Color', 'w');

exportgraphics(gcf, fullfile(figDir, 'task4_audio_waveform_comparison.png'), 'Resolution', 300);

%% ---- Save numerical results -----------------------------------------

Task4Table = table( ...
    EbN0_dB, ...
    berLDPC, berUncoded, ...
    errorsLDPC, errorsUncoded, ...
    mseLDPC, mseUncoded, ...
    snrAudioLDPC, snrAudioUncoded, ...
    'VariableNames', { ...
    'EbN0_dB', ...
    'BER_LDPC', 'BER_Uncoded', ...
    'Errors_LDPC', 'Errors_Uncoded', ...
    'MSE_LDPC', 'MSE_Uncoded', ...
    'AudioSNR_LDPC_dB', 'AudioSNR_Uncoded_dB'});

disp(' ');
disp('===== Task 4 Results =====');
disp(Task4Table);

writetable(Task4Table, fullfile(resDir, 'task4_audio_results.csv'));

save(fullfile(resDir, 'task4_audio_results.mat'), ...
    'EbN0_dB', ...
    'berLDPC', 'berUncoded', ...
    'errorsLDPC', 'errorsUncoded', ...
    'mseLDPC', 'mseUncoded', ...
    'snrAudioLDPC', 'snrAudioUncoded', ...
    'Fs', 'R', 'n', 'k');

fprintf('\nFigures saved in: %s\n', figDir);
fprintf('Audio files saved in: %s\n', audioDir);
fprintf('Results saved in: %s\n', resDir);

%% =========================================================
%  Local helper functions
%  =========================================================

function bits = int16_audio_to_bits(audio_int)

    % Reinterpret signed int16 samples as unsigned uint16 values.
    % This preserves the exact binary representation of negative samples.
    audio_uint16 = typecast(audio_int(:), 'uint16');
    audio_uint16 = audio_uint16(:);

    % Convert each 16-bit sample into 16 bits, MSB first.
    bitMatrix = de2bi(double(audio_uint16), 16, 'left-msb');

    % Serialize sample-by-sample:
    % [sample1 bits, sample2 bits, ...]
    bits = reshape(bitMatrix.', [], 1);
end

function audio_int = bits_to_int16_audio(bits, originalNumSamples)

    bits = bits(:);

    % Rebuild one row of 16 bits for each audio sample.
    bitMatrix = reshape(bits, 16, []).';

    % Convert 16-bit words back to uint16.
    audio_uint16 = uint16(bi2de(bitMatrix, 'left-msb'));

    % Reinterpret uint16 values as signed int16 samples.
    audio_int = typecast(audio_uint16(:), 'int16');
    audio_int = audio_int(:);

    % Remove any padding.
    audio_int = audio_int(1:originalNumSamples);
end

function snr_dB = compute_audio_snr(referenceAudio, testAudio)

    signalPower = sum(referenceAudio(:).^2);
    noisePower = sum((referenceAudio(:) - testAudio(:)).^2);

    if noisePower == 0
        snr_dB = Inf;
    else
        snr_dB = 10 * log10(signalPower / noisePower);
    end
end