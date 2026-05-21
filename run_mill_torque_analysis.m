clear;
clc;

% 如果教师提供了真实采样频率，应修改这里。
Fs = 1000;
mainFreqHint = 9.189908;

outDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(outDir);

dataFile = '';
dataCandidates = {
    fullfile(rootDir, 'matlab3.mat')
    fullfile(rootDir, '轧机扭振-一热轧F2轧机', 'matlab3.mat')
    };
for i = 1:numel(dataCandidates)
    if isfile(dataCandidates{i})
        dataFile = dataCandidates{i};
        break;
    end
end
if isempty(dataFile)
    error('未找到 matlab15.mat。');
end

info = whos('-file', dataFile);
names = {info.name};
if ~ismember('torque15', names)
    error('MAT 文件中没有 torque15。');
end

S = load(dataFile, 'torque15');
torque = S.torque15;
if isempty(torque) || ~isnumeric(torque)
    error('torque15 无法用于分析。');
end

torque = torque(:);
if any(~isfinite(torque))
    error('torque15 含有 NaN 或 Inf。');
end

N = numel(torque);
t = (0:N-1)' / Fs;
durationSec = t(end);

overall.maxValue = max(torque);
overall.minValue = min(torque);
overall.meanValue = mean(torque);
overall.stdValue = std(torque, 0);
overall.rmsValue = sqrt(mean(torque.^2));
[peakAbs, peakIndex] = max(abs(torque));
peakTime = t(peakIndex);
peakSigned = torque(peakIndex);

saveRawFigure(t, torque, peakIndex, fullfile(outDir, '01_raw_torque_signal.png'));

% 预处理
preprocessed = detrend(torque - mean(torque));
[acf, lags] = xcorr(preprocessed, 'coeff');
lagTime = lags(:) / Fs;
saveAutocorrelationFigure(lagTime, acf, fullfile(outDir, '02_autocorrelation.png'));

% 自相关只用于辅助判断周期结构，降噪仍用频域窄带保留。
halfBand = max(1.5, 0.20 * mainFreqHint);
lowCut = max(0.5, mainFreqHint - halfBand);
highCut = min(Fs / 2 - 1, mainFreqHint + halfBand);
[freqAxisFull, fftFull] = computeFFTComplex(preprocessed, Fs);
keepMask = (freqAxisFull >= lowCut & freqAxisFull <= highCut) | ...
           (freqAxisFull >= Fs - highCut & freqAxisFull <= Fs - lowCut);
fftKeep = zeros(size(fftFull));
fftKeep(keepMask) = fftFull(keepMask);
denoisedSignal = real(ifft(fftKeep));
saveCompareFigure(t, torque, preprocessed, denoisedSignal, mainFreqHint, ...
    fullfile(outDir, '03_denoised_signal_compare.png'));

% 稳态段自动选择
windowSec = 5.0;
stepSec = 0.5;
windowSamples = round(windowSec * Fs);
stepSamples = round(stepSec * Fs);
steady = pickSteadyWindow(torque, t, windowSamples, stepSamples);
steadyIdx = steady.startIndex:steady.endIndex;
steadySignal = torque(steadyIdx);
steadyMeanAbs = mean(abs(steadySignal));
steadyMean = mean(steadySignal);
steadyStd = std(steadySignal, 0);
steadyRms = sqrt(mean(steadySignal.^2));
steadyCv = steadyStd / max(abs(steadyMean), eps);

absTorque = abs(torque);
p99 = calcPercentile(absTorque, 99);
p995 = calcPercentile(absTorque, 99.5);
p999 = calcPercentile(absTorque, 99.9);

tfaLabels = {'TFA_max', 'TFA_99', 'TFA_995', 'TFA_999'};
tfaPeaks = [peakAbs, p99, p995, p999];
tfaValues = tfaPeaks / max(steadyMeanAbs, eps);
recommendedLabel = 'TFA_995';
recommendedValue = tfaValues(3);

saveTFAFigure(tfaLabels, tfaValues, fullfile(outDir, '04_tfa_comparison.png'));
saveSteadyPeakFigure(t, torque, steady, peakIndex, fullfile(outDir, '05_raw_with_steady_and_peak.png'));

% 频率分析
[freqAxis, amp1] = computeSingleSideFFT(preprocessed, Fs);
peaks0to50 = getTopPeaks(freqAxis, amp1, [0, 50], 10);
peaks5to30 = getTopPeaks(freqAxis, amp1, [5, 30], 10);
peaks8to16 = getTopPeaks(freqAxis, amp1, [8, 16], 10);
peaks10to15 = getTopPeaks(freqAxis, amp1, [10, 15], 10);

if isempty(peaks5to30.frequencies)
    error('5~30 Hz 范围内没有检测到主峰。');
end

mainFreq = peaks5to30.frequencies(1);
mainAmp = peaks5to30.amplitudes(1);
if isempty(peaks10to15.frequencies)
    refFreq = NaN;
    refAmp = NaN;
    refRatio = NaN;
else
    refFreq = peaks10to15.frequencies(1);
    refAmp = peaks10to15.amplitudes(1);
    refRatio = refAmp / max(mainAmp, eps);
end

saveFFTFigure(freqAxis, amp1, peaks0to50, fullfile(outDir, '06_fft_frequency_peaks.png'));

writeResultTxt( ...
    fullfile(outDir, 'final_result.txt'), ...
    dataFile, Fs, N, durationSec, overall, peakAbs, peakTime, ...
    steady, steadyMeanAbs, tfaLabels, tfaPeaks, tfaValues, ...
    recommendedLabel, recommendedValue, mainFreq, mainAmp, refFreq, refAmp, refRatio, ...
    lowCut, highCut);

writeBriefTxt( ...
    fullfile(outDir, 'analysis_result_brief.txt'), ...
    dataFile, Fs, peakAbs, peakTime, steady, steadyMeanAbs, ...
    recommendedLabel, recommendedValue, mainFreq, refFreq, refRatio);

fprintf('轧机扭矩信号分析完成，结果已保存至 mill_torque_final_analysis 文件夹。\n');

function saveRawFigure(t, torque, peakIndex, outputPath)
fig = figure('Visible', 'off', 'Color', 'w');
plot(t, torque, 'b-', 'LineWidth', 1.0);
hold on;
plot(t(peakIndex), torque(peakIndex), 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
text(t(peakIndex), torque(peakIndex), sprintf('  峰值 %.3f', torque(peakIndex)), ...
    'Color', 'r', 'FontSize', 10, 'VerticalAlignment', 'bottom');
grid on;
xlabel('时间 / s');
ylabel('扭矩');
title('原始扭矩时域信号');
exportgraphics(fig, outputPath, 'Resolution', 150);
close(fig);
end

function saveAutocorrelationFigure(lagTime, acf, outputPath)
fig = figure('Visible', 'off', 'Color', 'w');
plot(lagTime, acf, 'k-', 'LineWidth', 1.0);
grid on;
xlabel('延迟时间 / s');
ylabel('自相关系数');
title('扭矩信号归一化自相关函数');
exportgraphics(fig, outputPath, 'Resolution', 150);
close(fig);
end

function saveCompareFigure(t, rawSignal, preprocessed, denoisedSignal, mainFreq, outputPath)
fig = figure('Visible', 'off', 'Color', 'w');
tiledlayout(3, 1, 'Padding', 'compact', 'TileSpacing', 'compact');

nexttile;
plot(t, rawSignal, 'b-', 'LineWidth', 1.0);
grid on;
xlabel('时间 / s');
ylabel('扭矩');
title('原始扭矩信号');

nexttile;
plot(t, preprocessed, 'Color', [0.85, 0.40, 0.10], 'LineWidth', 1.0);
grid on;
xlabel('时间 / s');
ylabel('扭矩');
title('预处理信号');

nexttile;
plot(t, denoisedSignal, 'r-', 'LineWidth', 1.0);
grid on;
xlabel('时间 / s');
ylabel('扭矩');
title(sprintf('降噪后信号（主频约 %.3f Hz）', mainFreq));

exportgraphics(fig, outputPath, 'Resolution', 150);
close(fig);
end

function steady = pickSteadyWindow(signal, t, windowSamples, stepSamples)
starts = 1:stepSamples:(numel(signal) - windowSamples + 1);
numWindows = numel(starts);
score = zeros(numWindows, 1);
meanAbs = zeros(numWindows, 1);
stdValue = zeros(numWindows, 1);
rmsValue = zeros(numWindows, 1);
cvValue = zeros(numWindows, 1);
meanValue = zeros(numWindows, 1);
startTime = zeros(numWindows, 1);
endTime = zeros(numWindows, 1);

for i = 1:numWindows
    idx1 = starts(i);
    idx2 = idx1 + windowSamples - 1;
    seg = signal(idx1:idx2);
    meanAbs(i) = mean(abs(seg));
    meanValue(i) = mean(seg);
    stdValue(i) = std(seg, 0);
    rmsValue(i) = sqrt(mean(seg.^2));
    cvValue(i) = stdValue(i) / max(abs(meanValue(i)), eps);
    startTime(i) = t(idx1);
    endTime(i) = t(idx2);
end

score = 0.45 * normalize01(meanAbs) + ...
        0.20 * normalize01(rmsValue) + ...
        0.15 * (1 - normalize01(stdValue)) + ...
        0.20 * (1 - normalize01(cvValue));

good = score >= max(calcPercentile(score, 80), median(score)) & ...
       meanAbs >= calcPercentile(meanAbs, 60) & ...
       cvValue <= max(calcPercentile(cvValue, 55), min(cvValue) * 1.5);

if ~any(good)
    [~, bestIdx] = max(score);
    good(bestIdx) = true;
end

blocks = findBlocks(good);
bestBlock = 1;
bestBlockScore = -inf;
totalDuration = t(end) - t(1);
for i = 1:size(blocks, 1)
    a = blocks(i, 1);
    b = blocks(i, 2);
    blockDuration = endTime(b) - startTime(a);
    blockScore = 0.50 * mean(score(a:b)) + ...
                 0.25 * clamp01(blockDuration / max(totalDuration, eps)) + ...
                 0.20 * clamp01(mean(meanAbs(a:b)) / max(meanAbs)) + ...
                 0.05 * (1 - clamp01(mean(cvValue(a:b)) / max(cvValue)));
    if blockScore > bestBlockScore
        bestBlockScore = blockScore;
        bestBlock = i;
    end
end

sel = blocks(bestBlock, :);
steady.startIndex = starts(sel(1));
steady.endIndex = starts(sel(2)) + windowSamples - 1;
steady.startTime = t(steady.startIndex);
steady.endTime = t(steady.endIndex);
end

function blocks = findBlocks(mask)
mask = mask(:);
edges = diff([false; mask; false]);
startIdx = find(edges == 1);
endIdx = find(edges == -1) - 1;
blocks = [startIdx, endIdx];
end

function y = normalize01(x)
x = x(:);
mn = min(x);
mx = max(x);
if mx <= mn
    y = ones(size(x));
else
    y = (x - mn) / (mx - mn);
end
end

function y = clamp01(x)
y = max(0, min(1, x));
end

function p = calcPercentile(x, q)
x = sort(x(:));
n = numel(x);
if n == 0
    p = NaN;
    return;
end
if n == 1
    p = x;
    return;
end
pos = 1 + (n - 1) * q / 100;
i1 = floor(pos);
i2 = ceil(pos);
if i1 == i2
    p = x(i1);
else
    w = pos - i1;
    p = x(i1) * (1 - w) + x(i2) * w;
end
end

function saveTFAFigure(labels, values, outputPath)
fig = figure('Visible', 'off', 'Color', 'w');
bar(values, 'FaceColor', [0.25, 0.60, 0.82]);
grid on;
set(gca, 'XTick', 1:numel(labels), 'XTickLabel', labels);
ylabel('TFA');
title('不同峰值定义下的 TFA 对比');
for i = 1:numel(values)
    text(i, values(i), sprintf('%.3f', values(i)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9);
end
exportgraphics(fig, outputPath, 'Resolution', 150);
close(fig);
end

function saveSteadyPeakFigure(t, torque, steady, peakIndex, outputPath)
fig = figure('Visible', 'off', 'Color', 'w');
plot(t, torque, 'b-', 'LineWidth', 1.0);
hold on;
yMin = min(torque);
yMax = max(torque);
patch([steady.startTime, steady.endTime, steady.endTime, steady.startTime], ...
      [yMin, yMin, yMax, yMax], [0.95, 0.88, 0.60], ...
      'FaceAlpha', 0.35, 'EdgeColor', 'none');
plot(t, torque, 'b-', 'LineWidth', 1.0);
plot(t(peakIndex), torque(peakIndex), 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
text(t(peakIndex), torque(peakIndex), sprintf('  峰值 %.3f', torque(peakIndex)), ...
    'Color', 'r', 'FontSize', 10, 'VerticalAlignment', 'bottom');
grid on;
xlabel('时间 / s');
ylabel('扭矩');
title('原始信号、稳态段与峰值点');
legend({'原始扭矩', '稳态段', '峰值点'}, 'Location', 'best');
exportgraphics(fig, outputPath, 'Resolution', 150);
close(fig);
end

function [freqAxis, fftComplex] = computeFFTComplex(signal, Fs)
N = numel(signal);
fftComplex = fft(signal);
freqAxis = (0:N-1)' * Fs / N;
end

function [freqAxis, amplitude] = computeSingleSideFFT(signal, Fs)
N = numel(signal);
Y = fft(signal);
P2 = abs(Y / N);
amplitude = P2(1:floor(N / 2) + 1);
if numel(amplitude) > 2
    amplitude(2:end-1) = 2 * amplitude(2:end-1);
end
freqAxis = Fs * (0:floor(N / 2))' / N;
end

function peaks = getTopPeaks(freqAxis, amplitude, band, topN)
mask = freqAxis >= band(1) & freqAxis <= band(2);
f = freqAxis(mask);
a = amplitude(mask);
if isempty(f)
    peaks.frequencies = [];
    peaks.amplitudes = [];
    return;
end

[peakA, peakF] = detectLocalPeaks(f, a);
if isempty(peakA)
    [peakA, idx] = max(a);
    peakF = f(idx);
end

[peakA, order] = sort(peakA, 'descend');
peakF = peakF(order);
takeN = min(topN, numel(peakA));
peaks.frequencies = peakF(1:takeN);
peaks.amplitudes = peakA(1:takeN);
end

function [peakAmp, peakFreq] = detectLocalPeaks(freq, amp)
peakAmp = [];
peakFreq = [];
if exist('findpeaks', 'file') == 2
    try
        [peakAmp, peakFreq] = findpeaks(amp, freq); %#ok<FNDSB>
        peakAmp = peakAmp(:);
        peakFreq = peakFreq(:);
        return;
    catch
    end
end

if numel(amp) < 3
    return;
end

mask = false(size(amp));
for i = 2:numel(amp)-1
    if amp(i) >= amp(i-1) && amp(i) > amp(i+1)
        mask(i) = true;
    end
end
peakAmp = amp(mask);
peakFreq = freq(mask);
end

function saveFFTFigure(freqAxis, amplitude, peaks0to50, outputPath)
fig = figure('Visible', 'off', 'Color', 'w');
mask = freqAxis <= 50;
plot(freqAxis(mask), amplitude(mask), 'm-', 'LineWidth', 1.0);
hold on;
plot(peaks0to50.frequencies, peaks0to50.amplitudes, 'ro', 'MarkerSize', 7, 'LineWidth', 1.2);
for i = 1:numel(peaks0to50.frequencies)
    text(peaks0to50.frequencies(i), peaks0to50.amplitudes(i), ...
        sprintf(' %.2f', peaks0to50.frequencies(i)), ...
        'Color', 'r', 'FontSize', 8, 'VerticalAlignment', 'bottom');
end
grid on;
xlabel('频率 / Hz');
ylabel('幅值');
title('0~50 Hz 单边幅频谱及前 10 个峰值');
xlim([0, 50]);
exportgraphics(fig, outputPath, 'Resolution', 150);
close(fig);
end

function writeResultTxt(outputPath, dataFile, Fs, N, durationSec, overall, peakAbs, peakTime, ...
    steady, steadyMeanAbs, tfaLabels, tfaPeaks, tfaValues, recommendedLabel, recommendedValue, ...
    mainFreq, mainAmp, refFreq, refAmp, refRatio, lowCut, highCut)
fid = fopen(outputPath, 'w');
if fid == -1
    error('无法写入 final_result.txt。');
end
cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

fprintf(fid, 'data_file=%s\n', dataFile);
fprintf(fid, 'variable_name=torque15\n');
fprintf(fid, 'Fs=%.6f\n', Fs);
fprintf(fid, 'N=%d\n', N);
fprintf(fid, 'duration=%.6f\n', durationSec);
fprintf(fid, 'max=%.6f\n', overall.maxValue);
fprintf(fid, 'min=%.6f\n', overall.minValue);
fprintf(fid, 'mean=%.6f\n', overall.meanValue);
fprintf(fid, 'std=%.6f\n', overall.stdValue);
fprintf(fid, 'rms=%.6f\n', overall.rmsValue);
fprintf(fid, 'peak_abs=%.6f\n', peakAbs);
fprintf(fid, 'peak_time=%.6f\n', peakTime);
fprintf(fid, 'steady_start=%.6f\n', steady.startTime);
fprintf(fid, 'steady_end=%.6f\n', steady.endTime);
fprintf(fid, 'steady_mean_abs=%.6f\n', steadyMeanAbs);
for i = 1:numel(tfaLabels)
    fprintf(fid, '%s_peak=%.6f\n', tfaLabels{i}, tfaPeaks(i));
    fprintf(fid, '%s=%.6f\n', tfaLabels{i}, tfaValues(i));
end
fprintf(fid, 'recommended_tfa_label=%s\n', recommendedLabel);
fprintf(fid, 'recommended_tfa_value=%.6f\n', recommendedValue);
fprintf(fid, 'main_frequency=%.6f\n', mainFreq);
fprintf(fid, 'main_frequency_amplitude=%.6f\n', mainAmp);
fprintf(fid, 'reference_peak_10_15_freq=%.6f\n', refFreq);
fprintf(fid, 'reference_peak_10_15_amp=%.6f\n', refAmp);
fprintf(fid, 'reference_peak_ratio=%.6f\n', refRatio);
fprintf(fid, 'denoise_band_low=%.6f\n', lowCut);
fprintf(fid, 'denoise_band_high=%.6f\n', highCut);
fprintf(fid, 'note=若 Fs 不是真实采样频率，则频率结果仅供方法参考。\n');
end

function writeBriefTxt(outputPath, dataFile, Fs, peakAbs, peakTime, steady, steadyMeanAbs, ...
    recommendedLabel, recommendedValue, mainFreq, refFreq, refRatio)
fid = fopen(outputPath, 'w');
if fid == -1
    error('无法写入简要结果文件。');
end
cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

fprintf(fid, '轧机扭矩信号分析简要结果\n');
fprintf(fid, '========================\n');
fprintf(fid, '数据文件：%s\n', dataFile);
fprintf(fid, '采样频率 Fs：%.0f Hz\n', Fs);
fprintf(fid, '峰值扭矩：%.6f\n', peakAbs);
fprintf(fid, '峰值时间：%.6f s\n', peakTime);
fprintf(fid, '稳态段：%.6f s ~ %.6f s\n', steady.startTime, steady.endTime);
fprintf(fid, '稳态轧制扭矩：%.6f\n', steadyMeanAbs);
fprintf(fid, '推荐 TFA：%s = %.6f\n', recommendedLabel, recommendedValue);
fprintf(fid, '主扭振频率：%.6f Hz\n', mainFreq);
if isfinite(refFreq)
    fprintf(fid, '10~15 Hz 参考峰：%.6f Hz\n', refFreq);
    fprintf(fid, '参考峰与主峰幅值比：%.6f\n', refRatio);
else
    fprintf(fid, '10~15 Hz 参考峰：未检测到\n');
end
fprintf(fid, '注意：若 Fs 不是真实采样频率，则频率结果仅供方法参考。\n');
end
