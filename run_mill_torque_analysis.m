clear;
clc;

% 如果教师提供了真实采样频率，应修改这里。
Fs = 1000;
mainFreqHint = 9.189908;

outDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(outDir);

dataFile = '';
dataCandidates = {
    fullfile(rootDir, 'matlab15.mat')
    fullfile(rootDir, 'matlab3.mat')
    fullfile(rootDir, '轧机扭振-一热轧F2轧机', 'matlab15.mat')
    fullfile(rootDir, '轧机扭振-一热轧F2轧机', 'matlab3.mat')
    };
for i = 1:numel(dataCandidates)
    if isfile(dataCandidates{i})
        dataFile = dataCandidates{i};
        break;
    end
end
if isempty(dataFile)
    error('未找到 matlab15.mat 或 matlab3.mat。');
end

info = whos('-file', dataFile);
names = {info.name};
torqueVars = names(startsWith(names, 'torque'));
if isempty(torqueVars)
    error('MAT 文件中没有 torque* 变量。');
end
variableName = torqueVars{1};

S = load(dataFile, variableName);
torque = S.(variableName);
if isempty(torque) || ~isnumeric(torque)
    error('%s 无法用于分析。', variableName);
end

torque = torque(:);
if any(~isfinite(torque))
    error('%s 含有 NaN 或 Inf。', variableName);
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
    dataFile, variableName, Fs, N, durationSec, overall, peakAbs, peakTime, ...
    steady, steadyMeanAbs, tfaLabels, tfaPeaks, tfaValues, ...
    recommendedLabel, recommendedValue, mainFreq, mainAmp, refFreq, refAmp, refRatio, ...
    lowCut, highCut);

writeBriefTxt( ...
    fullfile(outDir, 'analysis_result_brief.txt'), ...
    dataFile, variableName, Fs, peakAbs, peakTime, steady, steadyMeanAbs, ...
    recommendedLabel, recommendedValue, mainFreq, refFreq, refRatio);

writeMethodExplainTxt( ...
    fullfile(outDir, 'analysis_method_explain.txt'), ...
    dataFile, variableName, ...
    Fs, N, durationSec, ...
    lowCut, highCut, mainFreqHint, ...
    overall, peakAbs, peakTime, ...
    steady, steadyMeanAbs, steadyMean, steadyStd, steadyRms, steadyCv, ...
    tfaLabels, tfaPeaks, tfaValues, recommendedLabel, recommendedValue, ...
    mainFreq, mainAmp, refFreq, refAmp, refRatio, ...
    p99, p995, p999);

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

function writeResultTxt(outputPath, dataFile, variableName, Fs, N, durationSec, overall, peakAbs, peakTime, ...
    steady, steadyMeanAbs, tfaLabels, tfaPeaks, tfaValues, recommendedLabel, recommendedValue, ...
    mainFreq, mainAmp, refFreq, refAmp, refRatio, lowCut, highCut)
fid = fopen(outputPath, 'w');
if fid == -1
    error('无法写入 final_result.txt。');
end
cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

fprintf(fid, 'data_file=%s\n', dataFile);
fprintf(fid, 'variable_name=%s\n', variableName);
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

function writeBriefTxt(outputPath, dataFile, variableName, Fs, peakAbs, peakTime, steady, steadyMeanAbs, ...
    recommendedLabel, recommendedValue, mainFreq, refFreq, refRatio)
fid = fopen(outputPath, 'w');
if fid == -1
    error('无法写入简要结果文件。');
end
cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

fprintf(fid, '轧机扭矩信号分析简要结果\n');
fprintf(fid, '========================\n');
fprintf(fid, '数据文件：%s\n', dataFile);
fprintf(fid, '分析变量：%s\n', variableName);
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

function writeMethodExplainTxt(outputPath, dataFile, variableName, Fs, N, durationSec, ...
    lowCut, highCut, mainFreqHint, ...
    overall, peakAbs, peakTime, ...
    steady, steadyMeanAbs, steadyMean, steadyStd, steadyRms, steadyCv, ...
    tfaLabels, tfaPeaks, tfaValues, recommendedLabel, recommendedValue, ...
    mainFreq, mainAmp, refFreq, refAmp, refRatio, ...
    p99, p995, p999)
fid = fopen(outputPath, 'w');
if fid == -1
    error('无法写入分析方法说明文件。');
end
cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

fprintf(fid, 'run_mill_torque_analysis.m 计算说明与参数意义\n');
fprintf(fid, '=============================================\n\n');
fprintf(fid, '数据文件：%s\n', dataFile);
fprintf(fid, '分析变量：%s\n\n', variableName);

fprintf(fid, '[一] 数据与基础统计\n');
fprintf(fid, '1) 时间轴计算：t = (0:N-1)/Fs\n');
fprintf(fid, '   - 当前 Fs = %.6f Hz, N = %d, 总时长 = %.6f s\n', Fs, N, durationSec);
fprintf(fid, '   - 意义：把离散样本映射到物理时间，后续峰值时刻、稳态区间、频率分析都依赖此轴。\n');
fprintf(fid, '2) 基础统计：max/min/mean/std/rms 直接对 torque15 计算。\n');
fprintf(fid, '   - max = %.6f, min = %.6f, mean = %.6f, std = %.6f, rms = %.6f\n', ...
    overall.maxValue, overall.minValue, overall.meanValue, overall.stdValue, overall.rmsValue);
fprintf(fid, '   - 意义：描述扭矩整体水平、波动强度、能量大小。\n');
fprintf(fid, '3) 峰值点：peak_abs = max(abs(torque))，峰值时刻 peak_time 由该点索引映射得到。\n');
fprintf(fid, '   - peak_abs = %.6f, peak_time = %.6f s\n', peakAbs, peakTime);
fprintf(fid, '   - 意义：反映极端载荷冲击，是安全裕度校核的核心输入。\n\n');

fprintf(fid, '[二] 图像数据是怎么来的\n');
fprintf(fid, '图1 01_raw_torque_signal.png\n');
fprintf(fid, '   - 数据：原始 torque15 随时间绘制，并标记峰值点。\n');
fprintf(fid, '   - 意义：看整体工况与瞬时冲击位置。\n');
fprintf(fid, '图2 02_autocorrelation.png\n');
fprintf(fid, '   - 预处理：preprocessed = detrend(torque - mean(torque))。\n');
fprintf(fid, '   - 自相关：acf = xcorr(preprocessed, ''coeff'')，横轴 lag/Fs。\n');
fprintf(fid, '   - 意义：识别周期性与相干结构，辅助判断扭振是否明显。\n');
fprintf(fid, '图3 03_denoised_signal_compare.png\n');
fprintf(fid, '   - 方法：FFT 后仅保留主频提示附近窄带分量，再 IFFT 得到 denoisedSignal。\n');
fprintf(fid, '   - 当前主频提示 = %.6f Hz，带通保留范围 = [%.6f, %.6f] Hz\n', mainFreqHint, lowCut, highCut);
fprintf(fid, '   - 意义：突出主导振动成分，便于与原信号对照。\n');
fprintf(fid, '图4 04_tfa_comparison.png\n');
fprintf(fid, '   - 先算稳态平均绝对扭矩 steady_mean_abs，再算不同峰值定义下 TFA = peak/steady_mean_abs。\n');
fprintf(fid, '   - 意义：比较“最极端峰值”与“统计稳健峰值”对安全系数的影响。\n');
fprintf(fid, '图5 05_raw_with_steady_and_peak.png\n');
fprintf(fid, '   - 数据：原始时域信号 + 自动稳态区间着色 + 峰值点。\n');
fprintf(fid, '   - 意义：直接查看稳态判定是否合理，峰值是否发生在稳态内/外。\n');
fprintf(fid, '图6 06_fft_frequency_peaks.png\n');
fprintf(fid, '   - 方法：单边幅频谱，0~50 Hz 内取前10个峰。\n');
fprintf(fid, '   - 意义：定位主扭振频率及低频结构，支持传动链动态诊断。\n\n');

fprintf(fid, '[三] 稳态段参数怎么计算、有什么意义\n');
fprintf(fid, '1) 滑窗设置：窗口 %.3f s，步长 %.3f s（脚本内固定 5.0 s 和 0.5 s）。\n', 5.0, 0.5);
fprintf(fid, '2) 每个窗口计算 meanAbs、rms、std、cv(std/|mean|)。\n');
fprintf(fid, '3) 综合评分：\n');
fprintf(fid, '   score = 0.45*norm(meanAbs) + 0.20*norm(rms) + 0.15*(1-norm(std)) + 0.20*(1-norm(cv))\n');
fprintf(fid, '   再结合分位阈值筛选“好窗口”，并按连续块综合评分选最终稳态段。\n');
fprintf(fid, '4) 当前稳态结果：\n');
fprintf(fid, '   - 稳态区间 = %.6f s ~ %.6f s\n', steady.startTime, steady.endTime);
fprintf(fid, '   - steady_mean_abs = %.6f\n', steadyMeanAbs);
fprintf(fid, '   - steady_mean = %.6f, steady_std = %.6f, steady_rms = %.6f, steady_cv = %.6f\n', ...
    steadyMean, steadyStd, steadyRms, steadyCv);
fprintf(fid, '5) 意义：稳态段代表正常轧制的基准负载，用于归一化峰值与计算 TFA。\n\n');

fprintf(fid, '[四] TFA 参数怎么计算、有什么意义\n');
fprintf(fid, '定义：TFA = 峰值扭矩 / 稳态平均绝对扭矩。\n');
fprintf(fid, '峰值来源：\n');
fprintf(fid, '   - TFA_max  使用 |torque| 最大值\n');
fprintf(fid, '   - TFA_99   使用 |torque| 的 99%% 分位\n');
fprintf(fid, '   - TFA_995  使用 |torque| 的 99.5%% 分位\n');
fprintf(fid, '   - TFA_999  使用 |torque| 的 99.9%% 分位\n');
fprintf(fid, '当前分位峰值：p99 = %.6f, p995 = %.6f, p999 = %.6f\n', p99, p995, p999);
for i = 1:numel(tfaLabels)
    fprintf(fid, '   - %s_peak = %.6f, %s = %.6f\n', tfaLabels{i}, tfaPeaks(i), tfaLabels{i}, tfaValues(i));
end
fprintf(fid, '推荐值：%s = %.6f\n', recommendedLabel, recommendedValue);
fprintf(fid, '意义：TFA 越大，说明瞬态冲击相对稳态越强，疲劳与过载风险越高。\n');
fprintf(fid, '      99.5%% 分位通常比 max 更稳健，能降低偶发尖峰对结论的过度放大。\n\n');

fprintf(fid, '[五] 频率参数怎么计算、有什么意义\n');
fprintf(fid, '1) 对 preprocessed 做单边 FFT，得到频率-幅值谱。\n');
fprintf(fid, '2) 在 5~30 Hz 内选幅值最大峰作为主扭振频率 main_frequency。\n');
fprintf(fid, '   - main_frequency = %.6f Hz, main_amp = %.6f\n', mainFreq, mainAmp);
fprintf(fid, '3) 在 10~15 Hz 内取参考峰（如存在）并计算相对主峰比值。\n');
if isfinite(refFreq)
    fprintf(fid, '   - reference_freq_10_15 = %.6f Hz, reference_amp = %.6f, ratio = %.6f\n', ...
        refFreq, refAmp, refRatio);
else
    fprintf(fid, '   - 10~15 Hz 未检测到参考峰。\n');
end
fprintf(fid, '4) 意义：\n');
fprintf(fid, '   - 主频反映主导扭振模态，可用于判断是否接近结构/工艺激励频率。\n');
fprintf(fid, '   - 10~15 Hz 参考峰用于对照特定经验频带的能量占比。\n\n');

fprintf(fid, '[六] 结果使用建议\n');
fprintf(fid, '1) 若有真实采样频率，优先替换脚本中的 Fs；频率结果对 Fs 很敏感。\n');
fprintf(fid, '2) 工程报告中建议同时给出 TFA_max 与 TFA_995，分别代表保守上限和稳健评估。\n');
fprintf(fid, '3) 若主频长期集中在同一频带且 TFA 偏大，应结合机架/传动链做共振与冲击源排查。\n');
end
