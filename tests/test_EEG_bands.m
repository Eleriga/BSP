%% Test 1: Original EEG power spectral density

clear;
clc;
close all;

addpath('../src');

dataset_path = '../data/eegmat.0';

filename = fullfile(dataset_path, 'Subject00_1.edf');

[X, fs, channel_labels] = load_EEG(filename);

selected_channels = ["EEG Fp1", "EEG Fp2", "EEG O1", "EEG O2"];

T = 60;

X_selected = select_EEG(X, fs, channel_labels, selected_channels, T);

T_window = 4;
window_length = T_window*fs;
window_hamming = hamming(window_length);
number_overlap = window_length/2;
number_sample_fft = window_length;

[Pxx, f] = pwelch(X_selected, window_hamming, number_overlap, number_sample_fft, fs);

figure;
for i = 1:length(selected_channels)
    subplot(2,2,i);
    plot(f, 10*log10(Pxx(:,i)));
    title(selected_channels(i));
    xlabel('Frequency (Hz)');
    ylabel('PSD (dB/Hz)');
    xlim([0 80]);
    xline(1,'--');
    xline(4,'--');
    xline(8,'--');
    xline(13,'--');
    xline(30,'--');
    xline(45,'--r');
    grid on;
end
sgtitle('Subject 00 - Rest condition - PSD');


%% Test 2: Synthetic signal decomposition

clear;
clc;
close all;

addpath('../src');

fs = 500;
T = 60;
N = T*fs;
t = (0:N-1)'/fs;

frequencies = [2, 6, 10, 20, 38];
number_bands = length(frequencies);
X_components = zeros(N,number_bands);

for i = 1:number_bands
    X_components(:,i) = sin(2*pi*frequencies(i)*t);
end

X = sum(X_components,2);

[X_bands, band_names] = decompose_EEG(X,fs);

idx = (t >= 10) & (t < T-10);

RMSE = zeros(1,number_bands);
relative_error = zeros(1,number_bands);

for i = 1:number_bands
    X_expected = X_components(idx,i);
    X_filtered = X_bands{i}(idx,1);
    RMSE(i) = sqrt(mean((X_expected-X_filtered).^2));
    relative_error(i) = norm(X_expected-X_filtered)/norm(X_expected);
end

results = table(band_names(:), frequencies(:), RMSE(:), 100*relative_error(:), ...
    'VariableNames', {'Band','Frequency_Hz','RMSE','Relative_error_percent'});
disp(results);

idx_plot = (t >= 20) & (t < 21);

figure;
for i = 1:number_bands
    subplot(5,1,i);
    plot(t(idx_plot), X_components(idx_plot,i), '--k','LineWidth',1.5);
    hold on;
    plot(t(idx_plot), X_bands{i}(idx_plot,1));
    title(band_names(i));
    xlabel('Time (s)');
    ylabel('Amplitude');
    legend('Expected','Filtered');
    grid on;
end
sgtitle('Synthetic signal decomposition');


%% Test 3: Real EEG signal decomposition

clear;
clc;
close all;

addpath('../src');

dataset_path = '../data/eegmat.0';

filename = fullfile(dataset_path, 'Subject00_1.edf');

[X, fs, channel_labels] = load_EEG(filename);

global_channels = ["EEG Fp1", "EEG Fp2", "EEG F3", "EEG F4", "EEG F7", "EEG F8", ...
    "EEG T3", "EEG T4", "EEG C3", "EEG C4", "EEG T5", "EEG T6", "EEG P3", "EEG P4", ...
    "EEG O1", "EEG O2", "EEG Fz", "EEG Cz", "EEG Pz"];

T = 60;

X_selected = select_EEG(X, fs, channel_labels, global_channels, T);

[X_bands, band_names] = decompose_EEG(X_selected, fs);

bands = [1 4; 4 8; 8 13; 13 30; 30 45];
number_bands = size(bands,1);

T_window = 4;
window_length = T_window*fs;
window_hamming = hamming(window_length);
number_overlap = window_length/2;
number_sample_fft = window_length;

idx = 10*fs+1 : 50*fs;

[Pxx_original, f] = pwelch(X_selected(idx,:), window_hamming, number_overlap, number_sample_fft, fs);

channel_idx_for_visualization = find(global_channels == "EEG O2");

mean_in_band_power = zeros(number_bands,1);
min_in_band_power = zeros(number_bands,1);

figure;

for i = 1:number_bands
    X_filtered = X_bands{i};
    assert(isequal(size(X_filtered),size(X_selected)));
    assert(all(isfinite(X_filtered(:))));
    [Pxx_filtered, ~] = pwelch(X_filtered(idx,:), window_hamming, number_overlap, number_sample_fft, fs);
    idx_band = (f >= bands(i,1)) & (f <= bands(i,2));
    total_power = sum(Pxx_filtered,1);
    band_power = sum(Pxx_filtered(idx_band,:),1);
    assert(all(total_power > 0));
    power_percentage = 100*band_power./total_power;
    mean_in_band_power(i) = mean(power_percentage);
    min_in_band_power(i) = min(power_percentage);

    subplot(5,1,i);
    plot(f, 10*log10(Pxx_original(:,channel_idx_for_visualization)), '--k');
    hold on;
    plot(f, 10*log10(Pxx_filtered(:,channel_idx_for_visualization)), 'b');
    xline(bands(i,1),'--r');
    xline(bands(i,2),'--r');
    title(band_names(i));
    xlabel('Frequency (Hz)');
    ylabel('PSD (dB/Hz)');
    xlim([0 60]);
    legend('Original','Filtered');
    grid on;
end

sgtitle('Subject 00 - EEG O2 - Frequency decomposition');

results = table(band_names(:), mean_in_band_power, min_in_band_power, ...
    'VariableNames', {'Band','Mean_in_band_power_percent', 'Min_in_band_power_percent'});
disp(results);

%% Test 4: Filtering boundary effects

clear;
clc;
close all;

addpath('../src');

dataset_path = '../data/eegmat.0';

filename = fullfile(dataset_path, 'Subject00_1.edf');

[X, fs, channel_labels] = load_EEG(filename);

selected_channels = ["EEG Fp1", "EEG Fp2", "EEG O1", "EEG O2"];

T = 60;
N = T*fs;
T_full = size(X,1)/fs;

X_full = select_EEG(X, fs, channel_labels, selected_channels, T_full);

X_A = X_full(1:N,:);
[X_bands_A, band_names] = decompose_EEG(X_A, fs);
[X_bands_B, ~] = decompose_EEG(X_full, fs);

number_bands = length(band_names);

t = (0:N-1)'/fs;

idx_central = (t >= 10) & (t < 50);
idx_final = (t >= 50);

error_central = zeros(number_bands,1);
error_final = zeros(number_bands,1);

channel_idx_for_visualization = find(selected_channels == "EEG O2");

figure;

for i = 1:number_bands
    Y_A = X_bands_A{i};
    Y_B = X_bands_B{i}(1:N,:);
    E = Y_A - Y_B;
    error_central(i) = 100 * norm(E(idx_central,:),'fro') / norm(Y_B(idx_central,:),'fro');
    error_final(i) = 100 * norm(E(idx_final,:),'fro') / norm(Y_B(idx_final,:),'fro');

    subplot(5,1,i);
    plot(t, abs(E(:,channel_idx_for_visualization)));
    xline(10,'--');
    xline(50,'--');
    title(band_names(i));
    xlabel('Time (s)');
    ylabel('Absolute error (\muV)');
    xlim([0 T]);
    grid on;
end
sgtitle('Boundary effects - EEG O2');

results = table(band_names(:), error_central, error_final, ...
    'VariableNames', {'Band','Central_error_percent', 'Final_error_percent'});
disp(results);
