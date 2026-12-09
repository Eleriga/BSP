%% Test 1: Validation of EEG PC-entropy

clear; 
clc; 
close all;

addpath('../src');

dataset_path = '../data/eegmat.0';

filename_rest = fullfile(dataset_path,'Subject00_1.edf');
filename_task = fullfile(dataset_path,'Subject00_2.edf');

global_channels = ["EEG Fp1", "EEG Fp2", "EEG F3", "EEG F4", "EEG F7", "EEG F8", ...
    "EEG T3", "EEG T4", "EEG C3", "EEG C4", "EEG T5", "EEG T6", "EEG P3", "EEG P4", ...
    "EEG O1", "EEG O2", "EEG Fz", "EEG Cz", "EEG Pz"];

frontal_channels = ["EEG Fp1", "EEG Fp2", "EEG F7", "EEG F3", "EEG Fz", "EEG F4", "EEG F8"];

T = 60;
T_segment = 10;

filenames = {filename_rest, filename_task};
channel_sets = {global_channels, frontal_channels};

condition_names = ["Rest", "Task"];
region_names = ["Global", "Frontal"];

expected_segments = T/T_segment;
expected_bands = 5;

tol = 1e-12;

for i = 1:length(channel_sets)
    for j = 1:length(filenames)
        [pce_segments, pce_mean, band_names] = compute_EEG_pce(filenames{j}, channel_sets{i}, T, T_segment);
        
        assert(isequal(size(pce_segments), [expected_segments, expected_bands]), ...
            'Incorrect segment PC-entropy dimensions.');
        assert(isequal(size(pce_mean), [1, expected_bands]), ...
            'Incorrect mean PC-entropy dimensions.');
        assert(all(isfinite(pce_segments(:))), 'Non-finite PC-entropy values.');
        assert(all(isfinite(pce_mean)), 'Non-finite mean PC-entropy values.');
        assert(all(pce_segments(:) >= -tol & pce_segments(:) <= 1+tol), ...
            'PC-entropy values outside the expected range.');
        assert(all(abs(pce_mean - sum(pce_segments,1)/expected_segments) < tol), ...
            'Incorrect mean PC-entropy.');
        fprintf('%s - %s: all checks passed.\n', region_names(i), condition_names(j));
    end
end

%% Test 2: Visualization of EEG PC-entropy

clear; 
clc; 
close all;

addpath('../src');

dataset_path = '../data/eegmat.0';

filename_rest = fullfile(dataset_path,'Subject00_1.edf');
filename_task = fullfile(dataset_path,'Subject00_2.edf');

global_channels = ["EEG Fp1", "EEG Fp2", "EEG F3", "EEG F4", "EEG F7", "EEG F8", ...
    "EEG T3", "EEG T4", "EEG C3", "EEG C4", "EEG T5", "EEG T6", "EEG P3", "EEG P4", ...
    "EEG O1", "EEG O2", "EEG Fz", "EEG Cz", "EEG Pz"];

frontal_channels = ["EEG Fp1", "EEG Fp2", "EEG F7", "EEG F3", "EEG Fz", "EEG F4", "EEG F8"];

T = 60;
T_segment = 10;

channel_sets = {global_channels, frontal_channels};
region_names = ["Global", "Frontal"];

segment_times = T_segment/2:T_segment:T-T_segment/2;

for i = 1:length(channel_sets)

    [pce_segments_rest, pce_mean_rest, band_names] = compute_EEG_pce(filename_rest, channel_sets{i}, T, T_segment);
    [pce_segments_task, pce_mean_task, ~] = compute_EEG_pce(filename_task, channel_sets{i}, T, T_segment);

    figure;
    for j = 1:length(band_names)
        subplot(5,1,j);
        plot(segment_times, pce_segments_rest(:,j), '-ob', 'LineWidth', 1.5);
        hold on;
        plot(segment_times, pce_segments_task(:,j), '-or', 'LineWidth', 1.5);
        title(band_names(j));
        xlabel('Time (s)');
        ylabel('PC-entropy');
        legend('Rest','Task');
        ylim([0 1]);
        xlim([0 T]);
        grid on;
    end
    sgtitle("Subject 00 - " + region_names(i) + " - Temporal analysis");

    figure;
    bar([pce_mean_rest(:), pce_mean_task(:)]);
    xticks(1:length(band_names));
    xticklabels(band_names);
    ylabel('Mean PC-entropy');
    legend('Rest','Task');
    ylim([0 1]);
    grid on;
    title("Subject 00 - " + region_names(i) + " - Spectral analysis");

    pce_difference = pce_mean_task - pce_mean_rest;
    results = table(band_names(:), pce_mean_rest(:), pce_mean_task(:), pce_difference(:), ...
        'VariableNames', {'Band','PCE_Rest','PCE_Task','Difference'});
    disp(region_names(i));
    disp(results);

end