%% Test 1: EEG segmentation validation

clear; 
clc; 
close all;

addpath('../src');

dataset_path = '../data/eegmat.0';

filename = fullfile(dataset_path,'Subject00_1.edf');

[X, fs, channel_labels] = load_EEG(filename);

global_channels = ["EEG Fp1", "EEG Fp2", "EEG F3", "EEG F4", "EEG F7", "EEG F8", ...
    "EEG T3", "EEG T4", "EEG C3", "EEG C4", "EEG T5", "EEG T6", "EEG P3", "EEG P4", ...
    "EEG O1", "EEG O2", "EEG Fz", "EEG Cz", "EEG Pz"];

T = 60;
T_segment = 10;

X_selected = select_EEG(X, fs, channel_labels, global_channels, T);
[X_bands, band_names] = decompose_EEG(X_selected, fs);
number_bands = length(band_names);

expected_segments = T/T_segment;
expected_samples = T_segment*fs;
expected_channels = length(global_channels);

for i = 1:number_bands
    X_filtered = X_bands{i};
    X_segments = segment_EEG(X_filtered, fs, T_segment);
    assert(length(X_segments) == expected_segments);

    for j = 1:length(X_segments)
        assert(isequal(size(X_segments{j}), [expected_samples, expected_channels]));
    end

    X_reconstructed = vertcat(X_segments{:});
    assert(isequal(X_reconstructed, X_filtered));
    fprintf('%s: all checks passed.\n', band_names(i));

end