% The function computes PC-entropy for each frequency band
% and temporal segment of an EEG recording.
%It takes as input:
%   filename: EDF file path
%   selected_channels: EEG channels to analyze
%   T: recording duration in seconds
%   T_segment: segment duration in seconds
%It returns:
%   pce_segments: PC-entropy values for each segment and band
%   pce_mean: average PC-entropy for each frequency band
%   band_names: frequency band names

function [pce_segments, pce_mean, band_names] = compute_EEG_pce(filename, selected_channels, T, T_segment)

[X, fs, channel_labels] = load_EEG(filename);

if fs ~= 500
    error('Unexpected EEG sampling frequency.');
end

X_selected = select_EEG(X, fs, channel_labels, selected_channels, T);
[X_bands, band_names] = decompose_EEG(X_selected, fs);
number_bands = length(band_names);
number_segments = T/T_segment;

if number_segments < 1 
    error('Invalid number of segments.');
end

pce_segments = zeros(number_segments, number_bands);

for i = 1:number_bands
    X_filtered = X_bands{i};
    X_segments = segment_EEG(X_filtered, fs, T_segment);

    for j = 1:number_segments
        pce_segments(j,i) = pc_entropy(X_segments{j});
    end
end

pce_mean = mean(pce_segments,1);

end
