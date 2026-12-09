% The function loads EEG signals from an EDF file
%It takes as input:
%   filename: path to the EDF file
%It returns:
%   X: an [NxM] signal matrix
%   fs: sampling frequency
%   channel_labels: original channel labels

function [X, fs, channel_labels] = load_EEG(filename)

if ~isfile(filename)
    error("The file doesn't exist.");
end

info = edfinfo(filename);
data = edfread(filename);

channel_labels = info.SignalLabels;

fs_channel = info.NumSamples./seconds(info.DataRecordDuration);
if any(fs_channel ~= fs_channel(1))
    error('Channels have different sampling frequencies.');
end
fs = fs_channel(1);

M = info.NumSignals;
duration = info.NumDataRecords * seconds(info.DataRecordDuration);
N = duration * fs;

X = zeros(N,M);

for i = 1:M
    channel_data = cell2mat(data{:,i});
    X(:,i) = channel_data;
end

if any(~isfinite(X(:)))
    error('X must contain only finite values.');
end

end
