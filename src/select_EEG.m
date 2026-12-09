% The function selects EEG channels and a temporal segment.
%It takes as input:
%   X: original [NxM] signal matrix
%   fs: sampling frequency
%   channel_labels: original channel labels
%   selected_channels: required channel labels (global channel or frontal channel)
%   T: required duration in seconds
%It returns:
%   X_selected: selected EEG signal matrix

function X_selected = select_EEG(X, fs, channel_labels, selected_channels, T)

[found, channel_idx] = ismember(selected_channels, channel_labels);
if ~all(found)
    error('One or more required EEG channels are missing.');
end

X_selected = X(:,channel_idx);
N_selected = T*fs;

if size(X_selected,1) < N_selected
    error("The recording is shorter than the required duration");
end

X_selected = X_selected(1:N_selected,:);

end
