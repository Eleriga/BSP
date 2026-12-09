% The function divides EEG signals into consecutive
% non-overlapping temporal segments.
%It takes as input:
%   X: original [NxM] EEG signal matrix
%   fs: sampling frequency
%   T_segment: segment duration 
%It returns:
%   X_segments: cell array containing the EEG segments

function X_segments = segment_EEG(X, fs, T_segment)

N = size(X,1);
N_segment = T_segment*fs;

if N_segment < 1 || N_segment ~= round(N_segment)
    error('The segment length must be a positive integer.');
end

number_segments = N/N_segment;

X_segments = cell(1,number_segments);

for i = 1:number_segments
    start_idx = (i-1)*N_segment+1;
    end_idx = i*N_segment;
    X_segments{i} = X(start_idx:end_idx,:);
end

end