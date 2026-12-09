% The function decomposes EEG signals into five frequency bands.
%It takes as input:
%   X: original [NxM] EEG signal matrix
%   fs: sampling frequency
%It returns:
%   X_bands: cell array containing the filtered signals
%   band_names: names of the frequency bands

function [X_bands, band_names] = decompose_EEG(X, fs)

band_names = ["Delta", "Theta", "Alpha", "Beta", "Gamma"];
bands = [1 4; 4 8; 8 13; 13 30; 30 45];

order = 4;

f_Nyquist = fs/2;
if any(bands(:) >= f_Nyquist)
    error('Cutoff frequencies must be below the Nyquist frequency.');
end

number_bands = size(bands,1);
X_bands = cell(1,number_bands);

for i = 1:number_bands
    normalized_cutoff_frequencies = bands(i,:)./f_Nyquist;
    [z, p, k] = butter(order,normalized_cutoff_frequencies,"bandpass");
    [sos, g] = zp2sos(z, p, k, "down");
    X_filtered = filtfilt(sos, g, X);
    if any(~isfinite(X_filtered(:)))
        error('Filtered signals must contain only finite values.');
    end
    X_bands{i} = X_filtered;
end

end
