% The function generates phase-randomized surrogate signals
% preserving the power spectrum of each original channel.
%It takes as input:
%   X: an [NxM] real-valued signal matrix
%It returns:
%   X_surrogate: an [NxM] surrogate signal matrix
function X_surrogate = surrogate_signal(X)

if ~isnumeric(X) || ~isreal(X) || ~ismatrix(X)
    error('X must be a real-valued numeric matrix.');
end

if any(~isfinite(X(:)))
    error('X must contain only finite values.');
end

[N, M] = size(X);

if N < 3
    error('X must contain at least three time samples.');
end

if M < 1
    error('X must contain at least one channel.');
end

F = fft(X, [], 1);

A = abs(F);

if mod(N,2) == 0
    positive_idx = 2:N/2;
    negative_idx = (N/2)+2:N;
else
    positive_idx = 2:(N+1)/2;
    negative_idx = (N+3)/2:N;
end

n_pairs = length(positive_idx);

random_phases = 2*pi*rand(n_pairs,M);

F_surrogate = F;
F_surrogate(positive_idx,:) = A(positive_idx,:) .* exp(1i*random_phases);
F_surrogate(negative_idx,:) = conj(flipud(F_surrogate(positive_idx,:)));

X_surrogate = ifft(F_surrogate, [], 1,'symmetric');

end
