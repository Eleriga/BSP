% The function computes the null distribution of PC-entropy
% using phase-randomized surrogate signals.
%It takes as input:
%   X: an [NxM] real-valued signal matrix
%   Q: number of surrogate realizations
%It returns:
%   pce_null: a [Qx1] vector of PC-entropy values

function pce_null = pce_null_distribution(X,Q)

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

if M < 2
    error('X must contain at least two channels.');
end

if sum(var(double(X),0,1)) <= 0
    error('X must have positive total variance.');
end

if ~isnumeric(Q) || ~isscalar(Q) || ~isreal(Q) || ~isfinite(Q) || Q < 1 || Q ~= round(Q)
    error('Q must be a positive integer.');
end

pce_null = zeros(Q,1);

for q = 1:Q

    X_surrogate = surrogate_signal(X);
    pce_null(q) = pc_entropy(X_surrogate);

end

end
