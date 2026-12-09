%The function, given a multi-channel signal represented by an [NxM] matrix
%(where: N is the number of temporal samples; M is the number of channels),
%returns a principal component entropy metric, the eigenvalues and the normalized_eigenvalues
function [pce, eigenvalues, normalized_eigenvalues] = pc_entropy(X)

if ~isnumeric(X) || ~isreal(X) || ~ismatrix(X) || isempty(X)
    error("Input must be a non-empty real numeric matrix");
end

if any(~isfinite(X(:)))
    error("Input must not contain NaN or Inf values");
end

X = double(X);

[N,M] = size(X);
if N < 2 
    error("The number of temporal samples must be at least 2");
end
if M < 2 
    error("The number of channels must be at least 2");
end

X_mean = mean(X,1);
X_centered = X - X_mean;

C = (X_centered.' * X_centered)/(N-1);

eigenvalues = sort(eig(C),'descend');
scale = max(abs(eigenvalues));
tol = M * eps(scale);
if any(eigenvalues < -tol)
    error("Covariance matrix has significantly negative eigenvalues");
end
eigenvalues(eigenvalues < 0) = 0;

sum_eigenvalues = sum(eigenvalues);
if sum_eigenvalues == 0
    error("The sum of eigenvalues must be nonzero");
end
normalized_eigenvalues = eigenvalues/sum_eigenvalues;

positive_eigenvalues = normalized_eigenvalues > 0;
H = -sum(normalized_eigenvalues(positive_eigenvalues).*log2(normalized_eigenvalues(positive_eigenvalues)));

pce = H/log2(M);
end