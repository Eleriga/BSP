% The function evaluates the statistical significance
% of an observed PC-entropy value.
%It takes as input:
%   pce: original PC-entropy
%   pce_null: null distribution of PC-entropy
%   alpha: significance level
%It returns:
%   threshold: lower significance threshold (mean - 2 SD)
%   z_score: standardized PC-entropy
%   p_value: empirical lower-tailed p-value
%   is_significant: logical significance decision

function [threshold, z_score, p_value, is_significant_threshold, is_significant_pvalue] = pce_significance(pce, pce_null, alpha)

tol = 1e-12;

if ~isnumeric(pce) || ~isscalar(pce) || ...
        ~isreal(pce) || ~isfinite(pce) || ...
        pce < -tol || pce > 1+tol
    error('pce must be a real scalar between 0 and 1.');
end

if ~isnumeric(pce_null) || ~isvector(pce_null) || ...
        ~isreal(pce_null) || numel(pce_null) < 2 || ...
        any(~isfinite(pce_null(:))) || ...
        any(pce_null(:) < -tol) || ...
        any(pce_null(:) > 1+tol)
    error('pce_null must contain at least two valid PCE values.');
end

if ~isnumeric(alpha) || ~isscalar(alpha) || ...
        ~isreal(alpha) || ~isfinite(alpha) || ...
        alpha <= 0 || alpha >= 1
    error('alpha must be strictly between 0 and 1.');
end

null_mean = mean(pce_null);
null_std = std(pce_null);

threshold = null_mean - 2*null_std;

if null_std == 0
    z_score = NaN;
else
    z_score = (pce - null_mean) / null_std;
end

p_value = (1 + sum(pce_null <= pce))/(length(pce_null)+1);

is_significant_threshold = pce < threshold;
is_significant_pvalue = p_value <= alpha;

end
