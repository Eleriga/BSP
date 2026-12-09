% The function applies the Benjamini-Hochberg FDR correction.
%It takes as input:
%   p_values: array of unadjusted p-values
%It returns:
%   q_values: array of adjusted p-values

function q_values = fdr_correction(p_values)

original_size = size(p_values);
p = p_values(:);
m = length(p);

[p_sorted, sorted_idx] = sort(p,'ascend');

ranks = (1:m)';
q_sorted = p_sorted .* m ./ ranks;

for i = m-1:-1:1
    q_sorted(i) = min(q_sorted(i),q_sorted(i+1));
end
q_sorted = min(q_sorted,1);

q = zeros(m,1);
q(sorted_idx) = q_sorted;
q_values = reshape(q,original_size);

end