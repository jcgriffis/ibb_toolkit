function [stat, pval] = mass_uni_brunner_munzel(Y, G, sidedness)

% Vectorized Brunner-Munzel tests
%
% stat(g, j) is the Brunner-Munzel statistic comparing Y(G(:,k)==0) (group x) with Y(G(:,k)==1) (group y),
% for every column k of G, i.e., the same result as approxbrunnermunzel(Y(G(:,k)==0), Y(G(:,k)==1), sidedness)
% but computed for all columns with matrix products.
%
% With C(i,k) = [Y(k) < Y(i)] + 0.5*[Y(k) == Y(i)], the pooled rank of observation i is sum(C(i,:)) + 0.5,
% and the difference between its pooled and within-group rank is the (tie-adjusted) number of observations
% in the OTHER group below it, (C*G)(i) for i in group x and (C*(1-G))(i) for i in group y. The Brunner-Munzel
% variances are the variances of these placements within each group. C depends only on Y, so a permutation
% test (permuting Y) is equivalent to permuting the rows of G with Y (and C) fixed.
%
% Groups that do not overlap get stat = +/-Inf and the exact permutation p-value of complete separation
% (1/nchoosek(n, ny) one-sided, at most 2/nchoosek(n, ny) two-sided) rather than p = 0.
%
% Inputs:
%   Y         - n x 1 outcome
%   G         - n x n_col 0/1 group indicators (1 = group y, e.g., lesioned; 0 = group x, e.g., spared)
%   sidedness - 1: two-sided; 2 and 3: one-sided (as in approxbrunnermunzel)
% Outputs:
%   stat, pval - n_col x 1 (pval only computed if requested)
%
% Joseph Griffis 2024

Y = Y(:);

% Process columns in chunks so that the n x n_col intermediate matrices stay small
max_cols = max(1, floor(2e6 / numel(Y)));
if size(G, 2) > max_cols
    n_col = size(G, 2);
    stat = zeros(n_col, 1);
    pval = zeros(n_col, 1);
    for s = 1:max_cols:n_col
        cols = s:min(s + max_cols - 1, n_col);
        if nargout > 1
            [stat(cols), pval(cols)] = mass_uni_brunner_munzel(Y, G(:, cols), sidedness);
        else
            stat(cols) = mass_uni_brunner_munzel(Y, G(:, cols), sidedness);
        end
    end
    return
end

G = double(G);
H = 1 - G;
C = double(Y' < Y) + 0.5 .* double(Y' == Y);   % C(i,k) = [Y(k) < Y(i)] + 0.5*[Y(k) == Y(i)]
c = sum(C, 2);
R = c + 0.5;                                    % pooled (tied) ranks

ny = sum(G, 1);
nx = sum(H, 1);
Px = C * G;          % for observations in group x: placements among group y
Py = c - Px;         % for observations in group y: placements among group x (= C*H)

% Within-group variances of the placements (exact: placements are multiples of 0.5)
vx = (sum(H .* Px.^2, 1) - sum(H .* Px, 1).^2 ./ nx) ./ (nx - 1);
vy = (sum(G .* Py.^2, 1) - sum(G .* Py, 1).^2 ./ ny) ./ (ny - 1);

sum_ry = R' * G;
my = sum_ry ./ ny;
mx = (sum(R) - sum_ry) ./ nx;

nvx = nx .* vx;
nvy = ny .* vy;
nv = nvx + nvy;
stat = nx .* ny ./ (nx + ny) .* (my - mx) ./ sqrt(nv);

% Non-overlapping groups (as in approxbrunnermunzel)
pst = (my - (ny + 1) * 0.5) ./ nx;
all_above = abs(pst - 1) < 1e-10;
all_below = abs(pst) < 1e-10;
stat(all_above) = Inf;
stat(all_below) = -Inf;
stat = stat(:);

if nargout > 1
    df = nv .* nv ./ (nvx .* nvx ./ (nx - 1) + nvy .* nvy ./ (ny - 1));
    df = df(:);
    switch sidedness
        case 1
            pval = tcdf(abs(stat), df, 'upper') * 2;
        case 2
            pval = tcdf(stat, df);
        case 3
            pval = tcdf(stat, df, 'upper'); % (1 - tcdf rounds to 0 for large statistics)
        otherwise
            error('sidedness must be 1, 2 or 3');
    end
    % Non-overlapping groups: the statistic is +/-Inf and the t approximation does not apply. Rather than
    % p = 0 (which survives any multiple-comparisons correction, however small the groups), use the exact
    % permutation p-value: each group arrangement is equally likely under H0, and complete separation in a
    % given direction arises for at most 1 of the nchoosek(nx+ny, ny) arrangements (see sep_pvals)
    [p_above, p_below] = sep_pvals(nx(:), ny(:), sidedness);
    pval(all_above) = p_above(all_above);
    pval(all_below) = p_below(all_below);
end

end

function [p_above, p_below] = sep_pvals(nx, ny, sidedness)
% p-values for groups that do not overlap (group y entirely above, or entirely below, group x)
% Must match approxbrunnermunzel
p_sep = exp(gammaln(nx + 1) + gammaln(ny + 1) - gammaln(nx + ny + 1)); % 1 / nchoosek(nx+ny, ny)
switch sidedness
    case 1  % two-sided: separation in either direction (an upper bound if ties allow only one direction)
        p_above = min(1, 2 * p_sep);
        p_below = p_above;
    case 2  % small p-values for group y below group x
        p_above = ones(size(p_sep));
        p_below = p_sep;
    case 3  % small p-values for group y above group x
        p_above = p_sep;
        p_below = ones(size(p_sep));
end

end
