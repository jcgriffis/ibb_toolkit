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
            pval = 1 - tcdf(stat, df);
        otherwise
            error('sidedness must be 1, 2 or 3');
    end
    P1 = [0.0, 1.0, 0.0];
    P0 = [0.0, 0.0, 1.0];
    pval(all_above) = P1(sidedness);
    pval(all_below) = P0(sidedness);
end

end
