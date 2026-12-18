function [o]=approxbrunnermunzel(x, y, sidedness, verbose)
% sidedness = 1 -> two sided; = 2 -> greater ; = 3 -> less
% verbose (optional, default false): print the test results to the command window
%   (printing is off by default because this function is called once per voxel per permutation)
% ported from
% https://github.com/toshi-ara/brunnermunzel/blob/master/src/bm_test.f

% Non-overlapping groups get the exact permutation p-value of complete separation (1/nchoosek(nx+ny, ny)
% one-sided, at most 2/nchoosek(nx+ny, ny) two-sided) rather than p = 0 as in the original Fortran code,
% which would survive any multiple-comparisons correction however small the groups (see
% mass_uni_brunner_munzel, which must give the same p-values)

alpha = 0.05; % for computing 95% CI
TOLER = 10^(-10);

% columnize data
x = x(:);
y = y(:);
% remove nan if any
nonnanidx = find(~isnan(x));
x = x(nonnanidx); clear nonnanidx
nonnanidx = find(~isnan(y));
y = y(nonnanidx); clear nonnanidx

xy = [x;y];

nx = length(x);
ny = length(y);
nxy = nx+ny;
[rkx, tiedadjx] = tiedrank(x);
[rky, tiedadjy] = tiedrank(y);
[rkxy, tiedadjxy] = tiedrank(xy);

mx = mean(rkxy(1:nx));
my = mean(rkxy(nx+1:nxy));

pst = (my - (ny + 1)*0.5)/nx; % pst: estimation of "P(X<Y)+.5*P(X=Y)"

if abs(pst-1) < TOLER       % pst == 1, non-overlapped data: X < Y
    ci(1:2) = pst;          % (/1.0, 1.0/)
    stat_ = Inf;            % Inf
    df = NaN;               % NaN
    pval = sep_pval(nx, ny, sidedness, true);   % P = 1 in "greater", exact separation p-value in others
    se = NaN; ci=[NaN NaN];
elseif abs(pst) < TOLER     % pst == 0, non-overlapped data: X > Y
    ci(1:2) = pst;          % (/0.0, 0.0/)
    stat_ = -Inf;           % -Inf
    df = NaN;               % NaN
    pval = sep_pval(nx, ny, sidedness, false);  % P = 1 in "less", exact separation p-value in others
    se = NaN; ci=[NaN NaN];
else                        % overlapped data
    [stat_, df, se] = calc_stat(nx, ny, rkx, rky, rkxy, mx, my);
    pval = calc_pval(stat_, df, sidedness);
    ci = calc_confint(pst, df, se, alpha);
end
o.pval=pval; o.stat=stat_;o.df=df;o.pst=pst;o.se=se;o.ci=ci;
% text output
if nargin > 3 && verbose
fprintf(1,'\n Brunner-Munzel Test Statistic = %f, df = %f, p-value = %f',stat_, df, pval)
fprintf(1,'\n sample estimates of P(X<Y)+.5*P(X=Y): %f', pst)
fprintf(1,'\n 95 percent confidence interval: %f, %f',ci)
fprintf(1,'\n');
end
return;

function [stat_, df, se] = calc_stat(nx, ny, rkx, rky, rkxy, mx, my)

n1 = nx; n2 = ny;
vx = 0; vy = 0;
dx = (rkxy(1:nx) - rkx - mx + (nx + 1) * 0.5).^2;
dy = (rkxy(nx+1:nx+ny) - rky - my + (ny + 1) * 0.5).^2;
vx = sum(dx(1:nx));
vy = sum(dy(1:ny));

% variance of group x and y
vx = vx ./(nx - 1);
vy = vy ./(ny - 1);

nvx = n1 .* vx;
nvy = n2 .* vy;
nv = nvx + nvy;

stat_ = n1 * n2 ./(nx + ny) .*(my - mx) ./ sqrt(nv);
df = nv .* nv ./(nvx .* nvx ./(nx - 1) + nvy .* nvy ./(ny - 1));
se = sqrt(vx ./(n1 .* n2 .* n2) + vy ./(n1 .* n1 .* n2));
return


function pval = calc_pval(stat_, df, sidedness)
lowertail = [0, 1, 0];
multi = [2.0, 1.0, 1.0];


if sidedness == 1
    pval = tcdf(abs(stat_), df, 'upper') * multi(sidedness);
elseif sidedness == 2
    pval = (tcdf(stat_, df)) * multi(sidedness);
elseif sidedness == 3
    pval = tcdf(stat_, df, 'upper') * multi(sidedness); % (1 - tcdf rounds to 0 for large statistics)
else
    fprintf(1,'\nERROR in calc_pval, return NaN\n');
    pval = NaN;
end

return;

function pval = sep_pval(nx, ny, sidedness, y_above)
% Exact permutation p-value for non-overlapping groups (y entirely above x if y_above, otherwise below):
% complete separation in a given direction arises for at most 1 of the nchoosek(nx+ny, ny) group arrangements
p_sep = exp(gammaln(nx + 1) + gammaln(ny + 1) - gammaln(nx + ny + 1)); % 1 / nchoosek(nx+ny, ny)
if sidedness == 1
    pval = min(1, 2 * p_sep);   % either direction (an upper bound if ties allow only one direction)
elseif (sidedness == 2 && ~y_above) || (sidedness == 3 && y_above)
    pval = p_sep;               % separation in the tested direction
else
    pval = 1;                   % separation in the opposite direction
end
return

function ci = calc_confint(pst, df, se, alpha)

ci = pst + tinv(alpha * 0.5, abs(df)) * se * [-1 1] ;
ci(1) = max([0, ci(1)]);
ci(2) = min([1, ci(2)]);
ci = sort(ci);

return





