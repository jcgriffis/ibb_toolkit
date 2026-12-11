function D = make_test_data(seed)

% Small synthetic lesion dataset used by the tests
%   X         - binary lesion matrix; voxel 1 is never lesioned and voxel 2 is always lesioned
%               (both degenerate), voxel 3 is lesioned in a single subject
%   confounds - one continuous and one binary covariate (column 1 is used as the interaction term)
%   Y         - continuous outcome
%   Ybin      - binary outcome (0/1); Ygrp is the same outcome coded -1/1
%   Yord      - ordinal outcome with 4 levels

rng(seed);
n = 60;
n_vox = 20;
X = double(rand(n, n_vox) < 0.3);
X(:,1) = 0;
X(:,2) = 1;
X(:,3) = 0;
X(1,3) = 1;

D.n = n;
D.X = X;
D.confounds = [randn(n,1), double(rand(n,1) < 0.5)];
D.int_col = 1;
D.Y = randn(n,1) + X(:,4) - 0.5*X(:,5).*D.confounds(:,1);
D.Ybin = double(rand(n,1) < 1./(1 + exp(-(1.5*X(:,4) - 0.5))));
D.Ygrp = 2*D.Ybin - 1;
D.Yord = discretize(D.Y + 0.5*randn(n,1), [-Inf, quantile(D.Y, [0.25 0.5 0.75]), Inf]);

end
