function [bestFitness, bestSolution, convergenceCurve, PF] = NSGA2(N, MaxIt, lb, ub, dim, fobj)
% NSGA2 - Minimal NSGA-II for bi-objective problems (can extend to M objectives)
% Unified outputs:
%   [bestFitness, bestSolution, convergenceCurve, PF] = NSGA2(N, MaxIt, lb, ub, dim, fobj)
%
% fobj must return a row vector of objectives, e.g. [f1, f2]
% Example: fobj = @(x) [sum(x.^2), sum((x-2).^2)];

    % ----- bounds: scalar or vector -----
    if isscalar(lb), lb = repmat(lb, 1, dim); else, lb = reshape(lb, 1, []); end
    if isscalar(ub), ub = repmat(ub, 1, dim); else, ub = reshape(ub, 1, []); end
    if numel(lb) ~= dim || numel(ub) ~= dim
        error('lb and ub must be scalar or vectors with length = dim.');
    end

    % ----- GA parameters -----
    pC  = 0.9;           % crossover probability
    pM  = 1/dim;         % mutation probability per gene
    etaC = 20;           % SBX distribution index
    etaM = 20;           % Polynomial mutation index

    % ----- initialize population -----
    popX = zeros(N, dim);
    for j = 1:dim
        popX(:, j) = lb(j) + rand(N,1).*(ub(j)-lb(j));
    end

    popF = evaluateObjectives(popX, fobj); % N x M
    M = size(popF, 2);

    convergenceCurve = zeros(1, MaxIt);

    % ----- main loop -----
    for it = 1:MaxIt

        % Non-dominated sorting + crowding
        [rank, fronts] = fastNonDominatedSort(popF);
        crowd = crowdingDistance(popF, fronts);

        % Record a "convergence" scalar (min of first objective on PF)
        PF_idx = fronts{1};
        convergenceCurve(it) = min(popF(PF_idx, 1));

        % ----- mating pool by binary tournament (rank then crowding) -----
        matingIdx = zeros(N,1);
        for i = 1:N
            a = randi(N); b = randi(N);
            matingIdx(i) = tournamentSelect(a, b, rank, crowd);
        end
        parentsX = popX(matingIdx, :);

        % ----- offspring generation -----
        offX = zeros(N, dim);
        i = 1;
        while i <= N
            p1 = parentsX(randi(N), :);
            p2 = parentsX(randi(N), :);

            if rand < pC
                [c1, c2] = sbxCrossover(p1, p2, lb, ub, etaC);
            else
                c1 = p1; c2 = p2;
            end

            c1 = polyMutation(c1, lb, ub, pM, etaM);
            c2 = polyMutation(c2, lb, ub, pM, etaM);

            offX(i, :) = c1;
            if i+1 <= N
                offX(i+1, :) = c2;
            end
            i = i + 2;
        end

        offF = evaluateObjectives(offX, fobj);

        % ----- environmental selection (mu+lambda) -----
        mixX = [popX; offX];
        mixF = [popF; offF];

        [rank2, fronts2] = fastNonDominatedSort(mixF);
        crowd2 = crowdingDistance(mixF, fronts2);

        newX = zeros(N, dim);
        newF = zeros(N, M);

        filled = 0;
        f = 1;
        while filled < N
            front = fronts2{f};
            if filled + numel(front) <= N
                newX(filled+1:filled+numel(front), :) = mixX(front, :);
                newF(filled+1:filled+numel(front), :) = mixF(front, :);
                filled = filled + numel(front);
            else
                % sort this front by crowding distance descending
                [~, order] = sort(crowd2(front), 'descend');
                need = N - filled;
                chosen = front(order(1:need));
                newX(filled+1:N, :) = mixX(chosen, :);
                newF(filled+1:N, :) = mixF(chosen, :);
                filled = N;
            end
            f = f + 1;
        end

        popX = newX;
        popF = newF;
    end

    % ----- final Pareto Front -----
    [~, fronts] = fastNonDominatedSort(popF);
    PF_idx = fronts{1};
    PF = popF(PF_idx, :);

    % unified outputs (best = PF min f1)
    [bestFitness, k] = min(PF(:,1));
    bestSolution = popX(PF_idx(k), :);
end

% ================= Helper Functions =================

function F = evaluateObjectives(X, fobj)
    N = size(X,1);
    F1 = fobj(X(1,:));
    M = numel(F1);
    F = zeros(N, M);
    F(1,:) = reshape(F1, 1, []);
    for i = 2:N
        F(i,:) = reshape(fobj(X(i,:)), 1, []);
    end
end

function [rank, fronts] = fastNonDominatedSort(F)
    N = size(F,1);
    S = cell(N,1);
    n = zeros(N,1);
    rank = zeros(N,1);

    fronts = {};
    F1 = [];

    for p = 1:N
        Sp = [];
        np = 0;
        for q = 1:N
            if p == q, continue; end
            if dominates(F(p,:), F(q,:))
                Sp(end+1) = q; %#ok<AGROW>
            elseif dominates(F(q,:), F(p,:))
                np = np + 1;
            end
        end
        S{p} = Sp;
        n(p) = np;
        if n(p) == 0
            rank(p) = 1;
            F1(end+1) = p; %#ok<AGROW>
        end
    end

    fronts{1} = F1;
    i = 1;
    while ~isempty(fronts{i})
        Q = [];
        for p = fronts{i}
            for q = S{p}
                n(q) = n(q) - 1;
                if n(q) == 0
                    rank(q) = i + 1;
                    Q(end+1) = q; %#ok<AGROW>
                end
            end
        end
        i = i + 1;
        fronts{i} = Q;
    end

    if isempty(fronts{end})
        fronts(end) = [];
    end
end

function flag = dominates(a, b)
    flag = all(a <= b) && any(a < b);
end

function crowd = crowdingDistance(F, fronts)
    N = size(F,1);
    M = size(F,2);
    crowd = zeros(N,1);

    for fi = 1:numel(fronts)
        front = fronts{fi};
        if numel(front) <= 2
            crowd(front) = inf;
            continue;
        end

        fvals = F(front, :);
        d = zeros(numel(front),1);

        for m = 1:M
            [~, order] = sort(fvals(:,m), 'ascend');
            d(order(1)) = inf;
            d(order(end)) = inf;

            fmin = fvals(order(1), m);
            fmax = fvals(order(end), m);
            if fmax - fmin < eps
                continue;
            end

            for k = 2:numel(front)-1
                d(order(k)) = d(order(k)) + ...
                    (fvals(order(k+1), m) - fvals(order(k-1), m)) / (fmax - fmin);
            end
        end
        crowd(front) = d;
    end
end

function idx = tournamentSelect(a, b, rank, crowd)
    if rank(a) < rank(b)
        idx = a;
    elseif rank(b) < rank(a)
        idx = b;
    else
        if crowd(a) > crowd(b)
            idx = a;
        else
            idx = b;
        end
    end
end

function [c1, c2] = sbxCrossover(p1, p2, lb, ub, etaC)
    dim = numel(p1);
    c1 = zeros(1,dim);
    c2 = zeros(1,dim);

    for j = 1:dim
        x1 = p1(j); x2 = p2(j);
        if rand <= 0.5
            if abs(x1-x2) > eps
                if x1 < x2
                    y1 = x1; y2 = x2;
                else
                    y1 = x2; y2 = x1;
                end

                yl = lb(j); yu = ub(j);
                randu = rand;

                beta = 1 + (2*(y1-yl)/(y2-y1));
                alpha = 2 - beta^(-(etaC+1));
                if randu <= 1/alpha
                    betaq = (randu*alpha)^(1/(etaC+1));
                else
                    betaq = (1/(2-randu*alpha))^(1/(etaC+1));
                end
                child1 = 0.5*((y1+y2) - betaq*(y2-y1));

                beta = 1 + (2*(yu-y2)/(y2-y1));
                alpha = 2 - beta^(-(etaC+1));
                if randu <= 1/alpha
                    betaq = (randu*alpha)^(1/(etaC+1));
                else
                    betaq = (1/(2-randu*alpha))^(1/(etaC+1));
                end
                child2 = 0.5*((y1+y2) + betaq*(y2-y1));

                child1 = min(max(child1, yl), yu);
                child2 = min(max(child2, yl), yu);

                if rand < 0.5
                    c1(j) = child2; c2(j) = child1;
                else
                    c1(j) = child1; c2(j) = child2;
                end
            else
                c1(j) = x1; c2(j) = x2;
            end
        else
            c1(j) = x1; c2(j) = x2;
        end
    end
end

function y = polyMutation(x, lb, ub, pM, etaM)
    y = x;
    dim = numel(x);
    for j = 1:dim
        if rand < pM
            yl = lb(j); yu = ub(j);
            if yu - yl < eps, continue; end

            delta1 = (y(j) - yl) / (yu - yl);
            delta2 = (yu - y(j)) / (yu - yl);
            r = rand;
            mut_pow = 1/(etaM+1);

            if r <= 0.5
                xy = 1 - delta1;
                val = 2*r + (1-2*r)*(xy^(etaM+1));
                deltaq = val^mut_pow - 1;
            else
                xy = 1 - delta2;
                val = 2*(1-r) + 2*(r-0.5)*(xy^(etaM+1));
                deltaq = 1 - val^mut_pow;
            end

            y(j) = y(j) + deltaq*(yu - yl);
            y(j) = min(max(y(j), yl), yu);
        end
    end
end