function [bestFitness, bestSolution, convergenceCurve] = NGO(SearchAgents_no, Max_iteration, lb, ub, dim, fobj)
% NGO - Northern Goshawk Optimization
% Unified outputs (like your other algorithms):
%   [bestFitness, bestSolution, convergenceCurve] = NGO(SearchAgents_no, Max_iteration, lb, ub, dim, fobj);

    % ---------- Bound handling: scalar or vector ----------
    if isscalar(lb), lb = repmat(lb, 1, dim); else, lb = reshape(lb, 1, []); end
    if isscalar(ub), ub = repmat(ub, 1, dim); else, ub = reshape(ub, 1, []); end

    if numel(lb) ~= dim || numel(ub) ~= dim
        error('lb and ub must be scalar or vectors with length = dim.');
    end

    % ---------- Preallocation ----------
    N = SearchAgents_no;
    X       = zeros(N, dim);
    X_new   = zeros(N, dim);
    fit     = zeros(N, 1);
    fit_new = zeros(N, 1);

    convergenceCurve = zeros(1, Max_iteration);

    % ---------- Initialization ----------
    for j = 1:dim
        X(:, j) = lb(j) + rand(N, 1) .* (ub(j) - lb(j));
    end

    for i = 1:N
        fit(i) = fobj(X(i, :));
    end

    % ---------- Initialize best ----------
    [bestFitness, idx] = min(fit);
    bestSolution = X(idx, :);

    % ---------- Main loop ----------
    for t = 1:Max_iteration

        % Update best (global)
        [current_best, idx] = min(fit);
        if current_best < bestFitness
            bestFitness  = current_best;
            bestSolution = X(idx, :);
        end

        % Update each agent
        for i = 1:N

            %% Phase 1: Exploration
            I = randi([1, 2]);      % same meaning as round(1+rand)
            k = randi(N);           % same meaning as randperm(N,1) but lighter
            P = X(k, :);
            F_P = fit(k);

            if fit(i) > F_P
                X_new(i, :) = X(i, :) + rand(1, dim) .* (P - I .* X(i, :)); % Eq.(4)
            else
                X_new(i, :) = X(i, :) + rand(1, dim) .* (X(i, :) - P);      % Eq.(4)
            end

            % Bound control
            X_new(i, :) = min(max(X_new(i, :), lb), ub);

            % Greedy selection (Eq.5)
            fit_new(i) = fobj(X_new(i, :));
            if fit_new(i) < fit(i)
                X(i, :) = X_new(i, :);
                fit(i)  = fit_new(i);
            end

            %% Phase 2: Exploitation
            R = 0.02 * (1 - t / Max_iteration);                              % Eq.(6)
            X_new(i, :) = X(i, :) + (-R + 2 * R * rand(1, dim)) .* X(i, :);  % Eq.(7)

            % Bound control
            X_new(i, :) = min(max(X_new(i, :), lb), ub);

            % Greedy selection (Eq.8)
            fit_new(i) = fobj(X_new(i, :));
            if fit_new(i) < fit(i)
                X(i, :) = X_new(i, :);
                fit(i)  = fit_new(i);
            end
        end

        % Save convergence curve (global best so far)
        convergenceCurve(t) = bestFitness;
    end
end