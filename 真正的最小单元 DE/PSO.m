function [bestFitness, bestSolution, Convergence_curve] = PSO(SearchAgents_no, Max_iteration, lb, ub, dim, fobj)
% PSO Particle Swarm Optimization adapted to the microgrid dispatch interface.
%   [bestFitness, bestSolution, Convergence_curve] = PSO(N, MaxIt, lb, ub, dim, fobj)
% accepts scalar or 1-by-dim vector bounds, exactly like the other algorithms
% used by main.m. The objective is minimized.

low = lb(:)';
up = ub(:)';

if numel(low) == 1
    low = low * ones(1, dim);
end
if numel(up) == 1
    up = up * ones(1, dim);
end
if numel(low) ~= dim || numel(up) ~= dim
    error('lb/ub must be scalar or 1xdim vectors.');
end

% Standard PSO parameters. A linearly decreasing inertia weight balances
% global exploration at the start and local exploitation near convergence.
wMax = 0.9;
wMin = 0.4;
c1 = 2.0;
c2 = 2.0;

range = up - low;
velocityMax = 0.2 * range;
velocityMin = -velocityMax;

% Initialize particles and velocities.
position = rand(SearchAgents_no, dim) .* range + low;
velocity = rand(SearchAgents_no, dim) .* (velocityMax - velocityMin) + velocityMin;

personalBestPosition = position;
personalBestFitness = inf(SearchAgents_no, 1);

bestSolution = zeros(1, dim);
bestFitness = inf;
Convergence_curve = zeros(1, Max_iteration);

for i = 1:SearchAgents_no
    personalBestFitness(i) = fobj(position(i, :));
    if personalBestFitness(i) < bestFitness
        bestFitness = personalBestFitness(i);
        bestSolution = position(i, :);
    end
end

for t = 1:Max_iteration
    inertia = wMax - (wMax - wMin) * (t - 1) / max(Max_iteration - 1, 1);

    r1 = rand(SearchAgents_no, dim);
    r2 = rand(SearchAgents_no, dim);

    velocity = inertia .* velocity ...
        + c1 .* r1 .* (personalBestPosition - position) ...
        + c2 .* r2 .* (repmat(bestSolution, SearchAgents_no, 1) - position);

    velocity = min(max(velocity, velocityMin), velocityMax);
    position = position + velocity;
    position = min(max(position, low), up);

    for i = 1:SearchAgents_no
        currentFitness = fobj(position(i, :));

        if currentFitness < personalBestFitness(i)
            personalBestFitness(i) = currentFitness;
            personalBestPosition(i, :) = position(i, :);
        end

        if personalBestFitness(i) < bestFitness
            bestFitness = personalBestFitness(i);
            bestSolution = personalBestPosition(i, :);
        end
    end

    Convergence_curve(t) = bestFitness;
end
end
