function [bestFitness, bestSolution, Convergence_curve] = BBO_plot(SearchAgents_no, Max_iteration, lb, ub, dim, fobj)
% BBO_plot: Biogeography-Based Optimization (BBO) adapted for benchmarking/plotting
% Interface: (SearchAgents_no, Max_iteration, lb, ub, dim, fobj)
% Outputs : bestFitness, bestSolution, Convergence_curve (1 x Max_iteration)

%% Problem Definition
nPop    = SearchAgents_no;      % Population Size
MaxIt   = Max_iteration;        % Max iterations
nVar    = dim;                  % Number of decision variables
VarSize = [1 nVar];

VarMin = lb(:)'; 
VarMax = ub(:)';

if numel(VarMin) == 1, VarMin = VarMin * ones(1, nVar); end
if numel(VarMax) == 1, VarMax = VarMax * ones(1, nVar); end
if numel(VarMin) ~= nVar || numel(VarMax) ~= nVar
    error('lb/ub must be scalar or 1xdim vectors.');
end

%% BBO Parameters
KeepRate = 0.2;
nKeep    = max(1, round(KeepRate*nPop));
nNew     = nPop - nKeep;

% Migration Rates
mu     = linspace(1,0,nPop);    % Emmigration
lambda = 1 - mu;                % Immigration

alpha     = 0.9;
pMutation = 0.1;
sigma     = 0.02*(VarMax-VarMin);

%% Initialization
habitat.Position = [];
habitat.Cost     = [];

pop = repmat(habitat, nPop, 1);

for i = 1:nPop
    pop(i).Position = rand(VarSize).*(VarMax-VarMin) + VarMin;  % unifrnd替代
    pop(i).Cost     = fobj(pop(i).Position);
end

% Sort Population
[~, SortOrder] = sort([pop.Cost]);
pop = pop(SortOrder);

% Best Solution Ever Found
BestSol = pop(1);
bestFitness  = BestSol.Cost;
bestSolution = BestSol.Position;

% Convergence curve
Convergence_curve = zeros(1, MaxIt);

%% BBO Main Loop
for it = 1:MaxIt
    newpop = pop;

    for i = 1:nPop
        for k = 1:nVar
            % Migration
            if rand <= lambda(i)
                EP = mu;
                EP(i) = 0;
                s = sum(EP);
                if s == 0
                    EP = ones(1,nPop)/nPop;
                else
                    EP = EP/s;
                end

                % Select Source Habitat
                j = RouletteWheelSelection(EP);

                % Migration update
                newpop(i).Position(k) = pop(i).Position(k) + alpha*(pop(j).Position(k)-pop(i).Position(k));
            end

            % Mutation
            if rand <= pMutation
                newpop(i).Position(k) = newpop(i).Position(k) + sigma(k)*randn;
            end
        end

        % Apply bounds
        newpop(i).Position = max(newpop(i).Position, VarMin);
        newpop(i).Position = min(newpop(i).Position, VarMax);

        % Evaluation
        newpop(i).Cost = fobj(newpop(i).Position);
    end

    % Sort New Population
    [~, SortOrder] = sort([newpop.Cost]);
    newpop = newpop(SortOrder);

    % Select Next Iteration Population
    pop = [pop(1:nKeep)
           newpop(1:nNew)];

    % Sort Population
    [~, SortOrder] = sort([pop.Cost]);
    pop = pop(SortOrder);

    % Update Best
    if pop(1).Cost < BestSol.Cost
        BestSol = pop(1);
    end

    bestFitness  = BestSol.Cost;
    bestSolution = BestSol.Position;

    % Store convergence (best-so-far per iteration)
    Convergence_curve(it) = bestFitness;

    % disp(['Iteration ' num2str(it) ': Best Cost = ' num2str(bestFitness)]);
end

end

function j = RouletteWheelSelection(P)
    r = rand;
    C = cumsum(P);
    j = find(r <= C, 1, 'first');
    if isempty(j), j = numel(P); end
end