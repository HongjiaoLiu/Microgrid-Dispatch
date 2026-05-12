function [bestFitness, bestSolution, Convergence_curve] = LRFDB_COA_plot(SearchAgents_no, Max_iteration, lb, ub, dim, fobj)
% LRFDB_COA_plot: adapted from your lrfdb_coa to unified interface + convergence curve
% Inputs : (SearchAgents_no, Max_iteration, lb, ub, dim, fobj)
% Outputs: bestFitness, bestSolution, Convergence_curve (1 x Max_iteration)

nfevalMAX = Max_iteration;
D = dim;

% Bounds
VarMin = lb(:)'; 
VarMax = ub(:)';
if numel(VarMin)==1, VarMin = VarMin*ones(1,D); end
if numel(VarMax)==1, VarMax = VarMax*ones(1,D); end
if numel(VarMin)~=D || numel(VarMax)~=D
    error('lb/ub must be scalar or 1xdim vectors.');
end

% --- COA parameters (keep your original style, but scalable) ---
n_coy   = 5;                                   % coyotes per pack
n_packs = max(1, ceil(SearchAgents_no/n_coy)); % packs count adapted to SearchAgents_no
pop_total = n_packs * n_coy;                   % total coyotes (>= SearchAgents_no)

p_leave = 0.005*n_coy^2;
Ps = 1/D;

% Initialize
costs   = zeros(pop_total,1);
coyotes = repmat(VarMin, pop_total, 1) + rand(pop_total,D).*repmat((VarMax-VarMin), pop_total, 1);
ages    = zeros(pop_total,1);

% Pack assignment
packs   = reshape(randperm(pop_total), n_packs, n_coy);
coypack = repmat(n_coy, n_packs, 1);

% Evaluate initial population
for c = 1:pop_total
    costs(c) = fobj(coyotes(c,:));
end

% Global best
[GlobalMin, ibest] = min(costs);
GlobalParams = coyotes(ibest,:);

% Convergence curve by FE
Convergence_curve = nan(1, nfevalMAX);
nfeval = 0;

it = 0;
while nfeval < nfevalMAX

    it = it + 1;

    % --- Inside each pack ---
    for p = 1:n_packs

        idxPack = packs(p,1:coypack(p,1));
        coyotes_aux = coyotes(idxPack,:);
        costs_aux   = costs(idxPack,:);
        ages_aux    = ages(idxPack,:);
        n_coy_aux   = coypack(p,1);

        % Sort pack by cost -> alpha is best
        [costs_aux, inds] = sort(costs_aux, 'ascend');
        coyotes_aux = coyotes_aux(inds,:);
        ages_aux    = ages_aux(inds,:);
        c_alpha     = coyotes_aux(1,:);

        % Social tendency (median)
        tendency = median(coyotes_aux, 1);

        % Update coyotes
        new_coyotes = zeros(n_coy_aux, D);
        for c = 1:n_coy_aux

            rc1 = c; while rc1==c, rc1 = randi(n_coy_aux); end
            rc2 = c; while rc2==c || rc2==rc1, rc2 = randi(n_coy_aux); end

            new_c = coyotes_aux(c,:) ...
                + rand*(c_alpha   - coyotes_aux(rc1,:)) ...
                + rand*(tendency  - coyotes_aux(rc2,:));

            % Bounds
            new_coyotes(c,:) = min(max(new_c, VarMin), VarMax);

            % Evaluate
            new_cost = fobj(new_coyotes(c,:));
            nfeval = nfeval + 1;

            % Update global + convergence
            if new_cost < GlobalMin
                GlobalMin = new_cost;
                GlobalParams = new_coyotes(c,:);
            end
            Convergence_curve(nfeval) = GlobalMin;

            if nfeval >= nfevalMAX
                break;
            end

            % Adaptation (greedy in pack)
            if new_cost < costs_aux(c)
                costs_aux(c)   = new_cost;
                coyotes_aux(c,:) = new_coyotes(c,:);
            end
        end

        if nfeval >= nfevalMAX
            break;
        end

        % --- Birth of a new coyote (pup) ---
        parents = randperm(n_coy_aux, 2);
        prob1 = (1-Ps)/2; prob2 = prob1;

        pdr = randperm(D);
        p1 = false(1,D); p2 = false(1,D);
        p1(pdr(1)) = true;
        p2(pdr(2)) = true;

        L = levy(D);
        r = L(1:D-2);
        p1(pdr(3:end)) = r < prob1;
        p2(pdr(3:end)) = r > 1-prob2;

        nmask = ~(p1 | p2);

        pup = p1.*coyotes_aux(parents(1),:) + ...
              p2.*coyotes_aux(parents(2),:) + ...
              nmask.*(VarMin + rand(1,D).*(VarMax-VarMin));

        pup = min(max(pup, VarMin), VarMax);

        pup_cost = fobj(pup);
        nfeval = nfeval + 1;

        if pup_cost < GlobalMin
            GlobalMin = pup_cost;
            GlobalParams = pup;
        end
        Convergence_curve(nfeval) = GlobalMin;

        if nfeval >= nfevalMAX
            break;
        end

        % Survival: replace a worse coyote (FIXED original bug here)
        worse = find(pup_cost < costs_aux);
        if ~isempty(worse)
            [~, older] = sort(ages_aux(worse), 'descend');
            which = worse(older);
            coyotes_aux(which(1),:) = pup;
            costs_aux(which(1)) = pup_cost;
            ages_aux(which(1)) = 0;
        end

        % Update pack back
        coyotes(idxPack,:) = coyotes_aux;
        costs(idxPack,:)   = costs_aux;
        ages(idxPack,:)    = ages_aux;

    end % packs

    if nfeval >= nfevalMAX
        break;
    end

    % --- Leaving between packs ---
    if n_packs > 1 && rand < p_leave
        rp = randperm(n_packs, 2);
        rc = [randi(coypack(rp(1),1)), randi(coypack(rp(2),1))];
        tmp = packs(rp(1), rc(1));
        packs(rp(1), rc(1)) = packs(rp(2), rc(2));
        packs(rp(2), rc(2)) = tmp;
    end

    ages = ages + 1;

    % refresh global (safe)
    [GlobalMin, ibest] = min(costs);
    GlobalParams = coyotes(ibest,:);

    % disp(['it : ' num2str(it) ', Best Cost = ' num2str(GlobalMin)]);
end

% Fill remaining curve if early stop
lastValid = find(~isnan(Convergence_curve), 1, 'last');
if isempty(lastValid)
    Convergence_curve(:) = GlobalMin;
else
    Convergence_curve(lastValid:end) = Convergence_curve(lastValid);
end

bestFitness  = GlobalMin;
bestSolution = GlobalParams;

end

function L = levy(D)
beta = 3/2;
sigma = (gamma(1+beta)*sin(pi*beta/2)/(gamma((1+beta)/2)*beta*2^((beta-1)/2)))^(1/beta);
u = randn(1,D)*sigma;
v = randn(1,1);
step = u ./ abs(v).^(1/beta);
L = 100*abs(0.01*step);
end