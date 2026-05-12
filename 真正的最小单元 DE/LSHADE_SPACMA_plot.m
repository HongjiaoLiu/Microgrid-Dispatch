function [bestFitness, bestSolution, Convergence_curve] = LSHADE_SPACMA_plot(SearchAgents_no, Max_iteration, lb, ub, dim, fobj)
% LSHADE_SPACMA_plot: Adapted from your lshade_spacma for unified benchmarking/plotting
% Inputs : (SearchAgents_no, Max_iteration, lb, ub, dim, fobj)
% Outputs: bestFitness, bestSolution, Convergence_curve(1xMax_iteration)

problem_size = dim;
max_nfes     = Max_iteration;

% bounds
VarMin = lb(:)'; 
VarMax = ub(:)';
if numel(VarMin)==1, VarMin = VarMin*ones(1,problem_size); end
if numel(VarMax)==1, VarMax = VarMax*ones(1,problem_size); end
if numel(VarMin)~=problem_size || numel(VarMax)~=problem_size
    error('lb/ub must be scalar or 1xdim vectors.');
end
lu = [VarMin; VarMax];

nfes = 0;

%% parameter settings for L-SHADE
L_Rate = 0.80;
p_best_rate  = 0.11;
arc_rate     = 1.4;
memory_size  = 5;

% IMPORTANT: in your original code pop_size=18*dim.
% Here we respect SearchAgents_no to match other algorithms:
pop_size     = max(4, SearchAgents_no);
max_pop_size = pop_size;
min_pop_size = 4.0;

%% Hybridization parameter
First_calss_percentage = 0.5;

%% Initialize the main population
popold = repmat(lu(1,:), pop_size, 1) + rand(pop_size, problem_size) .* repmat(lu(2,:)-lu(1,:), pop_size, 1);
pop = popold;

fitness = zeros(pop_size,1);
for i = 1:pop_size
    xi = pop(i,:);
    fitness(i) = fobj(xi);
end

bsf_fit_var  = min(fitness);
[~, ibest]   = min(fitness);
bsf_solution = pop(ibest,:);

% Convergence curve by function evaluations (length = max_nfes)
Convergence_curve = nan(1, max_nfes);

memory_sf  = 0.5 .* ones(memory_size, 1);
memory_cr  = 0.5 .* ones(memory_size, 1);
memory_pos = 1;

archive.NP        = round(arc_rate * pop_size);
archive.pop       = zeros(0, problem_size);
archive.funvalues = zeros(0, 1);

memory_1st_class_percentage = First_calss_percentage .* ones(memory_size, 1);

%% Initialize CMA-ES parameters
sigma = 0.5;
xmean = rand(problem_size,1);

mu = floor(pop_size/2);
mu = max(mu,1);
weights = log(mu+1/2) - log((1:mu)');
weights = weights/sum(weights);
mueff = sum(weights)^2/sum(weights.^2);

cc = (4 + mueff/problem_size) / (problem_size+4 + 2*mueff/problem_size);
cs = (mueff+2) / (problem_size+mueff+5);
c1 = 2 / ((problem_size+1.3)^2 + mueff);
cmu = min(1-c1, 2 * (mueff-2+1/mueff) / ((problem_size+2)^2+mueff));
damps = 1 + 2*max(0, sqrt((mueff-1)/(problem_size+1))-1) + cs;

pc = zeros(problem_size,1);
ps = zeros(problem_size,1);
B  = eye(problem_size);
D  = ones(problem_size,1);
C  = B * diag(D.^2) * B';
invsqrtC = B * diag(D.^-1) * B';
eigeneval = 0;
chiN = problem_size^0.5*(1-1/(4*problem_size)+1/(21*problem_size^2));

%% main loop
Hybridization_flag = 1;

while nfes < max_nfes

    pop = popold;
    [~, sorted_index] = sort(fitness, 'ascend');

    mem_rand_index = ceil(memory_size * rand(pop_size, 1));
    mu_sf = memory_sf(mem_rand_index);
    mu_cr = memory_cr(mem_rand_index);
    mem_rand_ratio = rand(pop_size, 1);

    % crossover rate (replace normrnd to avoid toolbox)
    cr = mu_cr + 0.1 * randn(pop_size,1);
    term_pos = (mu_cr == -1);
    cr(term_pos) = 0;
    cr = min(max(cr,0),1);

    % scaling factor
    if nfes <= max_nfes/2
        sf = 0.45 + 0.1*rand(pop_size,1);
        pos = sf <= 0;
        while any(pos)
            sf(pos) = 0.45 + 0.1*rand(sum(pos),1);
            pos = sf <= 0;
        end
    else
        sf = mu_sf + 0.1 * tan(pi * (rand(pop_size,1) - 0.5));
        pos = sf <= 0;
        while any(pos)
            sf(pos) = mu_sf(pos) + 0.1 * tan(pi * (rand(sum(pos),1) - 0.5));
            pos = sf <= 0;
        end
    end
    sf = min(sf, 1);

    % Hybridization class probability
    Class_Select_Index = (memory_1st_class_percentage(mem_rand_index) >= mem_rand_ratio);
    if Hybridization_flag == 0
        Class_Select_Index(:) = true; % all class#1
    end

    r0 = 1:pop_size;
    popAll = [pop; archive.pop];
    [r1, r2] = gnR1R2(pop_size, size(popAll,1), r0);

    pNP = max(round(p_best_rate * pop_size), 2);
    randindex = ceil(rand(1,pop_size) .* pNP);
    randindex = max(1, randindex);
    pbest = pop(sorted_index(randindex), :);

    vi = zeros(pop_size, problem_size);

    if any(Class_Select_Index)
        idx = Class_Select_Index;
        vi(idx,:) = pop(idx,:) + sf(idx,ones(1,problem_size)) .* ...
            (pbest(idx,:) - pop(idx,:) + pop(r1(idx),:) - popAll(r2(idx),:));
    end

    if any(~Class_Select_Index)
        idx2 = ~Class_Select_Index;
        n2 = sum(idx2);
        temp = zeros(problem_size, n2);
        for k = 1:n2
            temp(:,k) = xmean + sigma * B * (D .* randn(problem_size,1));
        end
        vi(idx2,:) = temp';
    end

    if ~isreal(vi)
        Hybridization_flag = 0;
        continue;
    end

    vi = boundConstraint(vi, pop, lu);

    mask = rand(pop_size, problem_size) > cr(:, ones(1,problem_size));
    rows = (1:pop_size)'; cols = floor(rand(pop_size,1)*problem_size)+1;
    jrand = sub2ind([pop_size problem_size], rows, cols); mask(jrand) = false;
    ui = vi; ui(mask) = pop(mask);

    children_fitness = zeros(pop_size,1);
    for i = 1:pop_size
        children_fitness(i) = fobj(ui(i,:));
    end

    % update best + convergence by FE
    for i = 1:pop_size
        nfes = nfes + 1;

        if children_fitness(i) < bsf_fit_var ...
                && isreal(ui(i,:)) && all(isfinite(ui(i,:))) && all(ui(i,:)>=VarMin) && all(ui(i,:)<=VarMax)
            bsf_fit_var  = children_fitness(i);
            bsf_solution = ui(i,:);
            Convergence_curve(nfes) = bsf_fit_var;
        else
            Convergence_curve(nfes) = bsf_fit_var;
        end

        if nfes >= max_nfes
            break;
        end
    end

    dif = abs(fitness - children_fitness);

    Child_is_better_index = (fitness > children_fitness);
    goodCR = cr(Child_is_better_index);
    goodF  = sf(Child_is_better_index);
    dif_val = dif(Child_is_better_index);

    dif_val_Class_1 = dif(Child_is_better_index &  Class_Select_Index);
    dif_val_Class_2 = dif(Child_is_better_index & ~Class_Select_Index);

    archive = updateArchive(archive, popold(Child_is_better_index,:), fitness(Child_is_better_index));

    [fitness, win] = min([fitness, children_fitness], [], 2);
    popold = pop;
    popold(win == 2, :) = ui(win == 2, :);

    num_success_params = numel(goodCR);
    if num_success_params > 0
        sum_dif = sum(dif_val);
        if sum_dif == 0, dif_w = ones(size(dif_val))/numel(dif_val); else, dif_w = dif_val / sum_dif; end

        memory_sf(memory_pos) = (dif_w' * (goodF.^2)) / (dif_w' * goodF);

        if max(goodCR) == 0 || memory_cr(memory_pos) == -1
            memory_cr(memory_pos) = -1;
        else
            memory_cr(memory_pos) = (dif_w' * (goodCR.^2)) / (dif_w' * goodCR);
        end

        if Hybridization_flag == 1
            denom = sum(dif_val_Class_1) + sum(dif_val_Class_2);
            if denom > 0
                ratio1 = sum(dif_val_Class_1) / denom;
                memory_1st_class_percentage(memory_pos) = memory_1st_class_percentage(memory_pos)*L_Rate + (1-L_Rate)*ratio1;
            end
            memory_1st_class_percentage(memory_pos) = min(max(memory_1st_class_percentage(memory_pos),0.2),0.8);
        end

        memory_pos = memory_pos + 1;
        if memory_pos > memory_size, memory_pos = 1; end
    end

    % population resizing
    plan_pop_size = round((((min_pop_size - max_pop_size) / max_nfes) * nfes) + max_pop_size);

    if pop_size > plan_pop_size
        reduction_ind_num = pop_size - plan_pop_size;
        if pop_size - reduction_ind_num < min_pop_size
            reduction_ind_num = pop_size - min_pop_size;
        end

        pop_size = pop_size - reduction_ind_num;

        for r = 1:reduction_ind_num
            [~, indBestSort] = sort(fitness, 'ascend');
            worst_ind = indBestSort(end);

            popold(worst_ind,:) = [];
            pop(worst_ind,:) = [];
            fitness(worst_ind,:) = [];
            children_fitness(worst_ind,:) = [];
            win(worst_ind,:) = [];
        end

        archive.NP = round(arc_rate * pop_size);
        if size(archive.pop,1) > archive.NP
            rndpos = randperm(size(archive.pop,1));
            rndpos = rndpos(1:archive.NP);
            archive.pop = archive.pop(rndpos,:);
            archive.funvalues = archive.funvalues(rndpos,:);
        end

        % update CMA params due to pop change
        mu = floor(pop_size/2); mu = max(mu,1);
        weights = log(mu+1/2) - log((1:mu)');
        weights = weights/sum(weights);
        mueff = sum(weights)^2/sum(weights.^2);
    end

    % CMA-ES adaptation (only if Hybridization_flag)
    if Hybridization_flag == 1
        [~, popindex] = sort(fitness);
        xold = xmean;
        xmean = popold(popindex(1:mu),:)' * weights;

        ps = (1-cs) * ps + sqrt(cs*(2-cs)*mueff) * invsqrtC * (xmean-xold) / sigma;
        hsig = sum(ps.^2)/(1-(1-cs)^(2*nfes/max(pop_size,1)))/problem_size < 2 + 4/(problem_size+1);
        pc = (1-cc) * pc + hsig * sqrt(cc*(2-cc)*mueff) * (xmean-xold) / sigma;

        artmp = (1/sigma) * (popold(popindex(1:mu),:)' - repmat(xold,1,mu));
        C = (1-c1-cmu) * C ...
            + c1 * (pc*pc' + (1-hsig)*cc*(2-cc)*C) ...
            + cmu * artmp * diag(weights) * artmp';

        sigma = sigma * exp((cs/damps) * (norm(ps)/chiN - 1));

        if nfes - eigeneval > pop_size/(c1+cmu)/problem_size/10
            eigeneval = nfes;
            C = triu(C) + triu(C,1)';

            if any(isnan(C(:))) || any(~isfinite(C(:))) || ~isreal(C)
                Hybridization_flag = 0;
                continue;
            end

            [B,DD] = eig(C);
            D = sqrt(diag(DD));
            invsqrtC = B * diag(D.^-1) * B';
        end
    end

end

% fill curve tail if early stop
lastValid = find(~isnan(Convergence_curve), 1, 'last');
if isempty(lastValid)
    Convergence_curve(:) = bsf_fit_var;
else
    Convergence_curve(lastValid:end) = Convergence_curve(lastValid);
end

bestFitness  = bsf_fit_var;
bestSolution = bsf_solution;

end

function archive = updateArchive(archive, pop, funvalue)
if archive.NP == 0, return; end
popAll = [archive.pop; pop];
funvalues = [archive.funvalues; funvalue];

[~, IX] = unique(popAll, 'rows');
if length(IX) < size(popAll,1)
    popAll = popAll(IX,:);
    funvalues = funvalues(IX,:);
end

if size(popAll,1) <= archive.NP
    archive.pop = popAll;
    archive.funvalues = funvalues;
else
    rndpos = randperm(size(popAll,1));
    rndpos = rndpos(1:archive.NP);
    archive.pop = popAll(rndpos,:);
    archive.funvalues = funvalues(rndpos,:);
end
end

function [r1, r2] = gnR1R2(NP1, NP2, r0)
NP0 = length(r0);
r1 = floor(rand(1,NP0) * NP1) + 1;
for i = 1:1000
    pos = (r1 == r0);
    if ~any(pos), break; end
    r1(pos) = floor(rand(1,sum(pos)) * NP1) + 1;
end

r2 = floor(rand(1,NP0) * NP2) + 1;
for i = 1:1000
    pos = (r2 == r1) | (r2 == r0);
    if ~any(pos), break; end
    r2(pos) = floor(rand(1,sum(pos)) * NP2) + 1;
end
end

function vi = boundConstraint(vi, pop, lu)
[NP, ~] = size(pop);
xl = repmat(lu(1,:), NP, 1);
xu = repmat(lu(2,:), NP, 1);

pos = vi < xl;
vi(pos) = (pop(pos) + xl(pos)) / 2;

pos = vi > xu;
vi(pos) = (pop(pos) + xu(pos)) / 2;
end