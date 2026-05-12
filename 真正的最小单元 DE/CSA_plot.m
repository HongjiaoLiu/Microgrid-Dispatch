function [bestFitness, bestSolution, Convergence_curve] = CSA_plot(SearchAgents_no, Max_iteration, lb, ub, dim, fobj)
% CSA_plot: CSA adapted to (N, MaxIt, lb, ub, dim, fobj) + returns convergence curve

N   = SearchAgents_no;
T   = 2;                 % colony size factor
low = lb(:)'; 
up  = ub(:)';

if numel(low)==1, low = low*ones(1,dim); end
if numel(up)==1,  up  = up *ones(1,dim); end
if numel(low)~=dim || numel(up)~=dim
    error('lb/ub must be scalar or 1xdim vectors.');
end

colonySize = T*N;

% ---- Init colony ----
p0 = rand(colonySize, dim).*(up-low) + low;
fitp0 = zeros(colonySize,1);

for i = 1:colonySize
    fitp0(i) = fobj(p0(i,:));
end

[bestFitness, indBest] = min(fitp0);
bestSolution = p0(indBest,:);

% ---- Convergence curve (length = Max_iteration) ----
Convergence_curve = nan(1, Max_iteration);
FEs = 0;

initindex = 1:N;
moment = zeros(N, dim);

% ---- Main loop (use FEs as x-axis like many papers) ----
while FEs < Max_iteration

    % Select predators
    while true
        index = randperm(colonySize, N);
        if sum(index == initindex) == 0
            initindex = index;
            break;
        end
    end
    p    = p0(index,:);
    fitp = fitp0(index);

    % scale
    if rand < rand, c = 1; else, c = dim; end

    if rand < rand
        scale = (rand(N,c)-0.5)./(rand(N,c)-0.5);
    else
        t = [-1 1];
        alphaVec = randi([2 5], N, 1);
        betaVec  = randi(10, N, 1).^t(randi(2));
        scale = sign(rand(N,1)-0.5) .* levy_dist(alphaVec, betaVec); % N x 1
    end

    if c == 1
        scale = repmat(scale, 1, dim);
    else
        if size(scale,2) ~= dim
            scale = repmat(scale(:,1), 1, dim);
        end
    end

    % morphogenesis control matrix m
    m = zeros(N, dim);
    for j = 1:N
        ind = randperm(dim);
        k = abs(randi([0 1]) - rand^randi([2 10]));
        b = ind(1:ceil(k*dim));
        m(j,b) = 1;
    end

    % dx
    while true
        v1 = randperm(N); v2 = randperm(N);
        if sum(v1==(1:N))==0 && sum(v2==v1)==0 && sum(v2==(1:N))==0
            break;
        end
    end
    [~, idxSort] = sort(fitp);
    v = randi(3);
    switch v
        case 1
            dx = p(v2,:) - p(v1,:);
        case 2
            dx = p(v1,:) - p;
        case 3
            elite = p(idxSort(randi([1 ceil(N/5)])),:);
            dx = elite - p;
    end

    % px
    s  = (rand(N,1)-0.5).*rand(N,1).^randi([2 10],1);
    px = p + scale .* m .* dx + s .* moment;

    % boundary
    px = min(max(px, low), up);

    % greedy selection + record curve
    fitpx = zeros(N,1);
    for i = 1:N
        fitpx(i) = fobj(px(i,:));
        FEs = FEs + 1;

        if fitpx(i) < bestFitness
            bestFitness  = fitpx(i);
            bestSolution = px(i,:);
        end

        Convergence_curve(FEs) = bestFitness;

        if FEs >= Max_iteration
            break;
        end
    end

    % update clan/colony
    indImprove = fitpx < fitp;
    p(indImprove,:)  = px(indImprove,:);
    fitp(indImprove) = fitpx(indImprove);

    p0(index,:)  = p;
    fitp0(index) = fitp;

    % FIX: moment dimension
    moment = (abs(randi([0 1], N, dim)) - m) .* dx;

    if bestFitness < 1e-12
        break;
    end
end

% fill tail if early stop
lastValid = find(~isnan(Convergence_curve), 1, 'last');
if isempty(lastValid)
    Convergence_curve(:) = bestFitness;
else
    Convergence_curve(lastValid:end) = Convergence_curve(lastValid);
end

end

function x = levy_dist(alphaVec, betaVec)
% vectorized levy-like (no toolbox)
z = 1 + rand(numel(alphaVec),1);
w = randg(alphaVec);
x = betaVec .* z ./ (w .^ (1 ./ alphaVec));
end