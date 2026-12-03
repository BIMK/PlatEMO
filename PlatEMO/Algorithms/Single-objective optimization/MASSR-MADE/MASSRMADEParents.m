function Parents = MASSRMADEParents(Population,fitness,Problem,target,strategy)
% Random, fitness-biased, or decision-neighborhood mating without replacement.

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    N          = numel(Population);
    candidates = setdiff(1:N,target);
    count      = min(max(6,ceil(0.15*N)),N-1);
    switch strategy
        case 1
            % Uniform random mating
            pool = candidates(randperm(N-1,count));
        case 2
            % Fitness-biased mating without repeated parents
            pool      = zeros(1,count);
            remaining = candidates;
            for j = 1:count
                tournament = remaining(randperm(numel(remaining),min(3,numel(remaining))));
                [~,best]   = min(fitness(tournament));
                pool(j)    = tournament(best);
                remaining(remaining==pool(j)) = [];
            end
        case 3
            % Mating in the normalized decision neighborhood
            X        = (Population.decs-Problem.lower)./(Problem.upper-Problem.lower);
            distance = sum((X-X(target,:)).^2,2);
            distance(target) = inf;
            [~,pool] = sort(distance);
            pool     = pool(1:count)';
    end
    Parents = Population([target,pool]);
end