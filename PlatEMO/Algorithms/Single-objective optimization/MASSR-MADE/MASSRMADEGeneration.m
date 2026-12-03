function [Population,replacement] = MASSRMADEGeneration(Problem,Population,action,count)
% Generate differential offspring and apply greedy replacement

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    N          = Problem.N;
    parameters = [0.30,0.95;0.50,0.90;0.80,0.60;1.00,0.30];
    order      = randperm(N,count);
    fitness    = double(FitnessSingle(Population));
    children   = Population(order);
    for j = 1 : count
        i = order(j);
        parents     = MASSRMADEParents(Population,fitness,Problem,i,action{1});
        children(j) = MASSRMADEOperator(Problem,parents,action{2},parameters(action{3},1),parameters(action{3},2));
    end
    changed                    = FitnessSingle(children) < fitness(order);
    Population(order(changed)) = children(changed);
    replacement                = sum(changed)/N;
end