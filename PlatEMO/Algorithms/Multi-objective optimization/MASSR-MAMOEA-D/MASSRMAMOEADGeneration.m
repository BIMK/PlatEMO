function [Population,Z,children,replacements] = MASSRMAMOEADGeneration(Problem,Population,W,Z,neighbors,action,count)
% Generate offspring and update the neighboring decomposition subproblems

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    N            = Problem.N;
    Toptions     = [15 20 25 30];
    Foptions     = [0.4 0.5 0.6 0.7];
    T            = min(Toptions(action{2}),N);
    order        = randperm(N,count);
    children     = Population(order);
    replacements = 0;
    for j = 1 : count
        i = order(j);
        if rand < 0.8
            mating = neighbors(i,1:T);
        else
            mating = 1:N;
        end
        pool        = mating(mating~=i);
        parent      = pool(randperm(numel(pool),5));
        child       = MASSRMAMOEADOperator(Problem,Population(i).dec,Population(parent).decs,action{3},Foptions(action{4}));
        children(j) = child;
        Z           = min(Z,child.obj);
        candidates  = mating(randperm(numel(mating)));
        old         = max(abs(Population(candidates).objs-Z).*max(W(candidates,:),1e-6),[],2);
        new         = max(abs(child.obj-Z).*max(W(candidates,:),1e-6),[],2);
        selected    = candidates(find(new<old,2));
        Population(selected) = child;
        replacements         = replacements+numel(selected);
    end
end