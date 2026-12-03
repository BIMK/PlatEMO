function child = MASSRMADEOperator(Problem,Parents,operator,F,CR)
% Generate one differential offspring with polynomial mutation

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    x        = Parents(1).dec;
    P        = Parents(2:end).decs;
    [~,best] = min(FitnessSingle(Parents(2:end)));
    r        = randperm(size(P,1),5);
    switch operator
        case 1
            % DE/rand/1
            v = P(r(1),:)+F*(P(r(2),:)-P(r(3),:));
        case 2
            % DE/rand/2
            v = P(r(1),:)+F*(P(r(2),:)-P(r(3),:))+F*(P(r(4),:)-P(r(5),:));
        case 3
            % DE/current-to-best/1
            v = x+F*(P(best,:)-x)+F*(P(r(1),:)-P(r(2),:));
        case 4
            % DE/current-to-rand/1
            v = x+rand*(P(r(1),:)-x)+F*(P(r(2),:)-P(r(3),:));
    end

    % Binomial crossover followed by PlatEMO polynomial mutation
    site    = rand(size(x)) < CR;
    site(randi(numel(x))) = true;
    x(site) = v(site);
    % Zero DE scale/crossover leaves only PlatEMO's polynomial mutation.
    Dec   = OperatorDE(Problem,x,x,x,{0,0,1,20});
    child = Problem.Evaluation(Dec);
end