function [run,Archive,survival,children] = MASSRCMODRLGeneration(Problem,run,Archive,operator,epsilon)
% Evolve the two populations and the feasible archive under one configuration

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    N          = Problem.N;
    N2         = ceil(N/2);
    count      = min(N+N2,ceil(Problem.maxFE-Problem.FE));
    n1         = min(N,count);
    Offspring1 = MASSRCMODRLOperator(Problem,run.Population1,run.Fitness1,operator,n1);
    Offspring2 = run.Population2([]);
    if count > N
        Offspring2 = MASSRCMODRLOperator(Problem,run.Population2,run.Fitness2,operator,count-N);
    end
    children = [Offspring1,Offspring2];
    [Archive,~,selected]           = EnvironmentalSelection([Archive,children],N,true);
    [run.Population1,run.Fitness1] = EnvironmentalSelectionFe([run.Population1,children],N,epsilon);
    [run.Population2,run.Fitness2] = EnvironmentalSelection([run.Population2,children],N2,false);
    survival = sum(selected(N+1:N+n1))/N;
end