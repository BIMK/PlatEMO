function [Population,run] = InitializeSparse(Problem)
% Evaluate decision variables and initialize the masked population

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    [run.variableFitness,Dec,Mask,initial]    = SparseFitnessInit(Problem,5);
    [Population,run.Dec,run.Mask,run.Fitness] = SparseSelection(initial,Dec,Mask,Problem.N);
    run.memory        = [];
    run.sv            = 0.5*ones(1,Problem.D);
    run.pv            = 0.5*ones(1,Problem.D);
    run.fv            = zeros(1,Problem.D);
    run.parameters    = [1,20,20];
    run.previousCount = 0;
end