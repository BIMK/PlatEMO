function [Population,run] = InitializeDynamic(Problem)
% Initialize the population, neighborhoods, and environmental memory

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    detectNum  = 5;
    memorySize = 5;
    respWindow = 8;

    [W,Problem.N] = UniformPoint(Problem.N,Problem.M);
    [~,order]     = sort(pdist2(W,W),2);
    run.B         = order(:,1:min(Problem.N,max(2,ceil(Problem.N/10))));
    Population    = Problem.Initialization();

    run.archive   = Population([]);
    run.history   = struct('maxSize',memorySize,'count',0,'decs',{cell(1,memorySize)},'decCenters',{cell(1,memorySize)});
    run.detectNum = detectNum;
    run.horizon   = respWindow;
    run.age       = respWindow+1;
    run.response  = 2;
    run.severity  = 0;
    run.drift     = 0;
    run.detectStd = 0;
    run.cost      = min(detectNum/Problem.N,1);
end