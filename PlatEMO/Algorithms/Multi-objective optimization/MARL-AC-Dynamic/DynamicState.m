function states = DynamicState(Problem,previous,current,run)
% Construct response, search and detection states using common objective bounds

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    F     = current.objs;
    allF  = [previous.objs; F];
    lower = min(allF,[],1);
    width = max(allF,[],1)-lower;
    width(width < 1e-12) = 1;
    objectives    = (F-lower)./width;
    oldObjectives = (previous.objs-lower)./width;

    span         = Problem.upper-Problem.lower;
    span(span<1e-12) = 1;
    decisions    = (current.decs-Problem.lower)./span;
    oldDecisions = (previous.decs-Problem.lower)./span;

    common    = [Problem.FE/max(Problem.maxFE,1); min(run.age/max(run.horizon,1),1); run.severity];
    states{1} = [common; centerShift(objectives,oldObjectives); ...
                 centerShift(decisions,oldDecisions); run.drift];
    scale       = sqrt(size(F,2));
    convergence = mean(vecnorm(objectives-min(objectives,[],1),2,2))/scale;
    diversity   = mean(vecnorm(objectives-mean(objectives,1),2,2))/scale;
    states{2}   = [common; mean(NDSort(F,1)==1); max(0,min(1,1-convergence)); min(1,diversity)];
    states{3}   = [common; min(1,max(0,run.detectStd)); run.cost];
end

function shift = centerShift(values,previous)
    center = mean(previous,1);
    shift  = min(norm(mean(values,1)-center)/(norm(center)+1e-12),5)/5;
end