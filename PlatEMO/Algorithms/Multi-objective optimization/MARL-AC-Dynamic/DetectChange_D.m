function [changed,baseline,severity,dispersion,cost] = DetectChange_D(Problem,Population,action,baseNum,previous)
% Detect environmental changes by reevaluating a sample of sentinel solutions

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    N          = numel(Population);
    baseNum    = max(2,min(N,round(baseNum)));
    counts     = [max(2,round(0.60*baseNum)), max(3,baseNum), ...
                  max(4,round(1.60*baseNum)), max(4,round(1.20*baseNum))];
    thresholds = [3e-4,1e-4,5e-5,1e-4];
    smoothing  = [0,0.35,0,0.25];
    k          = min(N,counts(action));
    [signal,dispersion] = SentinelSignal(Problem,Population,k);
    alpha      = smoothing(action);
    severity   = (1-alpha)*signal + alpha*previous;
    changed    = severity > thresholds(action);
    count      = k;

    % Confirm the fourth strategy with a second sentinel sample
    if changed && action == 4
        k2         = min(N,max(3,round(0.80*max(4,k))));
        [confirmation,spread] = SentinelSignal(Problem,Population,k2);
        changed    = confirmation > 1.10*thresholds(action);
        severity   = (1-alpha)*(0.5*signal+0.5*confirmation) + alpha*previous;
        dispersion = 0.5*dispersion+0.5*spread;
        count      = count+k2;
    end
    cost     = min(count/N,1);
    baseline = Population;
    if changed
        baseline = Problem.Evaluation(Population.decs);
    end
end

function [signal,dispersion] = SentinelSignal(Problem,Population,k)
    sample     = Population(randperm(numel(Population),k));
    updated    = Problem.Evaluation(sample.decs);
    difference = abs(updated.objs-sample.objs)./(abs(sample.objs)+1e-8);
    signal     = min(mean(difference(:)),1);
    dispersion = min(std(difference(:)),1);
end