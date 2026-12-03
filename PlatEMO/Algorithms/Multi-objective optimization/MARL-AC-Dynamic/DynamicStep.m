function [Population,run,state,action,baseline] = DynamicStep(Problem,Population,run,Agent,state)
% Select detection, response, and search actions for one generation

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    action = Agent.Action(state);
    if Problem.FE < 0.15*Problem.maxFE
        action{3} = 2;
    end
    [changed,baseline,severity,run.detectStd,run.cost] = DetectChange_D(Problem,Population,action{3},run.detectNum,run.severity);

    if changed
        run.archive  = [run.archive,Population];
        run.history  = updateHistory(run.history,Population);
        run.drift    = computeHistoryDrift(run.history,Problem);
        run.age      = 0;
        run.severity = severity;

        % Response and search use the reevaluated population. Detection used
        % the state from before the sentinel evaluations.
        changedState = Agent.State(DynamicState(Problem,Population,baseline,run));
        decision     = Agent.Action(changedState);
        state(1:2)   = changedState(1:2);
        action(1:2)  = decision(1:2);
        run.response = action{1};
        Population   = ApplyResponseStrategy_D(Problem,baseline,run.response,run.history,severity);
    else
        action{1} = run.response;
    end

    Population = SearchOneGeneration_D(Problem,Population,run.B,action{2},run.history,run.age);
    run.age    = run.age + 1;
end

function history = updateHistory(history, Population)
    FrontNo   = NDSort(Population.objs, 1);
    ndMask    = (FrontNo == 1);
    ndDecs    = Population(ndMask).decs;
    decCenter = mean(ndDecs, 1);

    if history.count < history.maxSize
        history.count = history.count + 1;
        pos = history.count;
    else
        history.decs(1:end-1)       = history.decs(2:end);
        history.decCenters(1:end-1) = history.decCenters(2:end);
        pos = history.maxSize;
    end

    history.decs{pos}       = ndDecs;
    history.decCenters{pos} = decCenter;
end

function drift = computeHistoryDrift(history, Problem)
    if history.count < 2
        drift = 0;
        return;
    end

    d     = history.decCenters{history.count} - history.decCenters{history.count - 1};
    denom = norm(Problem.upper - Problem.lower) + 1e-12;
    drift = min(norm(d) / denom, 1);
end