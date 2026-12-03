function state = SparseState(Problem,Population,Mask)
% Return the four 13-dimensional states used by the original agents

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    stage        = Problem.FE/Problem.maxFE;
    density      = mean(Mask(:));
    variation    = std(sum(Mask,2))/size(Mask,2);
    distribution = histcounts(sum(Mask,2)/size(Mask,2),0:0.1:1)/size(Mask,1);
    maskState    = [density,variation,distribution,stage]';

    objectives      = Population.objs;
    range           = max(objectives,[],1)-min(objectives,[],1);
    range(range==0) = 1;
    normalized      = (objectives-min(objectives,[],1))./range;
    totals          = sum(normalized,2);
    objectiveState  = [mean(normalized(:)),std(totals),histcounts(totals/Problem.M,0:0.1:1)/size(objectives,1),stage]';
    state           = {maskState,maskState,objectiveState,objectiveState};
end